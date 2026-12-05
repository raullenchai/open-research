#!/usr/bin/env python3
"""Elementary-gate 2D Shor on enumerated miniature elliptic-curve subgroups.

Point labels encode actual EC points, not their coordinates. Constant point-add
permutations are synthesized into X/CX/CCX gates with clean work qubits. This is
an exponential toy synthesis, NOT a secp256k1 arithmetic resource estimate.
"""
import argparse
from collections import Counter
import math
from pathlib import Path
import random
import time
import torch
from run_gpu_panel import atomic_json, require


class Curve:
    def __init__(self, p, a, b):
        require((4*a**3+27*b*b) % p != 0, 'Singular curve')
        self.p, self.a, self.b = p, a, b

    def add(self, u, v):
        if u is None:
            return v
        if v is None:
            return u
        p = self.p
        x, y = u
        z, w = v
        if x == z and (y+w) % p == 0:
            return None
        s = ((3*x*x+self.a)*pow(2*y, -1, p) if u == v else (w-y)*pow(z-x, -1, p)) % p
        t = (s*s-x-z) % p
        return t, (s*(x-t)-y) % p

    def mul(self, k, point):
        if k < 0:
            return self.mul(-k, None if point is None else (point[0], -point[1] % self.p))
        out = None
        while k:
            if k & 1:
                out = self.add(out, point)
            point = self.add(point, point)
            k >>= 1
        return out

    def points(self):
        return [None]+[(x,y) for x in range(self.p) for y in range(self.p)
                      if (y*y-x*x*x-self.a*x-self.b) % self.p == 0]

    def orbit(self, point):
        out, q = [None], point
        while q is not None:
            out.append(q)
            q = self.add(q, point)
        return out


def find_curve(m, cofactor=1, field=None):
    """Deterministic small-curve discovery, independently verified group orders."""
    primes = [5,7,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127]
    for p in ([field] if field else primes):
        if not field and not (2**(m-1)*cofactor-2*math.sqrt(p)-1 <= p <= 2**m*cofactor+2*math.sqrt(p)):
            continue
        for a in range(p):
            for b in range(1, p):
                if (4*a**3+27*b*b) % p == 0:
                    continue
                curve = Curve(p,a,b)
                pts = curve.points()
                if cofactor > 1 and len(pts) % cofactor:
                    continue
                for point in pts[1:]:
                    generator = curve.mul(cofactor, point)
                    orbit = curve.orbit(generator)
                    r = len(orbit)
                    if 2**(m-1) < r <= 2**m and len(pts) == cofactor*r:
                        return curve, generator, orbit
    raise ValueError('No curve for requested register width/cofactor')


def device_name(requested='auto'):
    if requested != 'auto':
        require(requested != 'cuda' or torch.cuda.is_available(), 'CUDA unavailable')
        require(requested != 'mps' or torch.backends.mps.is_available(), 'MPS unavailable')
        return requested
    return 'cuda' if torch.cuda.is_available() else 'mps' if torch.backends.mps.is_available() else 'cpu'


class Simulator:
    def __init__(self, qubits, device='cpu', precision='complex64', seed=0, deadline=None):
        require(1 <= qubits <= 28, 'Qubit count must be 1..28')
        require(not (device == 'mps' and precision == 'complex128'), 'MPS requires complex64')
        self.n, self.device = qubits, device
        self.state = torch.zeros(1 << qubits, dtype=getattr(torch, precision), device=device)
        self.state[0] = 1
        self.rng = random.Random(seed)
        self.counts = Counter()
        self.deadline = deadline

    def check_time(self):
        if self.deadline is not None and time.monotonic() > self.deadline:
            raise TimeoutError('Statevector budget reached')

    def view(self, fixed):
        # Qubit 0 is the least significant bit; no dense operator or index array.
        key = [slice(None)]*self.n
        for q, value in fixed.items():
            key[self.n-1-q] = value
        return self.state.view(*([2]*self.n))[tuple(key)]

    def x(self, target, controls=()):
        require(target not in controls and len(set(controls)) == len(controls), 'Overlapping gate wires')
        require(len(controls) <= 2, 'Only elementary X/CX/CCX supported')
        self.check_time()
        fixed = dict.fromkeys(controls, 1)
        a, b = self.view(fixed | {target:0}), self.view(fixed | {target:1})
        tmp = a.clone()
        a.copy_(b)
        b.copy_(tmp)
        self.counts[('X','CX','CCX')[len(controls)]] += 1

    def h(self, target):
        self.check_time()
        a, b = self.view({target:0}), self.view({target:1})
        tmp = a.clone()
        a.add_(b).mul_(2**-.5)
        b.neg_().add_(tmp).mul_(2**-.5)
        self.counts['H'] += 1

    def phase(self, targets, theta=math.pi):
        self.check_time()
        self.view(dict.fromkeys(targets,1)).mul_(complex(math.cos(theta), math.sin(theta)))
        self.counts['Z' if len(targets)==1 and theta==math.pi else 'CZ' if theta==math.pi else 'CP'] += 1

    def measure(self, target, basis='Z', reset=False):
        if basis == 'X':
            self.h(target)
        p1 = float(self.view({target:1}).abs().square().sum().item())
        p1 = min(1., max(0., p1))
        bit = int(self.rng.random() < p1)
        probability = p1 if bit else 1-p1
        require(probability > 0, 'Sampled impossible measurement branch')
        self.view({target:1-bit}).zero_()
        self.state.div_(math.sqrt(probability))
        if reset and bit:
            self.x(target)
        if basis == 'X' and not reset:
            self.h(target)
        self.counts['M_'+basis] += 1
        if reset:
            self.counts['Reset'] += 1
        return bit

    def mx_cleanup(self, a, b, work):
        self.x(work, (a,b))
        branch = self.measure(work, basis='X', reset=True)
        if branch:
            self.phase((a,b))
        self.counts['CZ_if'] += 1
        return branch

    def mcx(self, controls, target, scratch):
        if len(controls) <= 2:
            self.x(target, controls)
            return
        require(len(scratch) >= len(controls)-2, 'Insufficient clean synthesis ancillas')
        self.x(scratch[0], controls[:2])
        for i in range(2, len(controls)-1):
            self.x(scratch[i-1], (scratch[i-2], controls[i]))
        self.x(target, (scratch[len(controls)-3], controls[-1]))
        for i in reversed(range(2, len(controls)-1)):
            self.x(scratch[i-1], (scratch[i-2], controls[i]))
        self.x(scratch[0], controls[:2])

    def edge_swap(self, a, b, wires, control, scratch):
        delta = a ^ b
        require(delta and delta & (delta-1) == 0, 'Gray edge must differ in one bit')
        target = delta.bit_length()-1
        zeros = [w for j,w in enumerate(wires) if j != target and not (a >> j)&1]
        for w in zeros:
            self.x(w)
        self.mcx([control]+[w for j,w in enumerate(wires) if j != target], wires[target], scratch)
        for w in reversed(zeros):
            self.x(w)

    def transposition(self, a, b, wires, control, scratch):
        path = [a]
        for j in range(len(wires)):
            if (a ^ b) >> j & 1:
                path.append(path[-1] ^ (1 << j))
        edges = list(zip(path,path[1:]))
        for x,y in edges+list(reversed(edges[:-1])):
            self.edge_swap(x,y,wires,control,scratch)

    def permutation(self, permutation, wires, control, scratch):
        require(sorted(permutation) == list(range(1 << len(wires))), 'Nonunitary permutation')
        seen = set()
        for first in range(len(permutation)):
            if first in seen:
                continue
            cycle, i = [], first
            while i not in seen:
                seen.add(i)
                cycle.append(i)
                i = permutation[i]
            for j in cycle[1:]:
                self.transposition(first,j,wires,control,scratch)

    def qft(self, wires, inverse=False):
        """Little-endian gate QFT, with explicit swaps and controlled phases."""
        ops = []
        for j in reversed(range(len(wires))):
            ops.append(('h',wires[j]))
            for k in reversed(range(j)):
                ops.append(('p',wires[j],wires[k],math.pi/(1 << (j-k))))
        for j in range(len(wires)//2):
            ops.append(('s',wires[j],wires[-1-j]))
        if inverse:
            ops.reverse()
        for op in ops:
            if op[0] == 'h':
                self.h(op[1])
            elif op[0] == 'p':
                self.phase(op[1:3], -op[3] if inverse else op[3])
            else:
                a,b = op[1:]
                self.x(b,(a,)); self.x(a,(b,)); self.x(b,(a,))


def bsgs(curve, generator, public, bound):
    """Bounded discrete log, used only for the explicitly dropped-bit interval."""
    step = math.isqrt(bound)+1
    table, point = {}, None
    for j in range(step):
        table.setdefault(point,j)
        point = curve.add(point,generator)
    giant, point = curve.mul(-step,generator), public
    for i in range((bound+step-1)//step):
        if point in table:
            key = i*step+table[point]
            if key < bound and curve.mul(key,generator) == public:
                return key
        point = curve.add(point,giant)
    return None


def recover_pair(u, v, na, nb, order, dropped, curve, generator, public):
    # Power-of-two QFT rounding; no known key is passed to postprocessing.
    i0, j0 = round(u*order/(1 << na)), round(v*order/(1 << nb))
    for di in (0,-1,1):
        i = (i0+di) % order
        if not i or math.gcd(i,order) != 1:
            continue
        for dj in range(-(1 << dropped), (1 << dropped)+1):
            candidate = ((j0+dj)*pow(i,-1,order)) % order
            low = (candidate >> dropped) << dropped
            residual = curve.add(public,curve.mul(-low,generator))
            tail = bsgs(curve,generator,residual,min(1 << dropped,order-low))
            if tail is not None:
                return low+tail
    return None


def ridge_probability(probabilities, key, order, na, nb):
    """Mass in nearest dual-lattice bins; not a claim of optimal decoder success."""
    rows = torch.arange(1 << nb, device=probabilities.device)
    cols = torch.arange(1 << na, device=probabilities.device)
    u = torch.round(cols*order/(1 << na)).to(torch.int64) % order
    v = torch.round(rows*order/(1 << nb)).to(torch.int64) % order
    valid = (v[:,None]-key*u[None,:]) % order == 0
    return float(probabilities[valid].sum().item())


def pipeline(m=3, key=2, dropped=0, device='cpu', precision='complex64', seed=0,
             cofactor=1, field=None, deadline=None, fault=None, calls=1, angle=.02, return_prefourier=False):
    require(0 <= dropped <= 2 and dropped < m, 'Invalid dropped-MSB schedule')
    curve, generator, orbit = find_curve(m,cofactor,field)
    order = len(orbit)
    key %= order
    public = curve.mul(key,generator)
    sim = Simulator(4*m,device,precision,seed,deadline)
    aa, bb = list(range(m)), list(range(m,2*m-dropped))
    work, scratch = list(range(2*m,3*m)), list(range(3*m,4*m-2))
    clean, flag = 4*m-2, 4*m-1
    for q in aa+bb:
        sim.h(q)
    branch = sim.mx_cleanup(aa[0],bb[0],clean)
    lookup = {p:i for i,p in enumerate(orbit)}
    # Build from public curve additions, with unused point labels fixed.
    for controls, point in ((aa,generator),(bb,public)):
        for j, control in enumerate(controls):
            offset = curve.mul(1 << j,point)
            perm = [lookup[curve.add(p,offset)] for p in orbit]+list(range(order,1 << m))
            sim.permutation(perm,work,control,scratch)
    if fault:
        for _ in range(calls):
            if fault == 'phase':
                sim.phase((aa[-1],),angle)
            elif fault == 'permutation':
                # Repeated identical swaps are involutions; cancellation is real.
                sim.x(aa[0],(bb[0],))
            elif fault == 'leakage':
                # Coherent controlled Rx into an orthogonal ancilla sector.
                sim.h(flag); sim.phase((aa[-1],flag),angle); sim.h(flag)
            else:
                raise ValueError('Unknown fault model')
    prefourier = sim.state.clone() if return_prefourier else None
    for wire in work:
        sim.measure(wire)
    sim.qft(aa,inverse=True)
    sim.qft(bb,inverse=True)
    # Sum all work/flag/scratch sectors: flagged leakage is never postselected away.
    probs = sim.state.abs().square().reshape(-1,1 << (2*m)).sum(0)
    probs = probs.reshape(1 << m,1 << m)[:1 << (m-dropped)]
    require(abs(float(probs.sum().item())-1) < 5e-3, 'Statevector normalization failed')
    weights = probs.flatten().double().cpu()
    generator_rng = torch.Generator(device='cpu').manual_seed(seed)
    samples = torch.multinomial(weights,256,replacement=True,generator=generator_rng).tolist()
    recovered, trials = None, 0
    for sample in samples:
        trials += 1
        recovered = recover_pair(sample % (1 << m), sample >> m, m, m-dropped,
                                 order,dropped,curve,generator,public)
        if recovered is not None:
            break
    clean_mass = float(sim.view({clean:1}).abs().square().sum().item())
    scratch_mass = sum(float(sim.view({q:1}).abs().square().sum().item()) for q in scratch)
    require(clean_mass+scratch_mass < 1e-5, 'Synthesis left dirty scratch qubits')
    row = dict(qubits=4*m, field=curve.p, a=curve.a, b=curve.b, subgroup_order=order,
                cofactor=cofactor,key=key,recovered_key=recovered,recovery_verified=recovered==key,
                dropped_msb=dropped, samples_used=trials, measurement_branch=branch,
                gate_counts=dict(sim.counts), clean_ancilla_mass=clean_mass+scratch_mass,
                ridge_probability=ridge_probability(probs,key,order,m,m-dropped),
                fault=fault,calls=calls)
    return (row,prefourier) if return_prefourier else row


def distance(a, b):
    overlap = torch.vdot(a,b).abs().double().item()
    return math.sqrt(max(0.,1-min(1.,overlap)**2))


def coherent_curves(device='cpu'):
    """Explicit pure states and unitary actions, including repeated-swap cancellation.

    Theorem 2: bad system amplitudes have opposite signs and are swapped.
    Theorem 1: the bad amplitude moves to an orthogonal flagged sector.
    K-call experiments use the same unitary repeatedly, not a substituted bound.
    """
    dtype = torch.complex64 if device=='mps' else torch.complex128
    rows = []
    for eps in (1e-4,1e-3,.01):
        for kind in ('phase','permutation','leakage'):
            ideal = torch.zeros(8,dtype=dtype,device=device)
            ideal[0] = math.sqrt(1-eps)
            if kind=='permutation':
                ideal[2],ideal[4] = math.sqrt(eps/2),-math.sqrt(eps/2)
            else:
                ideal[2] = math.sqrt(eps)
            for calls in (1,4,8,16,28,32):
                actual = ideal.clone()
                for _ in range(calls):
                    if kind=='phase':
                        actual[2] *= complex(math.cos(.13),math.sin(.13))
                    elif kind=='permutation':
                        tmp=actual[2].clone(); actual[2]=actual[4]; actual[4]=tmp
                    else:
                        # Unit rotation by pi/2 between bad clean state and flag.
                        tmp=actual[2].clone(); actual[2]=-actual[3]; actual[3]=tmp
                overlap = float(torch.vdot(ideal,actual).abs().square().item())
                rows.append(dict(epsilon=eps,kind=kind,calls=calls,trace_distance=distance(ideal,actual),
                    ideal_projector_success=overlap,success_loss=max(0.,1-overlap),
                    single_call_reference=math.sqrt(4*eps*(1-eps)) if kind=='permutation' else
                    math.sqrt(2*eps-eps*eps) if kind=='leakage' else 2*math.sqrt(eps*(1-eps))*abs(math.sin(.13/2)),
                    hybrid_upper_bound=min(1.,calls*(2 if kind!='leakage' else math.sqrt(2))*math.sqrt(eps))))
    return rows


def max_qubits(device, precision='complex64'):
    item = 16 if precision=='complex128' else 8
    if device=='cuda':
        free, _ = torch.cuda.mem_get_info()
        name = torch.cuda.get_device_name(0)
        cap = 28 if 'A100' in name else 25
        # Conservative workspace allowance: tensor views, clones and probability buffers.
        return min(cap, int(math.log2(free/(item*6))))
    return 16 if device=='cpu' else 18


def run_suite(output, device='auto', limit=None, minutes=30, precision='complex64'):
    device = device_name(device)
    cap = min(limit or 28,max_qubits(device,precision))
    require(cap >= 12, 'At least 12 qubits required')
    require(minutes > 0, 'Budget must be positive')
    start = time.monotonic()
    deadline = start+minutes*60
    result = dict(schema=1,backend=device,precision=precision,qubit_cap=cap,
                  encoding='enumerated EC point labels; elementary reversible permutation synthesis',
                  recovery=[],coherent=coherent_curves(device),shor_faults=[],status='running')
    atomic_json(output,result)
    try:
        # Measure the actual Shor output ridge mass under each repeated fault.
        ideal, ideal_state = pipeline(3,2,device=device,precision=precision,seed=41,deadline=deadline,return_prefourier=True)
        for kind in ('phase','permutation','leakage'):
            for calls in (4,8,16,28,32):
                row, actual_state = pipeline(3,2,device=device,precision=precision,seed=41,deadline=deadline,fault=kind,calls=calls,return_prefourier=True)
                row['trace_distance_before_measurement'] = distance(ideal_state,actual_state)
                row['ridge_success_loss'] = ideal['ridge_probability']-row['ridge_probability']
                result['shor_faults'].append(row)
                atomic_json(output,result)
        # Field-specific smoke suite and a genuine order-8 cofactor quotient.
        cases = [(3,1,5),(3,1,7),(4,1,13),(3,8,None)]
        cases += [(m,1,None) for m in range(4,cap//4+1)]
        for m,cofactor,field in cases:
            if 4*m > cap:
                continue
            for key in (1,2,3):
                for dropped in (0,1,2):
                    row = pipeline(m,key,dropped,device,precision,key+17*dropped,cofactor,field,deadline)
                    result['recovery'].append(row)
                    require(row['recovery_verified'], 'Discrete-log recovery failed')
                    atomic_json(output,result)
            print(f'Completed {4*m}-qubit EC recovery (cofactor {cofactor})',flush=True)
        result['status']='complete'
    except TimeoutError:
        result['status']='budget_limited'
    except torch.OutOfMemoryError:
        result['status']='memory_limited'
        if device=='cuda':
            torch.cuda.empty_cache()
    result['max_completed_qubits']=max((r['qubits'] for r in result['recovery']),default=0)
    result['wall_seconds']=time.monotonic()-start
    atomic_json(output,result)
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--device',choices=['auto','cuda','mps','cpu'],default='auto')
    p.add_argument('--max-qubits',type=int)
    p.add_argument('--max-minutes',type=float,default=30)
    p.add_argument('--precision',choices=['complex64','complex128'],default='complex64')
    p.add_argument('--output',type=Path,default=(Path(__file__).resolve().parents[1] / 'results/shor_results.json'))
    args=p.parse_args()
    run_suite(args.output,args.device,args.max_qubits,args.max_minutes,args.precision)


if __name__=='__main__':
    main()
