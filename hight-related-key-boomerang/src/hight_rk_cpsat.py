#!/usr/bin/env python3
"""Exact local XDP search, concrete RK witnesses and boomerang compatibility.

Weights are local uniform-independent-addend XDP weights, NOT a proof of
whole-cipher probability. All stored state/key differences use index order.
"""
import argparse
import itertools
import json
import math
import time
from pathlib import Path
import numpy as np
from ortools.sat.python import cp_model
from hight_cipher import DELTA, F0, F1, F0_TABLE, F1_TABLE, self_test, round_range


def key_index(t):
    i, j = divmod(t, 16)
    return ((j % 8 - i) % 8) + (8 if j >= 8 else 0)


def xdp_add(a, b, c, n=8):
    """Independent exact carry-pair DP; integer favorable count / 2^(2n)."""
    counts = {(0, 0): 1}
    for i in range(n):
        nxt = {}
        ai, bi, ci = (v >> i & 1 for v in (a, b, c))
        for (u, v), count in counts.items():
            for x, y in itertools.product(range(2), repeat=2):
                s, t = x+y+u, (x^ai)+(y^bi)+v
                if (s ^ t) & 1 == ci:
                    pair = (s >> 1, t >> 1)
                    nxt[pair] = nxt.get(pair, 0) + count
        counts = nxt
    return sum(counts.values()) / (1 << (2*n))


class Model:
    def __init__(self):
        self.m = cp_model.CpModel()
        self.weights = []
        self.additions = []

    def byte(self):
        return [self.m.new_bool_var('') for _ in range(8)]

    def const(self, x):
        return [self.m.new_constant(x >> i & 1) for i in range(8)]

    def xor(self, *args):
        out = self.byte()
        for i in range(8):
            self.m.add_bool_xor([a[i] for a in args] + [out[i].Not()])
        return out

    def f(self, x, which):
        return self.xor(*[[x[(i-r) % 8] for i in range(8)]
                          for r in ((1, 2, 7) if which == 0 else (3, 4, 6))])

    def add(self, a, b):
        c = self.byte()
        self.m.add_bool_xor([a[0], b[0], c[0].Not()])
        ws = []
        # LM: equal previous bits force current parity to previous alpha;
        # each non-equal triple below the MSB contributes one weight bit.
        table = [(a0,b0,c0,a1,b1,c1,int(not a0 == b0 == c0))
                 for a0,b0,c0,a1,b1,c1 in itertools.product(range(2), repeat=6)
                 if not a0 == b0 == c0 or a1 ^ b1 ^ c1 == a0]
        for i in range(7):
            w = self.m.new_bool_var('')
            self.m.add_allowed_assignments([a[i], b[i], c[i], a[i+1], b[i+1], c[i+1], w], table)
            ws.append(w)
        self.weights.extend(ws)
        self.additions.append((a,b,c,ws))
        return c

    def actual_add(self, a, b):
        c = self.byte()
        carry = self.m.new_bool_var('')
        self.m.add(sum((1 << i)*(a[i]+b[i]-c[i]) for i in range(8)) == 256*carry)
        return c

    def schedule(self, mk):
        return [self.actual_add(mk[key_index(t)], self.const(DELTA[t])) for t in range(128)]

    def rounds(self, x, sk, start, count, actual=False):
        states = [x]
        add = self.actual_add if actual else self.add
        for r in range(start, start+count):
            y = x[:]
            y[1] = add(x[1], self.xor(self.f(x[0], 1), sk[4*r]))
            y[3] = self.xor(x[3], add(self.f(x[2], 0), sk[4*r+1]))
            y[5] = add(x[5], self.xor(self.f(x[4], 1), sk[4*r+2]))
            y[7] = self.xor(x[7], add(self.f(x[6], 0), sk[4*r+3]))
            x = y[-1:] + y[:-1] if r != 31 else y
            states.append(x)
        return states

    def fix(self, byte, value):
        for i in range(8):
            self.m.add(byte[i] == (value >> i & 1))


def value(s, b):
    return sum(s.value(v) << i for i, v in enumerate(b))


def solver(seconds):
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = seconds
    s.parameters.num_search_workers = 8
    s.parameters.random_seed = 18033
    return s


def search(rounds, seconds=30, general=False, require_concrete=False):
    if not 1 <= rounds <= 24:
        raise ValueError("segment search supports 1..24 rounds; quartet screen supports totals up to 32")
    z = Model()
    # A single phase choice covers all eight requested start rounds in one budget.
    phase = z.m.new_int_var(0, min(7,32-rounds), 'start')
    mk = [z.byte() for _ in range(16)]
    if not general:
        for b in mk:
            for bit in b[:7]:
                z.m.add(bit == 0)
        all_sk = [mk[key_index(t)] for t in range(128)]
    else:
        k0 = [z.byte() for _ in range(16)]
        k1 = [z.xor(a,b) for a,b in zip(k0,mk)]
        all_sk = [z.xor(a,b) for a,b in zip(z.schedule(k0), z.schedule(k1))]
    z.m.add(sum(v for b in mk for v in b) >= 1)
    sk = []
    for t in range(4*rounds):
        b = z.byte()
        for bit in range(8):
            z.m.add_element(phase, [all_sk[t+4*p][bit] for p in range(min(7,32-rounds)+1)], b[bit])
        sk.append(b)
    x = [z.byte() for _ in range(8)]
    states = z.rounds(x, sk, 0, rounds)
    if require_concrete:
        if not general:
            k0 = [z.byte() for _ in range(16)]
            k1 = [z.xor(a,b) for a,b in zip(k0,mk)]
        schedules = [z.schedule(k) for k in (k0,k1)]
        actual_states = []
        for schedule in schedules:
            selected = []
            for t in range(4*rounds):
                bb = z.byte()
                for bit in range(8):
                    z.m.add_element(phase,[schedule[t+4*p][bit] for p in range(min(7,32-rounds)+1)],bb[bit])
                selected.append(bb)
            actual_states.append(z.rounds([z.byte() for _ in range(8)],selected,0,rounds,True))
        for a,b,d in zip(*actual_states,states):
            for aa,bb,dd in zip(a,b,d):
                diff = z.xor(aa,bb)
                for v,w in zip(diff,dd):
                    z.m.add(v == w)
    z.m.minimize(sum(z.weights))
    s = solver(seconds)
    status = s.solve(z.m)
    result = dict(rounds=rounds, status=s.status_name(status), seconds=s.wall_time,
                  lower_bound=s.best_objective_bound, mode='general' if general else 'msb', concrete_search=require_concrete,
                  phases=list(range(min(7,32-rounds)+1)))
    if status not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return result
    adds = [[value(s,a),value(s,b),value(s,c),sum(s.value(v) for v in ws)] for a,b,c,ws in z.additions]
    assert all(xdp_add(a,b,c) == 2.0**-w for a,b,c,w in adds)
    result.update(start=s.value(phase), weight=int(s.objective_value),
                  dmk=[value(s,b) for b in mk], dsk=[value(s,b) for b in sk],
                  states=[[value(s,b) for b in st] for st in states], additions=adds,
                  xdp_mismatches=0, key_weight=0 if not general else None)
    return result


def empirical(trail, samples=200000):
    rng = np.random.default_rng(18033 + trail['rounds'])
    mk = rng.integers(0,256,(samples,16),dtype=np.uint16)
    x = rng.integers(0,256,(samples,8),dtype=np.uint16)
    initial_x = x[:16].copy()
    other = mk ^ np.array(trail['dmk'],dtype=np.uint16)
    y = x ^ np.array(trail['states'][0],dtype=np.uint16)
    alive = np.ones(samples,dtype=bool)
    f0, f1 = np.array(F0_TABLE,dtype=np.uint16), np.array(F1_TABLE,dtype=np.uint16)
    counts = []
    for step in range(trail['rounds']):
        r = trail['start'] + step
        for state, key in ((x,mk),(y,other)):
            sk = [(key[:,key_index(4*r+j)] + DELTA[4*r+j]) & 255 for j in range(4)]
            state[:,1] = (state[:,1] + (f1[state[:,0]] ^ sk[0])) & 255
            state[:,3] ^= (f0[state[:,2]] + sk[1]) & 255
            state[:,5] = (state[:,5] + (f1[state[:,4]] ^ sk[2])) & 255
            state[:,7] ^= (f0[state[:,6]] + sk[3]) & 255
        if r != 31:
            x, y = np.roll(x,1,axis=1), np.roll(y,1,axis=1)
        alive &= np.all((x^y) == trail['states'][step+1], axis=1)
        counts.append(int(alive.sum()))
    for j in range(min(16,samples)):
        expected = round_range(bytes(map(int,initial_x[j])),
                               bytes(reversed(list(map(int,mk[j])))),
                               trail['start'],trail['start']+trail['rounds'])
        assert list(expected) == list(x[j])
    hits = int(alive.sum())
    p = 2.0**-trail['weight']
    # Wilson 95% interval; zero observations cannot confirm rare probabilities.
    ph, zz = hits/samples, 1.96**2
    mid = (ph+zz/(2*samples))/(1+zz/samples)
    rad = 1.96*math.sqrt(ph*(1-ph)/samples+zz/(4*samples*samples))/(1+zz/samples)
    return dict(reference_crosschecks=min(16,samples), samples=samples, hits=hits, per_round_hits=counts, observed=ph,
                predicted_local_product=p, expected_hits=samples*p,
                wilson95=[mid-rad,mid+rad],
                interpretation='underpowered' if samples*p < 10 else
                ('compatible' if mid-rad <= p <= mid+rad else 'local-product mismatch'))


def concrete_pair(trail, seconds=5):
    """Exact full-trail existence (not counting), sharing one actual key pair."""
    z = Model()
    k = [z.byte() for _ in range(16)]
    kp = [z.xor(b,z.const(d)) for b,d in zip(k,trail['dmk'])]
    x = [z.byte() for _ in range(8)]
    xp = [z.xor(b,z.const(d)) for b,d in zip(x,trail['states'][0])]
    ska, skb = z.schedule(k), z.schedule(kp)
    for j,d in enumerate(trail['dsk']):
        t = 4*trail['start']+j
        z.fix(z.xor(ska[t],skb[t]),d)
    a = z.rounds(x,ska,trail['start'],trail['rounds'],True)
    b = z.rounds(xp,skb,trail['start'],trail['rounds'],True)
    for sa,sb,ds in zip(a,b,trail['states']):
        for aa,bb,d in zip(sa,sb,ds):
            z.fix(z.xor(aa,bb),d)
    s = solver(seconds)
    status = s.solve(z.m)
    out = {'status':s.status_name(status)}
    if status in (cp_model.FEASIBLE,cp_model.OPTIMAL):
        out.update(key=[value(s,v) for v in k], state=[value(s,v) for v in x])
        # Independent Python verification of every round boundary.
        ka = bytes(reversed(out['key']))
        kb = bytes(reversed([a^b for a,b in zip(out['key'],trail['dmk'])]))
        xa = bytes(out['state'])
        xb = bytes(a^b for a,b in zip(xa,trail['states'][0]))
        for i in range(trail['rounds']):
            r = trail['start']+i
            xa, xb = round_range(xa,ka,r,r+1), round_range(xb,kb,r,r+1)
            assert list(a^b for a,b in zip(xa,xb)) == trail['states'][i+1]
        out['independently_verified'] = True
    return out


def tests():
    # Exhaustive small-word LM/DP equivalence, plus direct 8-bit enumeration.
    checked = 0
    for a,b,c in itertools.product(range(8),repeat=3):
        valid = not ((a^b^c)&1)
        for i in range(2):
            if (a>>i&1)==(b>>i&1)==(c>>i&1):
                valid &= ((a^b^c)>>(i+1)&1)==(a>>i&1)
        w = sum(not (a>>i&1)==(b>>i&1)==(c>>i&1) for i in range(2))
        assert xdp_add(a,b,c,3) == (2**-w if valid else 0)
        checked += 1
    rng = np.random.default_rng(123)
    u,v = np.indices((256,256))
    for _ in range(20):
        a,b = map(int,rng.integers(0,256,2))
        hist = np.bincount((((u+v)&255)^(((u^a)+(v^b))&255)).ravel(),minlength=256)
        for c in range(256):
            assert hist[c]/65536 == xdp_add(a,b,c)
            checked += 1
    # Exhaustive universal MSB identity across all constants and byte values.
    assert np.all((((u^128)+v)&255) == (((u+v)&255)^128))
    return dict(xdp_checks=checked, mismatches=0, msb_identity_cases=65536)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--seconds',type=float,default=30)
    ap.add_argument('--rounds',type=int,nargs='+',default=[8,10,12,14,16,18,20,22,24])
    ap.add_argument('--general',action='store_true')
    ap.add_argument('--concrete-search',action='store_true',help='enforce a shared concrete key/data pair inside search')
    ap.add_argument('--output',default=str(Path(__file__).with_name('hight_rk_cpsat_results.json')))
    args = ap.parse_args()
    results = {'cipher':self_test(),'validation':tests(), 'trails':[],
               'semantics':'Exact local XDP weights; internal round ranges, no whitening. Not exact whole-trail probabilities. Inspect realizable before treating a candidate as a full trail.',
               'sources':['https://datatracker.ietf.org/doc/html/draft-kisa-hight-00',
                          'https://raw.githubusercontent.com/weidai11/cryptopp/master/TestVectors/hight.txt']}
    print(' R start status       w_D bound seconds empirical',flush=True)
    for r in args.rounds:
        row = search(r,min(30,args.seconds),args.general,args.concrete_search)
        if 'weight' in row:
            row['concrete_pair'] = concrete_pair(row)
            row['realizable'] = {'OPTIMAL':True,'FEASIBLE':True,'INFEASIBLE':False}.get(row['concrete_pair']['status'])
            if r in (10,12):
                row['empirical'] = empirical(row)
        results['trails'].append(row)
        print(r,row.get('start'),row['status'],row.get('weight'),row['lower_bound'],round(row['seconds'],2),row.get('empirical',{}).get('interpretation',''),flush=True)
        Path(args.output).write_text(json.dumps(results,indent=2)+'\n')
    results['boomerang_screen'] = screen(results['trails'])
    Path(args.output).write_text(json.dumps(results,indent=2)+'\n')
    print('Quartet screen:', {s:sum(r['exact_quartet']['status']==s for r in results['boomerang_screen']['rows']) for s in ('OPTIMAL','FEASIBLE','INFEASIBLE','UNKNOWN')},flush=True)
    print('No exact whole-trail probability or SOTA improvement is claimed.',flush=True)


def quartet_screen(upper, lower, seconds=2):
    """Exact four-key, four-execution SAT screen at absolute round zero.

    Upper differences hold horizontally and lower differences vertically.
    Both whitening transformations and round 31's rotation exception included.
    SAT proves existence only; UNKNOWN does not reject a candidate.
    """
    adapted = []
    for trail,offset in ((upper,0),(lower,upper['rounds'])):
        if trail['mode'] == 'msb':
            required = {}
            for j,d in enumerate(trail['dsk']):
                idx = key_index(4*offset+j)
                if idx in required and required[idx] != d:
                    return {'status':'INFEASIBLE','reason':'inconsistent MSB schedule at target phase',
                            'absolute_start':0,'includes_whitening':True}
                required[idx] = d
            trail = dict(trail,dmk=[required.get(i,0) for i in range(16)])
        adapted.append(trail)
    upper,lower = adapted
    z = Model()
    k00 = [z.byte() for _ in range(16)]
    k01 = [z.xor(b,z.const(d)) for b,d in zip(k00,upper['dmk'])]
    k10 = [z.xor(b,z.const(d)) for b,d in zip(k00,lower['dmk'])]
    k11 = [z.xor(b,z.const(d)) for b,d in zip(k01,lower['dmk'])]
    n0, n1 = upper['rounds'], lower['rounds']
    histories, inputs, outputs, schedules = [], [], [], []
    for key in (k00,k01,k10,k11):
        x = [z.byte() for _ in range(8)]
        inputs.append(x)
        x = x[:]
        for j in range(4):
            x[2*j] = (z.actual_add if j % 2 == 0 else z.xor)(x[2*j],key[12+j])
        sk = z.schedule(key)
        schedules.append(sk)
        hs = z.rounds(x,sk,0,n0+n1,True)
        histories.append(hs)
        out = hs[-1][:]
        for j in range(4):
            out[2*j] = (z.actual_add if j % 2 == 0 else z.xor)(out[2*j],key[j])
        outputs.append(out)
    for p,q,trail,offset in ((0,1,upper,0),(2,3,upper,0),
                              (0,2,lower,n0),(1,3,lower,n0)):
        for j,d in enumerate(trail['dsk']):
            t = 4*offset+j
            z.fix(z.xor(schedules[p][t],schedules[q][t]),d)
        for step,delta in enumerate(trail['states']):
            # Stored reduced trails retain rotation; absolute round 31 does not.
            if offset+step == 32:
                delta = delta[1:]+delta[:1]
            for a,b,d in zip(histories[p][offset+step],histories[q][offset+step],delta):
                z.fix(z.xor(a,b),d)
    # Require equal external horizontal/vertical differences after whitening.
    for p,q,r,t,blocks in ((0,1,2,3,inputs),(0,2,1,3,outputs)):
        for a,b,c,d in zip(blocks[p],blocks[q],blocks[r],blocks[t]):
            z.fix(z.xor(a,b,c,d),0)
    ss = solver(seconds)
    status = ss.solve(z.m)
    result = {'status':ss.status_name(status),'seconds':ss.wall_time,
              'absolute_start':0,'includes_whitening':True,
              'meaning':'exact existence, not probability or key-recovery complexity'}
    if status in (cp_model.OPTIMAL,cp_model.FEASIBLE):
        result['keys'] = [[value(ss,b) for b in k] for k in (k00,k01,k10,k11)]
        result['plaintexts'] = [[value(ss,b) for b in x] for x in inputs]
        result['ciphertexts'] = [[value(ss,b) for b in x] for x in outputs]
        from hight_cipher import HIGHT, whiten
        for ix,(key,pt) in enumerate(zip(result['keys'],result['plaintexts'])):
            cipher = HIGHT(bytes(reversed(key)))
            state = pt[:]
            whiten(state,cipher.wk[:4])
            for r in range(n0+n1+1):
                assert state == [value(ss,b) for b in histories[ix][r]]
                if r < n0+n1:
                    state = list(round_range(state,bytes(reversed(key)),r,r+1))
        for key,pt,ct in zip(result['keys'],result['plaintexts'],result['ciphertexts']):
            # For reduced ranges this API retains the last rotation.
            got = HIGHT(bytes(reversed(key))).encrypt(bytes(reversed(pt)),n0+n1,
                                                      final_swap=n0+n1<32)
            assert list(reversed(got)) == ct
        result['independently_verified'] = True
    return result


def screen(trails):
    rows = []
    for a,b in itertools.product(trails,repeat=2):
        if a['rounds']+b['rounds'] > 32 or 'weight' not in a or 'weight' not in b:
            continue
        w = 2*(a['weight']+b['weight'])
        rows.append(dict(r0=a['rounds'],r1=b['rounds'],local_product_exponent=w,
                         exceeds_random_64bit_baseline=w<64,
                         status='local-product heuristic',
                         exact_quartet=quartet_screen(a,b)))
    return dict(rows=rows, exact_attack_claim=False,
                reference={'authors':'Koo–Hong–Kwon, ICISC 2010','rounds':32,
                           'time_log2':123.17,'data_log2':57.84,'provenance':'user-supplied comparison target'},
                conclusion='No key-recovery complexity or SOTA improvement follows from local trail weights.')


if __name__ == '__main__':
    main()
