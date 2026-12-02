#!/usr/bin/env python3
"""Executable early-abort audit helper library for HIGHT; never promote a model to an attack.

Imported library module providing `Expressions` and algebraic outer-boundary helpers
for `hight_32r_sub60_relay.py` and `hight_path1_relay_boomerang.py`.
Byte arrays use X0..X7 / MK0..MK15. Python reference public keys are reversed.
The DP is exact *within its explicitly independent-filter cost model*, not an
exact cryptanalytic time bound. Tests use vector differences (not almost-always
false predicates) and planted true pairs. No secret is disclosed to the full
round tracer. The reduced demo explicitly discloses 15 bytes; it is a regression
control, NOT a successful 14-round sandwich key-recovery experiment.
"""
import argparse
import ctypes
from fractions import Fraction
from functools import lru_cache
import hashlib
import itertools
import json
import math
from pathlib import Path
import random
import time

from hight_cipher import DELTA, F0_TABLE, F1_TABLE, HIGHT, key_schedule, round_function, whiten

HERE = Path(__file__).resolve().parent
SOURCE = HERE / 'hight_32r_full_keyrec_results.json'


def ki(t):
    block, j = divmod(t, 16)
    return ((j % 8 - block) % 8) + (8 if j >= 8 else 0)


def xor(a, b):
    return [x ^ y for x, y in zip(a, b)]


def outer(x, mk, side, top, reverse=False):
    """External -> boundary, or exact inverse; includes standard whitening."""
    wk, sk = key_schedule(bytes(mk[::-1]))
    x = list(x)
    inv = (side == 'bottom') ^ reverse
    rounds = range(top) if side == 'top' else range(top + 22, 32)
    if not reverse:
        whiten(x, wk[:4] if side == 'top' else wk[4:], inv)
    for r in reversed(rounds) if inv else rounds:
        if inv and r != 31:
            x = x[1:] + x[:1]
        x = round_function(x, sk[4*r:4*r+4], inv)
        if not inv and r != 31:
            x = x[-1:] + x[:-1]
    if reverse:
        whiten(x, wk[:4] if side == 'top' else wk[4:], inv)
    return x


class Expressions:
    """Hash-consed byte expressions with exact XOR cancellation.

    Syntactic support proves sufficiency. Concrete witnesses for every retained
    edge prove necessity for arbitrary external pairs, not under a structure's
    conditioned distribution. No unsupported claim of algebraic minimality.
    """
    def __init__(self):
        self.nodes = []
        self.ids = {}

    def node(self, op, *args):
        item = (op, *args)
        if item not in self.ids:
            self.ids[item] = len(self.nodes)
            self.nodes.append(item)
        return self.ids[item]

    def const(self, n):
        return self.node('c', n & 255)

    def bxor(self, a, b):
        terms = set()
        value = 0
        for n in (a, b):
            children = self.nodes[n][1:] if self.nodes[n][0] == 'xor' else (n,)
            for c in children:
                if self.nodes[c][0] == 'c':
                    value ^= self.nodes[c][1]
                elif c in terms:
                    terms.remove(c)
                else:
                    terms.add(c)
        if value:
            terms.add(self.const(value))
        if not terms:
            return self.const(0)
        if len(terms) == 1:
            return next(iter(terms))
        return self.node('xor', *sorted(terms))

    @lru_cache(None)
    def support(self, n):
        op, *args = self.nodes[n]
        if op == 'k':
            return frozenset(args)
        if op in ('c', 'p'):
            return frozenset()
        return frozenset().union(*(self.support(a) for a in args))

    @lru_cache(None)
    def cone(self, n):
        op, *args = self.nodes[n]
        if op in ('c', 'p', 'k'):
            return frozenset()
        return frozenset([n]).union(*(self.cone(a) for a in args))


def trace(side, top, dk):
    e = Expressions()
    results = []
    for branch in (0, 1):
        k = [e.node('k', i) for i in range(16)]
        if branch:
            k = [e.bxor(v, e.const(d)) for v, d in zip(k, dk)]
        x = [e.node('p', 8*branch+i) for i in range(8)]
        inv = side == 'bottom'
        off = 0 if inv else 12
        for j in range(4):
            x[2*j] = (e.bxor(x[2*j], k[off+j]) if j % 2 else
                      e.node('sub' if inv else 'add', x[2*j], k[off+j]))
        rounds = range(top+22, 32) if inv else range(top)
        for r in reversed(rounds) if inv else rounds:
            if inv and r != 31:
                x = x[1:] + x[:1]
            for j in range(4):
                sk = e.node('add', k[ki(4*r+j)], e.const(DELTA[4*r+j]))
                f = e.node('f0' if j % 2 else 'f1', x[2*j])
                if j % 2:
                    x[2*j+1] = e.bxor(x[2*j+1], e.node('add', f, sk))
                else:
                    x[2*j+1] = e.node('sub' if inv else 'add', x[2*j+1], e.bxor(f, sk))
            if not inv and r != 31:
                x = x[-1:] + x[:-1]
        results.append(x)
    roots = [e.bxor(a, b) for a, b in zip(*results)]
    return [sorted(e.support(n)) for n in roots], [len(e.cone(n)) for n in roots]


def activity_bound(side, top, diff, dk):
    """Sound zero/nonzero-support abstraction; not a probability calculation."""
    x = [bool(v) for v in diff]
    inv = side == 'top'
    rounds = range(top) if inv else range(top+22, 32)
    history = [list(x)]
    for r in reversed(rounds) if inv else rounds:
        if inv and r != 31:
            x = x[1:] + x[:1]
        for j in range(4):
            x[2*j+1] |= x[2*j] or bool(dk[ki(4*r+j)])
        if not inv and r != 31:
            x = x[-1:] + x[:-1]
        history.append(list(x))
    for j in range(4):
        x[2*j] |= bool(dk[(12 if inv else 0)+j])
    history.append(list(x))
    return x, history


def verify(side, top, diff, dk, trials, rng):
    deps, costs = trace(side, top, dk)
    needed = set().union(*map(set, deps))
    witnesses = [set() for _ in range(8)]
    active, history = activity_bound(side, top, diff, dk)
    seen_active = set()
    predicate_witnesses = set()
    checks = 0
    for t in range(trials):
        mk = list(rng.randbytes(16))
        other = xor(mk, dk)
        # A planted true pair is generated only for tracer verification.
        boundary = list(rng.randbytes(8))
        a = outer(boundary, mk, side, top, True)
        b = outer(xor(boundary, diff), other, side, top, True)
        ext_diff = xor(a, b)
        seen_active.update(i for i, v in enumerate(ext_diff) if v)
        assert all(active[i] or not v for i, v in enumerate(ext_diff))
        assert xor(outer(a, mk, side, top), outer(b, other, side, top)) == diff
        altered = [v if i in needed else rng.randrange(256) for i, v in enumerate(mk)]
        assert xor(outer(a, altered, side, top), outer(b, xor(altered, dk), side, top)) == diff
        checks += 1
        if t < 256:
            for i in needed - predicate_witnesses:
                changed_key = mk[:]
                changed_key[i] ^= rng.randrange(1,256)
                changed_diff = xor(outer(a, changed_key, side, top),
                                   outer(b, xor(changed_key, dk), side, top))
                if changed_diff != diff:
                    predicate_witnesses.add(i)
        # Random independent pairs: test vector values, not rare boolean matches.
        a, b = list(rng.randbytes(8)), list(rng.randbytes(8))
        original = xor(outer(a, mk, side, top), outer(b, other, side, top))
        new = xor(outer(a, altered, side, top), outer(b, xor(altered, dk), side, top))
        assert new == original
        checks += 1
        # Every trial tests one individual output's outside-support randomization.
        j = t % 8
        altered = [v if i in deps[j] else rng.randrange(256) for i, v in enumerate(mk)]
        new = xor(outer(a, altered, side, top), outer(b, xor(altered, dk), side, top))
        assert new[j] == original[j]
        checks += 1
        if t < 256:
            for i in range(16):
                altered = mk[:]
                altered[i] ^= rng.randrange(1, 256)
                new = xor(outer(a, altered, side, top), outer(b, xor(altered, dk), side, top))
                for j in range(8):
                    if new[j] != original[j]:
                        assert i in deps[j]
                        witnesses[j].add(i)
    missing = [sorted(set(d)-w) for d, w in zip(deps, witnesses)]
    assert not any(missing), (side, top, missing)
    assert seen_active == {i for i, v in enumerate(active) if v}
    return dict(side=side, byte_dependencies=deps, key_bytes=sorted(needed),
                expression_operation_counts=costs, trials=trials, vector_checks=checks,
                mismatches=0, every_dependency_has_necessity_witness=True,
                minimality_scope='arbitrary external pair vector; no structure-conditioned per-byte minimality claim',
                boolean_predicate_necessary_key_bytes=sorted(predicate_witnesses),
                boolean_predicate_minimality_certified=predicate_witnesses==needed,
                excluded_key_bytes=sorted(set(range(16))-needed),
                whole_side_randomization_vacuous=len(needed)==16,
                active_external_bytes=sorted(seen_active),
                activity_history=history, exact_active_support_verified=True,
                free_zero_byte_filter_bits=8*(8-len(seen_active)),
                subkeys=[dict(SK=t, MK=ki(t), delta=DELTA[t]) for t in
                         (range(4*top) if side=='top' else range(4*(top+22),128))])


def schedule_model(rows, nbytes=16):
    """Exact subset DP over all 16! byte orders, with rational model costs.

    Each unlocked endpoint-byte test is applied to TWO quartet edges, credited
    with 16 independent bits. That credit is explicitly UNVERIFIED. Cost unit
    is a DAG operation, counting each equality separately without shared work.
    Does not account for structure constraints, enumeration, sorting or ranking.
    Optimize only this finite model, not all possible key-recovery algorithms.
    """
    masks, work = [], []
    for row in rows:
        for d, c in zip(row['byte_dependencies'], row['expression_operation_counts']):
            masks.append(sum(1 << j for j in d))
            work.append(2*c + 2)  # two pair expressions and two equalities
    size = 1 << nbytes
    unlocked = [sum(1 << i for i, d in enumerate(masks) if d & s == d) for s in range(size)]
    bits = [16*u.bit_count() for u in unlocked]
    dp, previous = [None]*size, [None]*size
    # Scale by 2^256 so all costs are integers. Initial Q is factored out.
    dp[0] = sum(work[i] for i in range(16) if unlocked[0] >> i & 1) << 256
    for s in range(1, size):
        todo = s
        best = None
        while todo:
            bit = todo & -todo
            todo -= bit
            p = s ^ bit
            newly = unlocked[s] ^ unlocked[p]
            cost = sum(work[i] for i in range(16) if newly >> i & 1)
            candidate = dp[p] + ((cost + 1) << (256 + 8*s.bit_count() - bits[p]))
            if best is None or candidate < best:
                best, previous[s] = candidate, (p, bit.bit_length()-1)
        dp[s] = best
    order, s = [], size-1
    while s:
        p, b = previous[s]
        order.append(b)
        s = p
    order.reverse()
    stages, s = [], 0
    for b in order:
        p, s = s, s | (1 << b)
        newly = unlocked[s] ^ unlocked[p]
        stages.append(dict(guess_MK=b, guessed_bits=8*s.bit_count(),
                           newly_tested_endpoint_bytes=[['top' if i<8 else 'bottom', i%8] for i in range(16) if newly >> i & 1],
                           assumed_cumulative_filter_bits=bits[s],
                           expected_candidate_quartets_per_initial_Q=str(Fraction(256**s.bit_count(), 1 << bits[s]))))
    return dict(status='conditional independence model, NOT an attack complexity',
                states=size, optimal_within='all one-byte orders, immediate checks, stated additive cost',
                stages=stages, scaled_operation_cost_per_initial_Q=str(Fraction(dp[-1], 1 << 256)),
                total_assumed_filter_bits=bits[-1],
                remaining_exhaustive_bits=128-8*len(set().union(*(set(r['key_bytes']) for r in rows))),
                normalization_model_operations_per_full_HIGHT=516,
                normalization_scope='128 key additions + 384 round primitives + 4 whitening primitives; constant lookup cost, rotations free',
                full_HIGHT_equivalent_time=None,
                reason='DAG cost is not full-cipher cost; joint survival and key ranking unverified')


def ceil_sqrt(x):
    n = math.isqrt(x.numerator // x.denominator)
    return n if n*n*x.denominator == x.numerator else n+1


def data_model(h, active):
    # One expected right quartet; no confidence/success guarantee.
    n = ceil_sqrt(Fraction(1 << 64) / h)
    structure = 1 << (8*active)
    count = (n + structure-1)//structure
    actual = count*structure
    feasible = actual <= (1 << 64)
    assert n <= 1 << 64 and actual <= 1 << 64 and 4*actual <= 4*(1 << 64)
    return dict(probability_input_rational=str(h), ideal_pairs_per_list=str(n),
                ideal_total_data_blocks=str(4*n), ideal_log2_D=math.log2(4*n),
                ideal_ciphertext_payload_bytes=str(32*n),
                structure_size=str(structure), structures_per_key=str(count),
                rounded_D_key=str(actual), rounded_total_D=str(4*actual),
                log2_rounded_D=math.log2(4*actual), within_codebook=feasible,
                expected_right_quartets_ideal=str(Fraction(n*n,1 << 64)*h),
                expected_right_quartets_rounded=str(Fraction(actual*actual,1 << 64)*h),
                raw_cross_pairs_per_top_edge=str(count*structure*structure),
                raw_quartets=str((count*structure*structure)**2),
                four_ciphertext_lists_payload_bytes=str(32*actual),
                four_plaintext_ciphertext_lists_payload_bytes=str(64*actual),
                memory_scope='logical fixed-width payload only; excludes indexes, tables and Python objects',
                exact_full_attack_T=None, exact_full_attack_M=None,
                assumption='N^2 * 2^-64 * h signal model; structure enumeration and joint distributions unproved')


def filter_counterexample():
    # Adding a guessed constant to both inputs preserves an MSB XOR difference.
    counts = [sum((((x+k)&255)^(((x^128)+k)&255)) == 128 for k in range(256))
              for x in range(256)]
    assert counts == [256]*256
    return dict(operation='(x+k) XOR ((x XOR 0x80)+k) mod 256',
                exhaustive_x_k_cases=65536, surviving_key_values_per_x=256,
                filter_bits=0, claimed_universal_8_bit_reduction=False)


class Native:
    def __init__(self):
        self.lib = ctypes.CDLL(str(HERE/'hight_rk_engine.so'))
        self.buf = lambda x: (ctypes.c_uint8*len(x))(*x)
        self.lib.hight_round_range.argtypes = [ctypes.POINTER(ctypes.c_uint8)]*2 + [ctypes.c_int]*3 + [ctypes.POINTER(ctypes.c_uint8)]
        self.lib.hight_round_range.restype = ctypes.c_int

    def run(self, p, k, start=5, rounds=16, inv=False):
        out = (ctypes.c_uint8*8)()
        rc = self.lib.hight_round_range(self.buf(p), self.buf(k), start, rounds, int(inv), out)
        assert rc == 0
        return list(out)


def reduced_control(rng, keys=8):
    """16 absolute rounds [5,21), no whitening; 15 disclosed key bytes.

    Actual encryptions, differential output-byte early rejection, then a known
    pair to disambiguate. No internal states or planted right pairs are used.
    This control does not implement the requested 1+14+1 rectangle attack.
    """
    native = Native()
    records = []
    for _ in range(keys):
        secret = list(rng.randbytes(16))
        ps = [list(rng.randbytes(8)) for _ in range(3)]
        cs = [native.run(p, secret) for p in ps]
        # Independent reference including absolute round rotations.
        _, sk = key_schedule(bytes(secret[::-1]))
        for p, c in zip(ps, cs):
            x = p[:]
            for r in range(5,21):
                x = round_function(x, sk[4*r:4*r+4])
                x = x[-1:]+x[:-1]
            assert x == c and native.run(c, secret, inv=True) == p
        unknown = 7
        template = secret[:]
        template[unknown] = 0
        target = xor(cs[0], cs[1])
        survivors, counts = [], [0]*9
        for guess in range(256):
            key = template[:]
            key[unknown] = guess
            d = xor(native.run(ps[0], key), native.run(ps[1], key))
            for j in range(8):
                counts[j] += 1
                if d[j] != target[j]:
                    break
            else:
                counts[8] += 1
                if native.run(ps[2], key) == cs[2]:
                    survivors.append(guess)
        assert survivors == [secret[unknown]]
        records.append(dict(recovered_MK7=survivors[0], true_MK7=secret[unknown],
                            equality_evaluations_by_stage=counts,
                            exact_native_16_round_calls=512+counts[8]+6,
                            all_other_15_key_bytes_disclosed=True))
    return dict(status='passed limited-subspace differential early-abort regression control',
                requested_rectangle_demo_completed=False, start=5, rounds=16,
                whitening=False, random_keys=keys, recovered_all=True, records=records,
                limitation='No 14r sandwich used; ciphertext-byte comparisons abort, full encryptions do not. Not evidence of a full-key attack.')


def verify_msb_schedule():
    cases = 0
    for delta in DELTA:
        for k in range(256):
            assert (((k+delta)&255) ^ (((k^128)+delta)&255)) == 128
            cases += 1
    return dict(exhaustive_byte_cases=cases, mismatches=0,
                scope='MSB XOR/add key relation propagates exactly, for every master key; does not certify a trail probability')


def verify_optimizer():
    # Exhaust all 4! orders in a toy instance with the same 16 endpoint tests.
    rows = [dict(byte_dependencies=[[i%4] if i<4 else [i%4,(i+1)%4] for i in range(8)],
                 expression_operation_counts=[i+1 for i in range(8)],key_bytes=list(range(4))) for _ in range(2)]
    got = schedule_model(rows,4)
    masks = [sum(1 << j for j in d) for row in rows for d in row['byte_dependencies']]
    work = [2*c+2 for row in rows for c in row['expression_operation_counts']]
    costs = []
    for order in itertools.permutations(range(4)):
        guessed, done, total = 0, set(), Fraction(0)
        for step,b in enumerate(order,1):
            guessed |= 1 << b
            newly = {i for i,m in enumerate(masks) if m & guessed == m} - done
            total += Fraction(256**step, 1 << (16*len(done))) * (1+sum(work[i] for i in newly))
            done |= newly
        costs.append(total)
    assert Fraction(got['scaled_operation_cost_per_initial_Q']) == min(costs)
    return dict(exhaustive_orders=24, optimal_cost_matches=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--trials', type=int, default=10000)
    ap.add_argument('--seed', type=int, default=0xEA320022)
    ap.add_argument('--output', type=Path, default=HERE/'hight_32r_early_abort_kr_results.json')
    args = ap.parse_args()
    if args.trials < 256:
        ap.error('--trials must be >=256 for necessity witnesses')
    started = time.monotonic()
    raw = SOURCE.read_bytes()
    source = json.loads(raw)
    rng = random.Random(args.seed)
    result = dict(schema_version=1, status='completed_audit_full_attack_unestablished',
                  seed=args.seed, source_sha256=hashlib.sha256(raw).hexdigest(),
                  source_status=source['status'],
                  baseline=dict(T_log2=123.17,D_log2=57.84,M=None,
                                weak_key_fraction='1/4 for published headline attack',
                                source='https://research.knu.ac.kr/en/publications/related-key-attack-on-the-full-hight/'),
                  filter_counterexample=filter_counterexample(), placements=[])
    print('Auditing actual differential expressions, support, and early-abort model.', flush=True)
    for top in (3,4,5,6):
        phase = next(p for p in source['phase_search'] if p['rounds']==22 and p['start']==top)
        if not phase['measurements']:
            result['placements'].append(dict(top=top,bottom=10-top,status=phase['status'],
                                             measured_probability=None,exact_T=None,exact_D=None,exact_M=None))
            print(f'{top}+22+{10-top}: no stored compatible phase; no invented probability', flush=True)
            continue
        measurement = min(phase['measurements'], key=lambda m:m['heuristic_exponent'] or math.inf)
        a, b = measurement['upper'], measurement['lower']
        rows = [verify('top',top,a['states'][0],a['dmk'],args.trials,rng),
                verify('bottom',top,b['states'][-1],b['dmk'],args.trials,rng)]
        print(f'{top}+22+{10-top}: {2*args.trials} paired trials passed; optimizing 65,536 subsets', flush=True)
        h = Fraction(1)
        for name, power in [('upper_hull',2),('lower_hull',2),('switch',1)]:
            m = measurement[name]
            h *= Fraction(m['hits'], m['samples'])**power
        # Float exponents are scenario inputs; record exact binary rational used.
        scenarios = [('measured_component_product',h),
                     ('nominal_2^-51.17',Fraction(2.0**-51.17)),
                     ('sibling_penalty_2^-51.62',Fraction(2.0**-51.62)),
                     ('conservative_2^-53',Fraction(1,1 << 53))]
        result['placements'].append(dict(top=top,bottom=10-top,status='conditional model only',
            measured_component_exponent=-math.log2(h), full_distinguisher_verified=measurement['full_distinguisher_verified'],
            dMK_top=a['dmk'],dMK_bottom=b['dmk'],Delta_in=a['states'][0],Nabla_out=b['states'][-1],
            tracer=rows,schedule=schedule_model(rows),
            scenarios={name:data_model(prob,len(rows[0]['active_external_bytes'])) for name,prob in scenarios},
            exact_T=None,exact_D=None,exact_M=None))
    # Cover the requested geometric ranges even when no valid phase exists.
    # These synthetic deltas test machinery only and cannot instantiate an attack.
    result['geometry_only_tests'] = []
    for top in (3,5):
        dt, db = [0]*16, [0]*16
        dt[10], db[15] = 128,128
        rows = [verify('top',top,[0,0,0,0,0,128,71,16],dt,args.trials,rng),
                verify('bottom',top,[0,0,0,0,128,193,34,0],db,args.trials,rng)]
        result['geometry_only_tests'].append(dict(top=top,bottom=10-top,valid_distinguisher=False,tracer=rows))
        print(f'Geometry {top}/{10-top}: {2*args.trials} paired trials passed (synthetic deltas only)', flush=True)
    sibling = next(s for s in source['siblings'] if s['label']=='nontrivial asymmetric sibling')
    penalty = math.log2(sibling['heuristic_expected_hits']/sibling['live']['hits'])
    result['optimizer_validation'] = verify_optimizer()
    result['key_schedule_validation'] = verify_msb_schedule()
    for row in result['placements']:
        if 'schedule' not in row:
            continue
        unit_cost = Fraction(row['schedule']['scaled_operation_cost_per_initial_Q'])
        for scenario in row['scenarios'].values():
            q = int(scenario['raw_quartets'])
            ops = unit_cost*q
            model_t = ops/516 + int(scenario['rounded_total_D'])
            scenario['conditional_DAG_operations'] = str(ops)
            scenario['conditional_normalized_T'] = str(model_t)
            scenario['conditional_log2_T'] = math.log2(model_t)
            scenario['conditional_T_log2_minus_KHK'] = math.log2(model_t)-123.17
            scenario['conditional_false_quartets_all_key_hypotheses'] = str(Fraction(q, 1 << 128))
            scenario['conditional_false_quartets_per_key_hypothesis'] = str(Fraction(q, 1 << 256))
            scenario['remaining_key_completions_per_surviving_hypothesis'] = '1'
            scenario['key_ranking_advantage'] = None
            scenario['conditional_cost_warning'] = 'Naive quartet enumeration with ideal independent filters; excludes ranking, sorting, caches; not an executable full attack or a bound on optimized attacks.'
    result['composition'] = dict(sibling_observed_penalty_bits=penalty,
        requested_penalty_bits=.45, ideal_D_log2_increase=.45/2,
        nominal_to_conservative_probability_loss_bits=53-51.17,
        nominal_to_conservative_ideal_D_log2_increase=(53-51.17)/2,
        guarantee=False, explanation='14r discrepancy is not a rigorous bound for 22r; products of across-key means ignore key correlations.')
    result['reduced_control'] = reduced_control(rng)
    result['unresolved'] = ['22r joint quartet probability and key-population behavior',
        'valid distinguishers for starts 3 and 5',
        'structure-conditioned minimal differential dependencies and filter distributions',
        'actual quartet generation, partial-encryption cache and hash-table implementation',
        'wrong-key ranking threshold and success probability',
        '16r/18r end-to-end sandwich recovery with wholly unknown master key',
        'full attack T/D/M; KHK memory was not available in cited abstract']
    result['seconds'] = time.monotonic()-started
    payload = json.dumps(result,indent=2,allow_nan=False)+'\n'
    assert len(payload.encode()) < 1_000_000
    args.output.write_text(payload)
    print('\nMethod                     log2 D (blocks)   log2 T (full HIGHT)  M bytes')
    print('Koo-Hong-Kwon ICISC 2010    57.84             123.17               not sourced')
    for row in result['placements']:
        if 'scenarios' not in row:
            print(f"{row['top']}+22+{row['bottom']}                    unavailable phase")
        else:
            d = row['scenarios']['measured_component_product']
            print(f"{row['top']}+22+{row['bottom']} ideal signal model {d['ideal_log2_D']:.5f}          unestablished        payload only")
            print(f"  full byte structures     {d['log2_rounded_D']:.5f}          unestablished        {d['four_ciphertext_lists_payload_bytes']}")
            print(f"  naive independent model  {d['log2_rounded_D']:.5f}          {d['conditional_log2_T']:.5f} (model only)")
    print('All executed checks passed; no full-round speedup established.')
    print(f'Saved {args.output} ({len(payload.encode())} bytes)',flush=True)


if __name__ == '__main__':
    main()
