#!/usr/bin/env python3
"""Validate saved v7 reports and replay concrete witnesses without any solver."""
import gzip
import hashlib
import json
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent

def digest(path):
    return hashlib.sha256((ROOT / path).read_bytes()).hexdigest()

def read(path):
    raw = (ROOT / path).read_bytes()
    return json.loads(gzip.decompress(raw) if path.endswith('.gz') else raw)

def bound(ref):
    assert digest(ref['artifact']) == ref['sha256'], ref['artifact']
    return read(ref['artifact'])

def validate():
    p = read('reports/proof_provenance.json')
    checker = digest('src/formal_equiv_cec.py')
    assert p['packaged_checker_sha256'] == checker
    run_checker = p['hybrid_sat_run_checker_sha256']
    assert run_checker == '8b6ee698795e34b11c386cf5b684da41e20e4b38cb639a2158be07a0ee6e8d8e'
    cpp = p['independent_cpp_verifier']
    assert cpp['artifact'] == 'src/independent_bdd_verifier_v72.cpp'
    assert cpp['sha256'] == digest(cpp['artifact'])
    assert p['upstream_solver_commits'] == {
        'kissat': {'version': '4.0.4', 'commit': '8af8e56f174b778aef3aa45af9f739b2a5f492c2'},
        'drat-trim': {'commit': '2e3b2dc0ecf938addbd779d42877b6ed69d9a985'}}
    assert {h['key'] for h in p['headlines']} == {'fixedV4', 'variableV4'}
    assert all(h['two_machine_verified'] is True for h in p['headlines'])
    assert all('independent_replay' not in r and not r.get('two_machine_verified') for r in p['archived_certificates'])
    sys.path.insert(0, str(ROOT / 'src'))
    from formal_equiv_cec import parse, evaluate, value, reference_sha
    def replay(path, inputs, expected, actual, gate, op, line=None):
        c = parse(ROOT / path)
        assert len(inputs) == len(c.inputs) and len(expected) == len(actual) == 256
        assert set(inputs + expected + actual) <= {'0', '1'} and expected != actual
        vec = list(map(int, inputs))
        def output(circuit):
            vals = evaluate(circuit, vec, 1)
            return ''.join(str(value(vals, x, 1)) for x in circuit.outputs)
        assert output(reference_sha(len(vec) == 768)) == expected
        assert output(c) == expected
        idx = c.names.index(gate)
        original, args = c.nodes[idx]
        assert original == op and original in ('XOR', 'XNOR')
        if line is not None: assert c.lines[idx] == line
        c.nodes[idx] = ('XNOR' if original == 'XOR' else 'XOR', args)
        assert output(c) == actual
    def hex_bits(s):
        assert len(s) % 8 == 0
        return ''.join(str((int(s[i:i+8], 16) >> j) & 1) for i in range(0, len(s), 8) for j in range(32))
    assert [m['machine'] for m in p['machines']] == ['studio_ultra', 'mzr2']
    for machine, seconds, fixed_pure, hardware, os in zip(p['machines'], (1441.95,1326.69), (16407,16423), ('Apple M3 Ultra','Apple M4 Pro'), ('macOS 26.5.2','macOS 26.5.1')):
        assert (machine['hardware'],machine['os']) == (hardware,os)
        d = bound(machine['hybrid_certificate'])
        raw = (ROOT / machine['hybrid_certificate']['artifact']).read_bytes()
        assert raw[4:8] == b'\0'*4
        assert d['status'] == 'UNIVERSALLY_EQUIVALENT' and d['hybrid_sat'] and not d['pure_sat']
        assert d['checker_sha256'] == run_checker and d['drat_checked']
        assert round(d['seconds'], 2) == seconds and machine['seconds'] == d['seconds']
        assert len(d['circuits']) == len(machine['circuits']) == 2
        for c, summary, key, pure, total, cpp_total, cpp_seconds in zip(d['circuits'],machine['circuits'],('fixedV4','variableV4'),(fixed_pure,16976),(19255,19776),(18783,19104), ((66.00,48.76) if machine['machine']=='studio_ultra' else (64.92,45.40))):
            assert summary['key'] == key
            headline = next(h for h in p['headlines'] if h['key'] == key)
            assert c['sha256'] == summary['circuit_sha256'] == headline['circuit_sha256']
            assert hashlib.sha256(gzip.decompress((ROOT/c['file']).read_bytes())).hexdigest() == c['sha256']
            assert c['status'] == 'UNIVERSALLY_EQUIVALENT' and c['continuity']
            assert c['checker_sha256'] == run_checker and c['drat_checked'] and not c['rejected_cut_pairs']
            assert c['pure_sat_obligations'] == summary['pure_sat_obligations'] == pure
            assert c['bdd_assisted_obligations'] == c['bdd_lemmas_injected'] == summary['bdd_assisted_obligations'] == total-pure
            assert c['lemmas'] == summary['obligations'] == total
            assert sum(len(b['obligations']) for b in c['batches']) == total
            assert sum(len(b['obligations']) for b in c['batches'] if b['bdd_lemmas_injected']==0) == pure
            for b in c['batches']:
                assert b['status']=='UNSAT' and b['exit_code']==20 and b['drat_checked'] and b['cnf_audit']
                assert b['drat_trim_output'].strip() == 's VERIFIED'
                assert len(b['cnf_sha256']) == len(b['drat_sha256']) == 64
                if b['bdd_lemmas_injected']==0: assert not b['bdd_reductions']
            cd = bound(summary['cpp_certificate'])
            assert cd['file']==c['file'] and cd['status']=='UNIVERSALLY_EQUIVALENT'
            assert cd['n_inputs']==c['input_bits'] and cd['n_outputs']==cd['outputs_verified']==summary['cpp_outputs_verified']==256
            assert cd['obligations_verified']==summary['cpp_obligations']==cpp_total
            assert cd['cut_rejections']==summary['cpp_cut_rejections']==summary['cut_rejections']==0
            assert cd['self_test_passed'] and round(cd['seconds'],2)==cpp_seconds and cd['seconds']==summary['cpp_seconds']
            n=cd['negative_control']
            assert n['passed'] and n['robdd_caught'] and n['counterexample_replayed']
            replay(c['file'],hex_bits(n['input_words_hex']),hex_bits(n['expected_output_interface_words_hex']),hex_bits(n['actual_output_interface_words_hex']),n['gate_wire'],n['flipped_from'])
        n=bound(machine['deep_witness'])
        assert n['status']=='DETECTED_BDD_MISMATCH' and n['full_circuit_counterexample_verified']
        assert n['checker_sha256']==run_checker and n['circuit_sha256']==d['circuits'][0]['sha256']
        replay(d['circuits'][0]['file'],n['primary_input_bits'],n['reference_output_bits'],n['mutated_output_bits'],n['gate'],n['original_op'],n['source_line'])
    assert read('reports/formal-equiv/negative-controls/sha256_deep_bdd.json') == bound(p['machines'][1]['deep_witness'])
    refs = p['v72_evidence']
    n = bound(refs['deep_sat_control'])
    assert n['checker_sha256'] == checker
    assert n['status'] == 'SAT' and n['exit_code'] == 10 and n['pure_sat']
    assert n['bdd_lemmas_injected'] == 0 and not n['bdd_reductions']
    assert n['model_cnf_verified'] and n['sat_model_verified'] and n['full_circuit_counterexample_verified']
    assert n['primary_input_source'] == 'independent concrete vector; not the abstract cone SAT model'
    assert n['circuit_sha256'] == p['headlines'][0]['circuit_sha256']
    circuit = read('reports/mockturtle_xag_resub_benchmark.json')[1]['input_slp']
    replay(circuit,n['primary_input_bits'],n['reference_output_bits'],n['mutated_output_bits'],n['gate'],n['original_op'],n['source_line'])
    return p

if __name__ == '__main__':
    validate()
    print('PASS: two-machine hybrid-SAT and C++ reports, hashes, counts, and six concrete deep-corruption witness replays')
