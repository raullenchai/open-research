#!/usr/bin/env python3
"""Standard-library static TeX/BibTeX, evidence consistency and disclosure checks."""
import ast
import gzip
import hashlib
import json
import re
import subprocess
import sys
import tempfile
from pathlib import Path
P=Path(__file__).resolve().parent

def clean(s):return re.sub(r'(?<!\\)%[^\n]*','',s)
def balanced(name,s):
    s=clean(s)
    stack=[]
    for i,c in enumerate(s):
        # A backslash escapes a brace only if it is itself unescaped.
        n=0;j=i-1
        while j>=0 and s[j]=='\\': n+=1;j-=1
        if n%2:continue
        if c=='{':stack.append(i)
        elif c=='}':
            assert stack,f'{name}: extra closing brace at {i}'
            stack.pop()
    assert not stack,f'{name}: unmatched opening braces: {stack}'

def check_v7():
    """Solver-free artifact checks, independent of the paper evidence snapshot."""
    root = P.parent
    def read(path):
        return json.loads((root / path).read_text())
    def digest(path):
        return hashlib.sha256((root / path).read_bytes()).hexdigest()
    def check_hash(path, expected):
        assert digest(path) == expected, f'SHA-256 mismatch: {path}'

    # Importing these generators is tool-free; decode SAT models again rather
    # than trusting a stored witness_verified flag alone.
    sys.path.insert(0, str(root / 'src'))
    from check_column_cells import all_instances, decode_witness
    instances = {spec['name']: (nv, clauses, expected, spec)
                 for nv, clauses, expected, spec in all_instances()}
    cells = read('reports/column_cell_lower_bounds.json')['results']
    assert len(cells) == len(instances) == 14
    assert len({r['name'] for r in cells}) == 14
    assert {r['name']: r['status'] for r in cells} == {
        name: item[2] for name, item in instances.items()}
    assert sum(r['status'] == 'UNSAT' for r in cells) == 9
    with tempfile.TemporaryDirectory(prefix='column-cell-cnf-') as tmp:
        subprocess.run(['python3', '-B', 'src/check_column_cells.py',
                        '--cnf-only', '--out-dir', tmp], cwd=root,
                       check=True, capture_output=True, text=True, timeout=60)
        generated = {p.name: p for p in Path(tmp).glob('*.cnf')}
        packaged = {p.name: p for p in (root / 'reports/sat-cells').glob('*.cnf')}
        assert set(generated) == set(packaged) == {n + '.cnf' for n in instances}
        for name, path in generated.items():
            assert path.read_bytes() == packaged[name].read_bytes(), f'CNF differs: {name}'
    for r in cells:
        nv, clauses, expected, spec = instances[r['name']]
        assert r['truth_spec'] == spec and r['expected_status'] == expected
        assert r['solver_returncode'] == (20 if expected == 'UNSAT' else 10)
        assert r['cnf']['artifact'] == f"reports/sat-cells/{r['name']}.cnf"
        assert r['drat_verified'] is (expected == 'UNSAT')
        if expected == 'SAT':
            assert r['witness_verified'] is True and 'drat' not in r
            assert not (root / r['cnf']['artifact']).with_suffix('.drat').exists()
            assert decode_witness(r['solver_stdout'], nv, clauses, spec) == r['witness']
        else:
            assert r['drat']['artifact'] == f"reports/sat-cells/{r['name']}.drat"
            assert r['drat_trim_returncode'] == 0 and 's VERIFIED' in r['drat_trim_stdout']
        for ext in (('cnf', 'drat') if expected == 'UNSAT' else ('cnf',)):
            ref = r[ext]
            check_hash(ref['artifact'], ref['sha256'])
            assert (root / ref['artifact']).stat().st_size == ref['bytes'] > 0
        lines = (root / r['cnf']['artifact']).read_text().splitlines()
        assert lines[0] == r['cnf_header'] == f'p cnf {nv} {len(clauses)}'
        assert len(lines) - 1 == len(clauses)
        for line in lines[1:]:
            literals = list(map(int, line.split()))
            assert literals[-1] == 0 and all(0 < abs(x) <= nv for x in literals[:-1])

    v4 = read('reports/v4_ablation.json')
    check_hash('src/sha256_v4.py', v4['generator_sha256'])
    for path, expected in v4['dependency_sha256'].items():
        check_hash(path, expected)
    assert len(v4['rows']) == 9 and len(v4['supplementary_variable_rows']) == 3
    all_rows = v4['rows'] + v4['supplementary_variable_rows']
    steps = ['v4_base', '+unit_shift', '+w62_63', '+r0_bypass', '+r63_iv4', '+const_extract (full v4)']
    mechanisms = ['unit_shift', 'w6263', 'r0_bypass', 'r63_iv4', 'const_extract']
    for variable, counts in ((False, [21902,21870,21864,21837,21813,21776]),
                             (True, [22270,22252,22246,22246,22246,22246])):
        rows = [r for r in all_rows if r['variable'] is variable]
        assert [r['step'] for r in rows] == steps
        assert [r['metrics']['AND'] for r in rows] == counts
        previous = None
        for i, r in enumerate(rows):
            m = r['metrics']
            assert r['mechanisms'] == {k: j < i for j, k in enumerate(mechanisms)}
            assert r['generator_sha256'] == v4['generator_sha256']
            assert re.fullmatch('[0-9a-f]{64}', r['slp_sha256'])
            assert sum(m[k] for k in ('AND','XOR','XNOR','NOT')) == m['Gates']
            assert r['incremental_deltas'] == {k: m[k] - previous[k] if previous else 0 for k in v4['metric_order']}
            assert r['delta_and'] == r['incremental_deltas']['AND']
            verification = r['verification']
            assert verification['status'] == 'PASS' and verification['vectors'] == 256
            assert verification['compression_hashlib_cross_checks'] == 256
            assert re.fullmatch('[0-9a-f]{64}', verification['corpus_sha256'])
            previous = m
        archive = v4['archive_comparisons'][int(variable)]
        raw = gzip.decompress((root / archive['file']).read_bytes())
        assert archive['slp_byte_for_byte'] == 'PASS'
        assert hashlib.sha256(raw).hexdigest() == archive['sha256'] == rows[-1]['slp_sha256']

    converged = read('reports/mockturtle_xag_resub_converged.json')
    resub = read('reports/mockturtle_xag_resub_benchmark.json')
    assert len(resub) == len(converged) == 4
    baselines = read('paper/baselines.json')
    export_digests = (
        '0d2b52f64491e51cec0a329951e2ec0778a05ff890fc708a1fc076cec2edb74d',
        '8da3402a5eb6764edd3d09c8974c338ec2ced99ed6c5561dff2c78347f520d8f',
        '5b547cc2c82234b8cce2d89b7949cced3bbd43520c80dd4914c8a43073f1dc3f',
        '1cc0b6c4ca6d19b34d50d77dde9d3872e7dc6eed6395fbfdb64515687d369c40')
    assert tuple(r['export_slp_sha256'] for r in resub) == export_digests
    assert [r['exported']['total_gates'] for r in resub] == [111782,111025,114392,114177]
    assert [r['exported']['not'] for r in resub] == [2271,2485,2030,2436]
    for r, source in zip(resub, converged):
        assert all(r[k] == value for k, value in source.items())
        physical = r['exported']
        assert sum(physical[k] for k in ('and','xor','xnor','not')) == physical['total_gates']
        assert physical['and'] == r['final']['and']
        export_line = (f"EXPORTED {r['export_path']}: AND={physical['and']} "
                       f"XOR={physical['xor']} XNOR={physical['xnor']} "
                       f"NOT={physical['not']} Gates={physical['total_gates']}")
        assert export_line in (root / r['log']).read_text().splitlines()
        raw = gzip.decompress((root / r['packaged_export']).read_bytes())
        assert hashlib.sha256(raw).hexdigest() == r['export_slp_sha256']
        assert r['rounds_to_convergence'] == 2 and r['sim4096_equiv'] is True
        assert r['sim_vectors'] == 4096 and r['sim_seed'] == '0x20261127'
        assert r['mockturtle_commit'] == 'a3f817de4005ee6ae12b4dd1ffcf4a4f910691d7'
        check_hash(r['log'], r['log_sha256'])
        block = (root / r['log']).read_text().split('=== ' + r['name'] + ' ')[1].split('===')[1]
        rounds = re.findall(r'round [12]: (.*)', block)
        assert len(rounds) == 2 and rounds[0] == rounds[1]
        f = r['final']
        assert rounds[0] == f"AND={f['and']} XOR={f['xor']} nodes={f['nodes']} AD={f['and_depth']} GD={f['gate_depth']}"
        path = root / r['input_slp']
        if path.exists():
            raw = path.read_bytes()
            if path.suffix == '.gz': raw = gzip.decompress(raw)
            assert hashlib.sha256(raw).hexdigest() == r['input_slp_sha256']
        else:
            # Upstream NIST inputs are external: bind to the archived inventory.
            ref = next(b for b in baselines if b['path'] == r['input_slp'])
            assert ref['sha256'] == r['input_slp_sha256']
    regenerated = read('reports/mockturtle_xag_resub_regenerated.json')
    assert regenerated['mockturtle_commit'] == resub[0]['mockturtle_commit']
    check_hash(regenerated['driver'], regenerated['driver_sha256'])
    check_hash(regenerated['log'], regenerated['log_sha256'])
    assert len(regenerated['results']) == 4
    for fresh, historical in zip(regenerated['results'], resub):
        for key in ('name', 'final', 'exported', 'rounds_to_convergence', 'sim4096_equiv'):
            assert fresh[key] == historical[key]
    for report in (resub, read('reports/abc_benchmark.json')):
        assert len(report) == 4
        expected_files = ({str(p.relative_to(root)) for p in (root / 'src/baselines').glob('*.cpp')}
                          if report is resub else
                          {'src/baselines/run_abc_final.py', 'src/baselines/xag_mc.genlib',
                           'src/baselines/xag_unit.genlib'})
        for r in report:
            assert set(r['packaged_files_sha256']) == expected_files
            check_hash(r['driver'], r['driver_sha256'])
            for path, expected in r['packaged_files_sha256'].items():
                check_hash(path, expected)
    print('PASS: v7 CNF regeneration (14), cell records (9 UNSAT / 5 SAT), ablation and baseline hashes')



def check_protocol_table(main):
    """Bind printed protocol rows to raw-session medians and exact byte counts."""
    import statistics
    report = json.loads((P.parent/'reports/zk_gc_benchmark.json').read_text())
    assert report['status'] == report['audit']['status'] == 'PASS'
    runs = report['runs']
    assert len(runs) == 180 and sum(not r['warmup'] for r in runs) == 150
    assert all(p['status'] == 'PASS' for r in runs for p in r['parties'])
    summaries = {(r['protocol'], r['N'], r['circuit']): r['parties'][0]
                 for r in report['summaries']}
    for key, summary in summaries.items():
        samples = [r['parties'][0] for r in runs if not r['warmup']
                   and (r['protocol'], r['N'], r['circuit']) == key]
        assert len(samples) == 5
        for metric in ('wall_ms', 'bytes_sent'):
            assert statistics.median(s[metric] for s in samples) == summary[metric]['median']
        assert len({s['bytes_sent'] for s in samples}) == 1
    section = main.split(r'\label{sec:protocol-eval}', 1)[1]
    table = section.split(r'\begin{tabular}', 1)[1].split(r'\end{tabular}', 1)[0]
    comparisons = {'nist_fixed': 'F/N', 'nist_variable': 'V/N', 'bristol_variable': 'V/B'}
    for delta in report['deltas']:
        if delta['N'] not in (64, 256):
            continue
        protocol, n = delta['protocol'], delta['N']
        s = summaries[protocol, n, delta['circuit']]
        base = summaries[protocol, n, delta['baseline']]
        d = delta['parties'][0]
        for metric in ('wall_ms', 'bytes_sent'):
            assert d[metric] == 100 * (s[metric]['median'] / base[metric]['median'] - 1)
        expected = (f"{n} & {comparisons[delta['baseline']]} & "
                    f"{s['wall_ms']['median']:.1f} & {s['bytes_sent']['median']:,} & "
                    f"${d['wall_ms']:+.2f}$ & ${d['bytes_sent']:+.2f}$")
        assert expected in table, f'Protocol table differs from report: {expected}'
    print('PASS: protocol table matches raw-session medians, exact bytes and deltas')


def main():
    check_v7()
    from check_release_evidence import validate
    release=validate()
    files={name:(P/name).read_text() for name in ('main.tex','metrics.tex','refs.bib')}
    for name,s in files.items():balanced(name,s)
    main=clean(files['main.tex']);metrics=files['metrics.tex'];bib=files['refs.bib']
    check_protocol_table(main)
    citekeys=re.findall(r'@\w+\s*\{\s*([^,\s]+)',bib)
    assert len(citekeys)==len(set(citekeys)),'duplicate bibliography keys'
    cites={k.strip() for group in re.findall(r'\\cite\w*\s*(?:\[[^]]*\]\s*)?\{([^}]+)\}',main) for k in group.split(',')}
    assert not cites-set(citekeys),f'undefined citations: {cites-set(citekeys)}'
    refs=set(re.findall(r'\\(?:ref|eqref|pageref)\{([^}]+)\}',main))
    labels=re.findall(r'\\label\{([^}]+)\}',main)
    assert len(labels)==len(set(labels)) and refs<=set(labels),'invalid cross references'
    defs=set(re.findall(r'\\csname metric([^\\]+)\\endcsname',metrics))
    uses=set(re.findall(r'\\m\{([^}]+)\}',main))
    assert uses<=defs,f'undefined metric macros: {uses-defs}'
    stack=[]
    for op,env in re.findall(r'\\(begin|end)\{([^}]+)\}',main):
        if op=='begin':stack.append(env)
        else:assert stack and stack.pop()==env,f'environment mismatch: {env}'
    assert not stack,'unclosed environment'
    published='\n'.join(files.values())
    forbidden=[r'/'+'Users/',r'/'+'home/',r'/'+'private/',r'/tmp/',r'file://',r'\b(?:\d{1,3}\.){3}\d{1,3}\b',r'\b(?:Codex|Astra|Fable|NVIDIA)\b',r'Project\s*#\s*2',r'Mac fleet',r'task-\d+']
    for pattern in forbidden:assert not re.search(pattern,published,re.I),f'private/internal content: {pattern}'
    for path in P.glob('*.py'):ast.parse(path.read_text(),filename=path.name)
    ablation=json.loads((P/'ablation.json').read_text())
    assert hashlib.sha256((P/'ablation.json').read_bytes()).hexdigest()==json.loads((P/'ablation_integrity.json').read_text())['sha256'], 'ablation changed'
    assert len(ablation['rows'])==18
    for r in ablation['rows']:
        assert r['verification']['status']=='PASS' and r['const_uses']==0
        assert sum(r['metrics'][k] for k in ('AND','XOR','XNOR','NOT'))==r['metrics']['Gates']
        for k in ('AND','XOR','XNOR','NOT','Gates'):
            assert sum(c.get(k,0) for c in r['components'].values())==r['metrics'][k]
    e=json.loads((P/'evidence.json').read_text())
    master=json.loads((P.parent/'reports/master_verification.json').read_text())
    assert master['status']=='PASS' and not master['failures']
    for r in e['supporting']:
        assert r['proof']['universal'] and r['nondominated']
        match=next(x for x in master['records'] if x['sha256']==r['sha256'])
        assert match['metrics']==r['metrics'] and match['const_uses']==0
    assert len(e['proofs'])==12 and any(r['metrics']['AND']==22530 and r['lemmas']==17856 for r in e['proofs'])
    for p in e['proofs']:
        raw=gzip.decompress((P.parent/'reports/formal-equiv'/(p['sha256']+'.json.gz')).read_bytes())
        d=json.loads(raw)
        assert hashlib.sha256(raw).hexdigest()==p['certificate_sha256']
        assert d['sha256']==p['sha256'] and d['status']==p['status'] and d['lemmas']==p['lemmas']
        match=next(r for r in master['records'] if r['sha256']==p['sha256'])
        assert match['metrics']==p['metrics'] and match['status']=='PASS'
        artifact=P.parent/p['artifact']
        assert hashlib.sha256(gzip.decompress(artifact.read_bytes())).hexdigest()==p['sha256']
        if p['key']=='fixedGate':
            assert p['status']=='INCOMPLETE' and 'y133' in p['error']
            continue
        assert p['status']=='UNIVERSALLY_EQUIVALENT'
        assert all(b['status']=='UNSAT' and b['exit_code']==20 for b in d['batches'])
        assert sum(len(b['obligations']) for b in d['batches'])==p['lemmas']
        if p['input_bits']==512: assert d['rejected_cut_pairs']==[]
    assert {n['kind'] for n in e['negative_controls']}=={'sha256','sha256_deep_bdd','ascon','keccak'}
    for n in e['negative_controls']:
        raw=(P.parent/n['artifact']).read_bytes()
        if n['artifact'].endswith('.gz'): raw=gzip.decompress(raw)
        assert hashlib.sha256(raw).hexdigest()==n['sha256']
        d=json.loads(raw)
        assert d['full_circuit_counterexample_verified'] and n['full_circuit_counterexample_verified']
        assert d['status']==n['status']
        if n['kind']=='sha256_deep_bdd':
            assert d['status']=='DETECTED_BDD_MISMATCH' and d['gate']=='t57328' and d['source_line']==57336
            assert all(d.get(k) for k in ('primary_input_bits','reference_output_bits','mutated_output_bits','circuit_sha256','checker_sha256'))
        else: assert d['status']=='SAT' and d['exit_code']==10
    checker=hashlib.sha256((P.parent/'src/formal_equiv_cec.py').read_bytes()).hexdigest()
    provenance=json.loads((P.parent/'reports/proof_provenance.json').read_text())
    assert provenance['packaged_checker_sha256']==checker, 'stale reports/proof_provenance.json: packaged checker changed; refresh provenance after proof work finishes'
    assert provenance['hybrid_sat_run_checker_sha256']=='8b6ee698795e34b11c386cf5b684da41e20e4b38cb639a2158be07a0ee6e8d8e'
    refs=provenance['v72_evidence']
    expected_refs={
        'deep_sat_control':'reports/formal-equiv/negative-controls/sha256_deep_sat.json',
        'sat_cells_drat_replay':'reports/formal-equiv/negative-controls/sat_cells_drat_replay.json',
        'converged_cpp_certificate':'reports/independent-cpp-bdd/cpp_bdd_v4_var_converged.json'}
    assert set(refs)==set(expected_refs)
    bound={}
    for key,path in expected_refs.items():
        assert refs[key]['artifact']==path
        raw=(P.parent/path).read_bytes()
        assert hashlib.sha256(raw).hexdigest()==refs[key]['sha256']
        bound[key]=json.loads(raw)
    replay=bound['sat_cells_drat_replay']
    assert replay['checker_sha256']==checker and replay['status']=='VERIFIED'
    assert replay['verified_proof_count']==len(replay['proofs'])==9
    assert {r['proof'] for r in replay['proofs']}=={p.name for p in (P.parent/'reports/sat-cells').glob('*.drat')}
    for r in replay['proofs']:
        assert r['cnf']==str(Path(r['proof']).with_suffix('.cnf'))
        for field,hash_key in (('cnf','cnf_sha256'),('proof','drat_sha256')):
            assert hashlib.sha256((P.parent/'reports/sat-cells'/r[field]).read_bytes()).hexdigest()==r[hash_key]
    cpp=bound['converged_cpp_certificate']
    benchmark=json.loads((P.parent/'reports/mockturtle_xag_resub_benchmark.json').read_text())[-1]
    assert benchmark['cpp_certificate']==refs['converged_cpp_certificate']
    assert cpp['file']==benchmark['packaged_export'] and cpp['gates']==benchmark['exported']['total_gates']
    assert cpp['status']=='UNIVERSALLY_EQUIVALENT' and cpp['obligations_verified']==19104
    assert cpp['cut_rejections']==0 and cpp['seconds']>0 and cpp['self_test_passed']
    assert cpp['n_inputs']==768 and cpp['n_outputs']==cpp['outputs_verified']==256
    exports = json.loads((P.parent/'reports/mockturtle_xag_resub_benchmark.json').read_text())
    for row, width in zip(exports[1::2], (512, 768)):
        ref = row['cpp_certificate']
        raw = (P.parent/ref['artifact']).read_bytes()
        assert hashlib.sha256(raw).hexdigest() == ref['sha256']
        cert = json.loads(raw)
        assert cert['file'] == row['packaged_export']
        assert cert['input_slp_sha256'] == row['export_slp_sha256']
        assert cert['verifier_cpp_sha256'] == hashlib.sha256((P.parent/'src/independent_bdd_verifier.cpp').read_bytes()).hexdigest()
        assert cert['status'] == 'UNIVERSALLY_EQUIVALENT' and cert['self_test_passed']
        assert cert['n_inputs'] == width and cert['gates'] == row['exported']['total_gates']
        assert cert['n_outputs'] == cert['outputs_verified'] == 256
        assert cert['cut_rejections'] >= 0 and cert['obligations_verified'] >= 256
        if width == 512:
            assert cert['via_file'] == row['input_slp']
            assert cert['via_input_slp_sha256'] == row['input_slp_sha256']
            assert cert['via_outputs_verified'] == cert['bridge_outputs_verified'] == 256
            assert cert['bridge_method'] == 'Exact affine normalization with ROBDD-proved substitutions'
            assert cert['bridge_obligations_verified'] == 2682
            assert cert['obligations_verified'] == cert['via_obligations_verified'] + cert['bridge_obligations_verified']
            assert cert['via_obligations_verified'] == 18783 and cert['via_cut_rejections'] == 0
        else:
            assert cert['obligations_verified'] == 19104 and cert['cut_rejections'] == 0
    tests = json.loads((P.parent/'reports/independent-cpp-bdd/r3_self_tests.json').read_text())
    assert tests['status'] == 'PASS'
    assert tests['verifier_cpp_sha256'] == hashlib.sha256((P.parent/tests['verifier_cpp']).read_bytes()).hexdigest()
    negative = tests['export_negative_control']
    assert negative['exit_code'] == 1 and negative['status'] == 'ERROR'
    raw = gzip.decompress((P.parent/negative['input']).read_bytes())
    original = b'XNOR y256 t111015 t105209'
    assert raw.count(original) == 1
    mutated = raw.replace(original, b'XOR y256 t111015 t105209')
    assert hashlib.sha256(mutated).hexdigest() == negative['mutant_slp_sha256']
    assert hashlib.sha256((P.parent/'src/formal_equiv_cec_v5.py').read_bytes()).hexdigest()==provenance['v5_checker_sha256']
    self_test=provenance['python_self_test']
    assert self_test['checker_sha256']==checker and self_test['exit_code']==0
    assert hashlib.sha256((P.parent/self_test['artifact']).read_bytes()).hexdigest()==self_test['sha256']
    certified=[p for p in e['proofs'] if p['status']=='UNIVERSALLY_EQUIVALENT']
    assert e['v7_release']==release
    assert len(certified)==len(provenance['archived_certificates'])==11
    for p in certified:
        archived=next(r for r in provenance['archived_certificates'] if r['key']==p['key'])
        assert all(p[k]==v for k,v in archived.items() if k!='scope')
        d=json.loads(gzip.decompress((P.parent/p['certificate']).read_bytes()))
        assert 'independent_replay' not in d and 'independent_replay' not in p
        assert p['checker_sha256']==d['checker_sha256']
        for field in ('drat_trim_sha256','python_version','drat_checked'):
            assert p[field]==d[field] and p[field]
        assert len(d['batches'])==p['drat_verified_batches']
        assert all(b['drat_checked'] and b['cnf_audit'] for b in d['batches'])
        assert not d['rejected_cut_pairs']
    for key in ('v4_ablation','column_cell_lower_bounds'):
        ref=e[key]
        assert hashlib.sha256((P.parent/ref['artifact']).read_bytes()).hexdigest()==ref['sha256'], f"stale paper/evidence.json: {key}"
    for name in ('sha256_v4.py','sha256_verify.py','check_column_cells.py','check_exact_column_cells.py'):
        ast.parse((P.parent/'src'/name).read_text(),filename=name)
    xag=e['mockturtle_xag_benchmark']
    raw=(P.parent/xag['artifact']).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==xag['sha256']
    assert json.loads(raw)==xag['results']
    assert len(xag['results'])==4 and all(r['sim64_equiv'] is True for r in xag['results'])
    resub=e['mockturtle_xag_resub_benchmark']
    raw=(P.parent/resub['artifact']).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==resub['sha256'] and json.loads(raw)==resub['results']
    assert len(resub['results'])==4 and all(r['sim4096_equiv'] is True and r['sim_vectors']==4096 and r['rounds_to_convergence']==2 for r in resub['results'])
    abc=e['abc_benchmark']
    assert hashlib.sha256((P.parent/abc['artifact']).read_bytes()).hexdigest()==abc['sha256']
    pdf=P/'main.pdf';log=P/'main.log'
    build={'pdf_exists':pdf.exists(),'pdflatex_bibtex_tested':False,'engine':'Tectonic (XeTeX and BibTeX)'}
    if log.exists():
        t=log.read_text();assert not re.search(r'undefined|Overfull|Underfull|^!|(?:Package|LaTeX).*Warning:',t,re.I|re.M),'TeX log contains unresolved errors or overflow'
        build['log_errors_or_undefined_references']=0
        build['log_warnings']=0
    report=dict(status='PASS',citations=len(cites),undefined_citations=0,unmatched_braces=0,
        private_paths_or_ips=0,metric_macros_used=len(uses),ablation_rows=18,supporting_proofs=len(e['supporting']),
        source_sha256={k:hashlib.sha256(v.encode()).hexdigest() for k,v in files.items()},build=build)
    (P/'validation.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))
if __name__=='__main__':main()
