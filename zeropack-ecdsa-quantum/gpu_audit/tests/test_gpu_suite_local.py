"""Offline integration tests. All checks remain active under python -BO."""
import ast
import hashlib
import json
import math
from pathlib import Path
import random
import shutil
import struct
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
import numpy as np
import run_gpu_panel as panel


def op(kind, **kwargs):
    values = dict(kind=kind,pad=0,c2=panel.NONE,c1=panel.NONE,t=panel.NONE,
                  bit=panel.NONE,cond=panel.NONE,reg=panel.NONE)
    values.update(kwargs)
    return tuple(values[name] for name in panel.DTYPE.names)


def scalar_reference(ops, q, b, message):
    """Independent one-shot interpreter; never calls the bit-sliced core."""
    count = sum(int(o['kind']) in (11,12) for o in ops)
    coins = struct.unpack('<'+'Q'*count,hashlib.shake_256(message).digest(count*8))
    qo, bo, phase, tof = np.zeros_like(q),np.zeros_like(b),0,0
    for lane in range(64):
        qs, bs = [int(v) >> lane & 1 for v in q[:,0]], [int(v) >> lane & 1 for v in b[:,0]]
        stack, base, ph, ri = [],1,0,0
        for record in ops:
            k,c2,c1,t,bit,cond = [int(record[x]) for x in ('kind','c2','c1','t','bit','cond')]
            enabled = base and (cond==panel.NONE or bs[cond])
            if k in (13,14):
                tof += int(enabled)
            if k in (11,12):
                coin = coins[ri] >> lane & 1
                ri += 1
                if enabled:
                    ph ^= qs[t] & coin
                    qs[t] = 0
                    if k==12:
                        bs[bit]=coin
            elif k==15:
                stack.append(base); base=base and bs[cond]
            elif k==16:
                base=stack.pop()
            elif enabled:
                if k==0: ph ^= 1
                elif k==3: bs[bit] ^= 1
                elif k==4: bs[bit] = 0
                elif k==5: bs[bit] = 1
                elif k==6: qs[t] ^= 1
                elif k==7: ph ^= qs[t]
                elif k==8: qs[t] ^= qs[c1]
                elif k==9: ph ^= qs[t] & qs[c1]
                elif k==10: qs[t],qs[c1]=qs[c1],qs[t]
                elif k==13: qs[t] ^= qs[c1] & qs[c2]
                elif k==14: ph ^= qs[t] & qs[c1] & qs[c2]
        phase |= ph << lane
        for j,v in enumerate(qs): qo[j,0] |= np.uint64(v << lane)
        for j,v in enumerate(bs): bo[j,0] |= np.uint64(v << lane)
    return qo,bo,phase,tof


class SweepTests(unittest.TestCase):
    def test_ordered_workers(self):
        for shots, workers in [(5, 2), (2, 3)]:
            self.assertEqual(panel.points(19, shots, b'replay', workers), panel.points(19, shots, b'replay'))

    def test_archived_schedule(self):
        from unittest.mock import Mock, patch
        sizes = []
        def measure(core, stream, *, seed, shots, **kwargs):
            sizes.append((seed, shots))
            return dict.fromkeys(panel.FIELDS, 0) | {'shots': shots}
        with tempfile.TemporaryDirectory() as directory:
            streams = {name: Mock(sha256=name, nq=1, nb=1) for name in panel.NAMES}
            with patch.object(panel, 'cross_check', return_value={}), patch.object(panel, 'evaluate_panel', measure), patch('builtins.print'):
                result = panel.run_sweep(None, streams, directory, Path(directory)/'results.json', False,
                                         10_000_000, 90, batch_shots=262144, workers=8)
        expected = list(enumerate([262144] * 38 + [38528], 1))
        self.assertEqual(sizes, expected * len(streams))
        for row in result['streams'].values():
            self.assertEqual((row['batches'], row['next_seed']), (39, 40))
            self.assertNotIn('budgeted_target_shots', row)


class CoreTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp=tempfile.TemporaryDirectory()
        cls.directory=Path(cls.tmp.name)
        cls.library=panel.compile_core(cls.directory/'core.so')
        cls.core=panel.Core(cls.library)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_dual_target_executable(self):
        exe=panel.compile_core(self.directory/'eval',executable=True)
        result=subprocess.run([str(exe)],capture_output=True,text=True,check=True)
        self.assertEqual(json.loads(result.stdout),{'core_self_test':'PASS'})

    def test_shake_exact_stream_and_offsets(self):
        for message in (b'',b'abc',panel.DOMAIN+bytes(8),bytes(range(256))):
            actual=np.zeros(79,dtype=np.uint64)
            self.core.lib.qecc_shake(message,len(message),actual.ctypes.data,len(actual))
            self.assertEqual(actual.tobytes(),hashlib.shake_256(message).digest(actual.nbytes))
        states=self.core.rng(3,b'offset',skip=16,gap=32)
        q,b=np.zeros((1,3),dtype=np.uint64),np.zeros((1,3),dtype=np.uint64)
        stream=np.array([op(12,t=0,bit=0)],dtype=panel.DTYPE)
        _,bits,_,_=self.core.evaluate([stream],q,b,states)
        raw=hashlib.shake_256(b'offset').digest(88)
        self.assertEqual(list(map(int,bits[0])),[int.from_bytes(raw[16+32*j:24+32*j],'little') for j in range(3)])

    def test_exact_gate_phase_semantics_against_scalar(self):
        rng=random.Random(51)
        records=[op(1,reg=0),op(2,t=0,reg=0),op(17)]
        for _ in range(18):
            for k in range(18):
                if k in (1,2,15,16,17):
                    continue
                a,b,t=rng.sample(range(6),3)
                records.append(op(k,c2=b if k in (13,14) else panel.NONE,
                                  c1=a if k in (8,9,10,13,14) else panel.NONE,
                                  t=t if 6<=k<=14 else panel.NONE,
                                  bit=rng.randrange(4) if k in (3,4,5,12) else panel.NONE,
                                  cond=rng.choice([panel.NONE,0,1,2,3])))
            records += [op(15,cond=0),op(15,cond=1),op(13,c1=0,c2=1,t=2),
                        op(11,t=2),op(12,t=3,bit=2),op(16),op(6,t=4),op(16)]
        stream=np.array(records,dtype=panel.DTYPE)
        q=np.array([[rng.getrandbits(64)] for _ in range(6)],dtype=np.uint64)
        b=np.array([[rng.getrandbits(64)] for _ in range(4)],dtype=np.uint64)
        expected=scalar_reference(stream,q,b,b'gate-test')
        actual=self.core.evaluate((stream[i:i+7] for i in range(0,len(stream),7)),q.copy(),b.copy(),self.core.rng(1,b'gate-test'))
        np.testing.assert_array_equal(actual[0],expected[0])
        np.testing.assert_array_equal(actual[1],expected[1])
        self.assertEqual(int(actual[2][0]),expected[2])
        self.assertEqual(int(actual[3][0]),expected[3])

    def test_hmr_correction_and_omitted_cz(self):
        q=np.array([[0xaaaaaaaaaaaaaaaa],[0xcccccccccccccccc],[0]],dtype=np.uint64)
        b=np.zeros((1,1),dtype=np.uint64)
        records=[op(13,c1=0,c2=1,t=2),op(12,t=2,bit=0),op(15,cond=0),op(9,c1=0,t=1),op(16)]
        for omit in (False,True):
            stream=np.array(records[:3]+records[4:] if omit else records,dtype=panel.DTYPE)
            qo,bo,phase,tof=self.core.evaluate([stream],q.copy(),b.copy(),self.core.rng(1,b'cleanup'))
            self.assertEqual(int(qo[2,0]),0)
            self.assertEqual(int(tof[0]),64)
            self.assertEqual(int(phase[0]),int(q[0,0]&q[1,0]&bo[0,0]) if omit else 0)
            if omit: self.assertNotEqual(int(phase[0]),0)

    def test_checkpoint_restores_mid_condition(self):
        q,b=np.zeros((3,1),dtype=np.uint64),np.zeros((1,1),dtype=np.uint64)
        chunks=[np.array([op(5,bit=0),op(15,cond=0),op(6,t=0)],dtype=panel.DTYPE),
                np.array([op(12,t=0,bit=0),op(13,c1=0,c2=1,t=2),op(16)],dtype=panel.DTYPE)]
        checkpoint=self.directory/'active.npz'
        def interrupted():
            yield chunks[0]
            raise RuntimeError('simulated disconnect')
        with self.assertRaises(RuntimeError):
            self.core.evaluate(interrupted(),q.copy(),b.copy(),self.core.rng(1,b'cp'),checkpoint=checkpoint,identity='unit',checkpoint_seconds=0)
        self.assertTrue(checkpoint.exists())
        resumed=self.core.evaluate(chunks,q.copy(),b.copy(),self.core.rng(1,b'cp'),checkpoint=checkpoint,identity='unit')
        fresh=self.core.evaluate(chunks,q.copy(),b.copy(),self.core.rng(1,b'cp'))
        for a,b in zip(resumed,fresh): np.testing.assert_array_equal(a,b)
        with self.assertRaisesRegex(ValueError,'identity'):
            self.core.evaluate(chunks,q.copy(),np.zeros((1,1),dtype=np.uint64),self.core.rng(1,b'cp'),checkpoint=checkpoint,identity='wrong')

    def test_malformed_records_fail_closed(self):
        for record in (op(19),op(16),op(6,t=100),op(13,t=0),op(6,t=0,pad=1),op(15,cond=0)):
            with self.assertRaises(ValueError):
                self.core.evaluate([np.array([record],dtype=panel.DTYPE)],np.zeros((3,1),dtype=np.uint64),
                                   np.zeros((1,1),dtype=np.uint64),self.core.rng(1,b'bad'))

    def test_qeccopsz_stream_decode_and_registers(self):
        records=[op(1,reg=i) for i in range(4)]
        for r in range(4):
            records.extend(op(2,reg=r,**({'t':r*256+j} if r<2 else {'bit':(r-2)*256+j})) for j in range(256))
        records += [op(12,t=512,bit=512)]
        encoded=np.array(records,dtype=panel.DTYPE).tobytes()
        compressed=subprocess.run(['zstd','-q','-c'],input=encoded,capture_output=True,check=True).stdout if shutil.which('zstd') else None
        if compressed is None:
            import zstandard
            compressed=zstandard.ZstdCompressor().compress(encoded)
        source=self.directory/'fixture.bin'
        source.write_bytes(b'QECCOPSZ'+struct.pack('<Q',len(records))+compressed)
        stream=panel.Stream(source,self.directory/'fixture.raw')
        self.assertEqual((stream.nq,stream.nb,stream.rng_ops),(513,513,1))
        rows=[(*panel.G,*panel.G,*panel.add(panel.G,panel.G))]*65
        q,b,expected=panel.pack_inputs(stream,rows)
        for r in range(2):
            for j,(_,wire) in enumerate(stream.regs[r]): q[wire]=expected[r*256+j]
        q[512,0]=np.uint64(3)
        result=panel.summarize(stream,q,b,np.array([4,2],dtype=np.uint64),np.array([64,64],dtype=np.uint64),expected,65)
        self.assertEqual(result['failure_masks'],[[0,4,3],[0,0,0]])
        self.assertEqual(result['union_fails'],3)
        self.assertEqual(result['tot_tof'],128)  # Rust counts disabled trailing lanes too.


class DriverTests(unittest.TestCase):
    def test_secp_affine_reference(self):
        self.assertEqual(panel.add(panel.G,None),panel.G)
        self.assertIsNone(panel.add(panel.G,(panel.G[0],-panel.G[1] % panel.P)))
        for k in (1,2,17,256): self.assertEqual(panel.public(k),panel.mul(k))
        self.assertEqual(len(panel.points(0,4)),4)

    def test_pinned_crosscheck_cannot_be_bypassed_by_counts(self):
        pin=panel.pins()
        self.assertEqual(pin['baseline']['seed0']['classical_fails'],16)
        self.assertEqual(pin['q1342w260']['seed0']['tot_tof'],7445774225)
        self.assertEqual(pin['omitted_cz']['seed0']['phase_fails'],1122)
        ref=pin['baseline']['seed0']
        panel.check_match(ref,ref)
        mutant=json.loads(json.dumps(ref));mutant['failure_masks'][0][0]=1
        with self.assertRaisesRegex(ValueError,'shot masks'): panel.check_match(mutant,ref)
        for key in panel.FIELDS:
            mutant=dict(ref);mutant[key]+=1
            with self.assertRaises(ValueError): panel.check_match(mutant,ref)
        with self.assertRaises(ValueError): panel.check_match(pin['q1342w260']['seed0'],pin['q1342w260']['seed0'])

    def test_budget_bounds_and_cp_endpoints(self):
        self.assertEqual(panel.budget_shots(1000,60,100_000_000),59968)
        self.assertEqual(panel.budget_shots(1e8,100,100_000_000),100_000_000)
        self.assertEqual(panel.budget_shots(1,0,64),0)
        self.assertEqual(panel.cp_upper(10,10),'1.0')
        self.assertAlmostEqual(float(panel.cp_upper(0,100_000_000)), -math.expm1(math.log(.01)/100_000_000),places=20)
        # k=1,n=2: beta(2,1) CDF = x^2.
        self.assertAlmostEqual(float(panel.cp_upper(1,2)),math.sqrt(.99),places=14)
        with self.assertRaises(ValueError): panel.cp_upper(0,0)

    def test_serialization_hygiene(self):
        with tempfile.TemporaryDirectory() as directory:
            dest=Path(directory)/'result.json'
            sha=panel.atomic_json(dest,{'status':'PASS','shots':9024})
            self.assertEqual(sha,hashlib.sha256(dest.read_bytes()).hexdigest())
            with self.assertRaises(ValueError): panel.atomic_json(dest,{'path':'/'+ 'Users'+'/example/file'})
            with self.assertRaises(ValueError): panel.atomic_json(dest,{'oversize':'x'*250000})
            with self.assertRaises(ValueError): panel.atomic_json(dest,{'invalid':float('nan')})


class StatevectorTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        global torch, shor
        import torch
        import gpu_shor_statevector as shor
        torch.set_num_threads(1)

    def test_qft_against_dense_fourier_definition(self):
        for n in (2,3,4):
            sim=shor.Simulator(n,precision='complex128')
            rng=torch.Generator().manual_seed(2)
            vector=torch.randn(1 << n,dtype=torch.complex128,generator=rng)
            vector/=torch.linalg.vector_norm(vector)
            sim.state.copy_(vector)
            sim.qft(list(range(n)))
            expected=torch.fft.ifft(vector,norm='ortho')
            torch.testing.assert_close(sim.state,expected,rtol=1e-12,atol=1e-12)
            sim.qft(list(range(n)),inverse=True)
            torch.testing.assert_close(sim.state,vector,rtol=1e-12,atol=1e-12)

    def test_projective_born_measurement_and_cleanup(self):
        branches=[]
        for seed in range(80):
            sim=shor.Simulator(3,precision='complex128',seed=seed)
            sim.h(0);sim.h(1)
            before=sim.state.clone()
            branches.append(sim.mx_cleanup(0,1,2))
            self.assertLess(shor.distance(before,sim.state),1e-7)
            self.assertEqual(float(sim.view({2:1}).abs().square().sum()),0)
        self.assertGreater(sum(branches),20)
        self.assertLess(sum(branches),60)
        sim=shor.Simulator(1)
        self.assertEqual(sim.measure(0),0)
        sim.x(0)
        self.assertEqual(sim.measure(0,reset=True),1)
        self.assertAlmostEqual(float(sim.state[0].abs()),1)

    def test_elementary_permutation(self):
        perm=[1,2,3,4,5,0,6,7]
        for value in range(8):
            sim=shor.Simulator(5,precision='complex128')
            sim.state.zero_();sim.state[(value << 1)|1]=1
            sim.permutation(perm,[1,2,3],0,[4])
            self.assertEqual(int(sim.state.abs().argmax()),(perm[value] << 1)|1)

    def test_12_16_qubit_recovery_fields_keys_cofactor_and_msb(self):
        for m,field,cofactor in ((3,5,1),(3,7,1),(4,13,1),(3,None,8)):
            for key in (1,2,3):
                for dropped in (0,1,2):
                    with self.subTest(m=m,field=field,cofactor=cofactor,key=key,dropped=dropped):
                        row=shor.pipeline(m,key,dropped,field=field,cofactor=cofactor)
                        self.assertTrue(row['recovery_verified'])
                        self.assertEqual(row['recovered_key'],key)
                        self.assertEqual(row['qubits'],4*m)
                        self.assertLess(row['clean_ancilla_mass'],1e-6)
                        self.assertGreater(row['gate_counts']['CCX'],0)

    def test_complete_local_suite_and_compact_export(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            result=shor.run_suite(root/'shor.json',device='cpu',limit=16,minutes=1)
            self.assertEqual(result['status'],'complete')
            self.assertEqual(result['max_completed_qubits'],16)
            self.assertEqual(len(result['shor_faults']),15)
            self.assertTrue(all(r['recovery_verified'] for r in result['recovery']))
            self.assertTrue(all('trace_distance_before_measurement' in r for r in result['shor_faults']))
            row=dict(shots=64,classical_fails=0,phase_fails=0,ancilla_fails=0,union_fails=0)
            panel.atomic_json(root/'panel.json',dict(status='local_test_fixture',streams={'fixture':row}))
            final=panel.finalize(root/'panel.json',root/'shor.json',root/'colab_gpu_results.json')
            self.assertLess((root/'colab_gpu_results.json').stat().st_size,250000)
            self.assertEqual((root/'colab_gpu_results.sha256').read_text().strip(),panel.digest(root/'colab_gpu_results.json'))
            self.assertIn('cp99_upper',final['panel']['streams']['fixture'])

    def test_theorem_constants_and_repeated_involution(self):
        rows=shor.coherent_curves()
        for eps in (1e-4,1e-3,.01):
            perm=next(r for r in rows if r['epsilon']==eps and r['kind']=='permutation' and r['calls']==1)
            leak=next(r for r in rows if r['epsilon']==eps and r['kind']=='leakage' and r['calls']==1)
            self.assertAlmostEqual(perm['trace_distance'],2*math.sqrt(eps*(1-eps)),places=11)
            self.assertAlmostEqual(leak['trace_distance'],math.sqrt(2*eps-eps*eps),places=11)
            self.assertGreater(perm['trace_distance'],leak['trace_distance'])
        for row in rows:
            self.assertLessEqual(row['trace_distance'],row['hybrid_upper_bound']+1e-7)
            if row['kind']=='permutation' and row['calls']%2==0:
                self.assertLess(row['trace_distance'],1e-7)
        ideal=shor.pipeline(seed=41)
        fault=shor.pipeline(seed=41,fault='phase',calls=28,angle=.1)
        self.assertNotAlmostEqual(ideal['ridge_probability'],fault['ridge_probability'],places=3)


class PackageTests(unittest.TestCase):
    def test_notebook_six_cells_schema_and_syntax(self):
        nb=json.loads((ROOT/'ZeroPack_GPU_Suite.ipynb').read_text())
        self.assertEqual(nb['nbformat'],4)
        self.assertEqual(len(nb['cells']),6)
        self.assertEqual(sum(c['cell_type']=='code' for c in nb['cells']),5)
        for cell in nb['cells']:
            source=''.join(cell['source'])
            self.assertIsInstance(cell['metadata'],dict)
            if cell['cell_type']=='code':
                self.assertEqual(cell['outputs'],[])
                self.assertIsNone(cell['execution_count'])
                ast.parse(source)

    def test_no_bare_asserts_or_local_paths_in_artifacts(self):
        paths=list(ROOT.glob('*.py'))+list((ROOT/'tests').glob('*.py'))
        for path in paths:
            self.assertFalse(any(isinstance(n,ast.Assert) for n in ast.walk(ast.parse(path.read_text()))),path.name)
        for path in [ROOT/'ZeroPack_GPU_Suite.ipynb',ROOT/'assets/pins.json']:
            content=path.read_text()
            for segment in ('Users','home','tmp','private','var','content'):
                self.assertNotIn('/'+segment+'/',content)
        for name,sha in panel.pins()['patch_sha256'].items():
            self.assertEqual(panel.digest(ROOT/'assets'/name),sha)


if __name__=='__main__':
    unittest.main()
