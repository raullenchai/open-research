#!/usr/bin/env python3
"""Reproducible QECCOPSZ panel: fail-closed Rust/CPU/CUDA equivalence gate.

Only sanitized, compact metrics enter output JSON. Large streams and logs stay
in the workspace. No aggregate comparison is called shot-for-shot equivalence.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import ctypes as ct
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import struct
import subprocess
import sys
import tarfile
import time
import numpy as np

HERE = Path(__file__).resolve().parent
NONE = (1 << 64) - 1
# Fixed SHAKE domain bytes preserve the archived sample sequence.
DOMAIN = bytes.fromhex('53432d30312f7061697265642d70616e656c2f76312f')
NAMES = ('baseline', 'q1342w260', 'omitted_cz')
FIELDS = ('shots', 'Q', 'classical_fails', 'phase_fails', 'ancilla_fails', 'union_fails', 'tot_tof')
DTYPE = np.dtype([('kind', '<u4'), ('pad', '<u4')] + [(x, '<u8') for x in ('c2', 'c1', 't', 'bit', 'cond', 'reg')])
P = 2**256 - 2**32 - 977
ORDER = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
G = (0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798,
     0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def atomic_json(path, value):
    data = json.dumps(value, sort_keys=True, separators=(',', ':'), allow_nan=False).encode()
    require(len(data) < 250_000, 'Result exceeds 250 KB')
    for prefix in ('Users', 'home', 'tmp', 'content', 'private', 'var'):
        require(('/' + prefix + '/').encode() not in data, 'Local path in serialized output')
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + '.tmp')
    with temporary.open('wb') as f:
        f.write(data)
        f.flush()
        os.fsync(f.fileno())
    temporary.replace(path)
    return hashlib.sha256(data).hexdigest()


def add(a, b):
    """Exact secp256k1 affine reference; None denotes infinity."""
    if a is None:
        return b
    if b is None:
        return a
    x, y = a
    u, v = b
    if x == u and (y + v) % P == 0:
        return None
    slope = ((3*x*x) * pow(2*y, -1, P) if a == b else (v-y)*pow(u-x, -1, P)) % P
    w = (slope*slope-x-u) % P
    return w, (slope*(x-w)-y) % P


def mul(k, point=G):
    result = None
    while k:
        if k & 1:
            result = add(result, point)
        point = add(point, point)
        k >>= 1
    return result


def public(k):
    k %= ORDER
    if not k:
        return None
    try:
        from coincurve import PublicKey
        raw = PublicKey.from_valid_secret(k.to_bytes(32, 'big')).format(compressed=False)
        return int.from_bytes(raw[1:33], 'big'), int.from_bytes(raw[33:], 'big')
    except ImportError:
        return mul(k)


def points(seed, shots, domain=DOMAIN, workers=1):
    require(workers > 0 and shots >= 0, 'Invalid point generation size')
    raw = hashlib.shake_256(domain + struct.pack('<Q', seed)).digest(shots * 64)
    if workers == 1 or shots < 2:
        return point_slice(raw)
    count = min(workers, shots)
    slices = (raw[64 * (i * shots // count):64 * ((i + 1) * shots // count)] for i in range(count))
    with ProcessPoolExecutor(max_workers=count) as pool:
        return [row for chunk in pool.map(point_slice, slices) for row in chunk]


def point_slice(raw):
    require(len(raw) % 64 == 0, 'Incomplete point pair')
    rows = []
    for i in range(len(raw) // 64):
        a = public(int.from_bytes(raw[64*i:64*i+32], 'little'))
        b = public(int.from_bytes(raw[64*i+32:64*i+64], 'little'))
        if a is None or b is None or a[0] == b[0]:
            continue  # exactly Rust's filtering, without resampling
        rows.append((*a, *b, *add(a, b)))
    return rows


def compile_core(output, cuda=False, executable=False):
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    cmd = (['nvcc', '-O3', '-std=c++17', '-arch=native'] if cuda else
           [shutil.which('clang++') or 'c++', '-O3', '-std=c++17', '-x', 'c++'])
    if not executable:
        cmd += ['-shared', '-DQECC_LIBRARY'] + (['-Xcompiler', '-fPIC'] if cuda else ['-fPIC'])
    subprocess.run(cmd + [str(HERE/'cuda_qeccopsz_eval.cu'), '-o', str(output)], check=True)
    return output


class Core:
    def __init__(self, library):
        self.lib = ct.CDLL(str(Path(library).resolve()))
        ptr, size, u = ct.c_void_p, ct.c_size_t, ct.c_uint64
        signatures = {
            'qecc_create': ([size, size, size, ptr, ptr, ptr, ct.c_int], ptr),
            'qecc_chunk': ([ptr, ptr, size], ct.c_int),
            'qecc_finish': ([ptr, ptr, ptr, ptr, ptr], ct.c_int),
            'qecc_destroy': ([ptr], None),
            'qecc_rng': ([ptr, size, ptr, size, u, u, ct.c_int], ct.c_int),
            'qecc_shake': ([ptr, size, ptr, size], None),
            'qecc_cuda': ([], ct.c_int),
            'qecc_snapshot': ([ptr, ptr, ptr, ptr, ct.c_int], ct.c_int),
            'qecc_state_words': ([], size)}
        for name, (args, result) in signatures.items():
            f = getattr(self.lib, name)
            f.argtypes, f.restype = args, result

    def rng(self, batches, message, skip=0, gap=0, independent=False):
        out = np.zeros((batches, 26), dtype=np.uint64)
        require(self.lib.qecc_rng(out.ctypes.data, batches, message, len(message), skip, gap, independent) == 0, 'RNG initialization failed')
        return out

    def evaluate(self, chunks, q, b, rng, gpu=False, checkpoint=None, identity=None, checkpoint_seconds=300):
        q, b = np.ascontiguousarray(q), np.ascontiguousarray(b)
        batches = q.shape[1]
        handle = self.lib.qecc_create(q.shape[0], b.shape[0], batches, q.ctypes.data, b.ctypes.data, rng.ctypes.data, gpu)
        require(handle, 'Evaluator allocation failed or CUDA unavailable')
        try:
            completed = 0
            state = np.zeros((batches,self.lib.qecc_state_words()),dtype=np.uint64)
            if checkpoint is not None and Path(checkpoint).exists():
                with np.load(checkpoint,allow_pickle=False) as saved:
                    require(str(saved['identity']) == identity, 'Active checkpoint identity differs')
                    require(saved['q'].shape == q.shape and saved['b'].shape == b.shape and saved['state'].shape == state.shape,
                            'Active checkpoint dimensions differ')
                    q[:], b[:], state[:] = saved['q'], saved['b'], saved['state']
                    completed = int(saved['chunks'])
                require(self.lib.qecc_snapshot(handle,q.ctypes.data,b.ctypes.data,state.ctypes.data,1) == 0, 'Checkpoint restore failed')
            last_checkpoint = time.monotonic()
            for index, chunk in enumerate(chunks):
                if index < completed:
                    continue
                chunk = np.ascontiguousarray(chunk, dtype=DTYPE)
                require(self.lib.qecc_chunk(handle, chunk.ctypes.data, len(chunk)) == 0, 'Invalid stream or backend execution failed')
                if checkpoint is not None and time.monotonic()-last_checkpoint >= checkpoint_seconds:
                    require(self.lib.qecc_snapshot(handle,q.ctypes.data,b.ctypes.data,state.ctypes.data,0) == 0, 'Checkpoint snapshot failed')
                    temporary = Path(checkpoint).with_suffix('.tmp')
                    with temporary.open('wb') as f:
                        np.savez(f,q=q,b=b,state=state,chunks=index+1,identity=identity)
                        f.flush(); os.fsync(f.fileno())
                    temporary.replace(checkpoint)
                    last_checkpoint=time.monotonic()
                    print(json.dumps(dict(checkpoint='active_batch',chunks_completed=index+1)),flush=True)
            phase, tof = np.zeros(batches, dtype=np.uint64), np.zeros(batches, dtype=np.uint64)
            require(self.lib.qecc_finish(handle, q.ctypes.data, b.ctypes.data, phase.ctypes.data, tof.ctypes.data) == 0, 'Unclosed conditions or backend transfer failed')
            return q, b, phase, tof
        finally:
            self.lib.qecc_destroy(handle)


class Stream:
    """Bounded zstd decoder; decompressed records are disk-backed, not RAM copies."""
    def __init__(self, source, cache):
        source, cache = Path(source), Path(cache)
        self.sha256 = digest(source)
        with source.open('rb', buffering=0) as f:
            header = f.read(16)
            require(len(header) == 16 and header[:8] == b'QECCOPSZ', 'Bad QECCOPSZ header')
            count, = struct.unpack('<Q', header[8:])
            require(0 < count <= 4_000_000_000, 'Invalid operation count')
            cache.parent.mkdir(parents=True, exist_ok=True)
            tag = cache.with_suffix('.sha256')
            if not (cache.exists() and cache.stat().st_size == count*56 and tag.exists() and tag.read_text() == self.sha256):
                temp = cache.with_suffix('.tmp')
                try:
                    import zstandard as zstd
                except ImportError:
                    require(shutil.which('zstd'), 'Install zstandard or the zstd command')
                    with temp.open('wb') as out:
                        subprocess.run(['zstd', '-d', '-q', '-c'], stdin=f, stdout=out, check=True)
                    require(temp.stat().st_size == count*56, 'Decoded operation length mismatch')
                else:
                    with zstd.ZstdDecompressor(max_window_size=1 << 27).stream_reader(f) as reader, temp.open('wb') as out:
                        remaining = count*56
                        while remaining:
                            data = reader.read(min(remaining, 4 << 20))
                            require(data, 'Truncated zstd stream')
                            out.write(data)
                            remaining -= len(data)
                        require(not reader.read(1), 'Trailing operation bytes')
                temp.replace(cache)
                tag.write_text(self.sha256)
        self.ops = np.memmap(cache, dtype=DTYPE, mode='r', shape=(count,))
        self.regs = [[] for _ in range(4)]
        self.nq = self.nb = self.rng_ops = 0
        depth = 0
        for chunk in self.chunks():
            require(np.all(chunk['pad'] == 0) and np.all(chunk['kind'] <= 17), 'Invalid record encoding')
            for field in ('c2', 'c1', 't', 'bit', 'cond'):
                values = chunk[field][chunk[field] != NONE]
                if len(values):
                    if field in ('bit', 'cond'):
                        self.nb = max(self.nb, int(values.max())+1)
                    else:
                        self.nq = max(self.nq, int(values.max())+1)
            self.rng_ops += int(np.count_nonzero((chunk['kind'] == 11) | (chunk['kind'] == 12)))
            for op in chunk[np.isin(chunk['kind'], (2, 15, 16))]:
                k = int(op['kind'])
                if k == 15:
                    depth += 1
                    require(depth <= 64, 'Condition stack exceeds supported depth')
                elif k == 16:
                    depth -= 1
                    require(depth >= 0, 'Condition stack underflow')
                else:
                    r = int(op['reg'])
                    require(r < 4, 'Unexpected register')
                    is_bit = int(op['t']) == NONE
                    self.regs[r].append((is_bit, int(op['bit'] if is_bit else op['t'])))
        require(depth == 0, 'Unclosed conditions')
        require(all(len(r) == 256 for r in self.regs), 'Expected four 256-bit registers')
        require(all(bit == (i >= 2) for i, r in enumerate(self.regs) for bit, _ in r), 'Register types differ from Rust contract')
        require(self.nq < 100_000 and self.nb < 10_000_000, 'State size exceeds defensive cap')

    def chunks(self, size=65536):
        for start in range(0, len(self.ops), size):
            yield self.ops[start:start+size]


def pack_inputs(stream, rows):
    batches = (len(rows)+63)//64
    q = np.zeros((stream.nq, batches), dtype=np.uint64)
    b = np.zeros((stream.nb, batches), dtype=np.uint64)
    expected = np.zeros((512, batches), dtype=np.uint64)
    # Transpose byte-packed shot values using numpy rather than Python bit loops.
    padded = np.zeros((batches*64, 6, 32), dtype=np.uint8)
    for i, row in enumerate(rows):
        padded[i] = np.frombuffer(b''.join(v.to_bytes(32, 'little') for v in row), dtype=np.uint8).reshape(6, 32)
    bits = np.unpackbits(padded, axis=2, bitorder='little')
    for r in range(6):
        planes = np.packbits(bits[:, r, :].T.reshape(256, batches, 64), axis=2, bitorder='little').copy().view('<u8').reshape(256, batches)
        if r < 4:
            for j, (is_bit, wire) in enumerate(stream.regs[r]):
                (b if is_bit else q)[wire] = planes[j]
        else:
            expected[(r-4)*256:(r-3)*256] = planes
    return q, b, expected


def summarize(stream, q, b, phase, tof, expected, shots):
    classical = np.zeros(len(phase), dtype=np.uint64)
    for r in range(2):
        for j, (is_bit, wire) in enumerate(stream.regs[r]):
            classical |= (b if is_bit else q)[wire] ^ expected[r*256+j]
    for reg in stream.regs:
        for is_bit, wire in reg:
            if not is_bit:
                q[wire] = 0
    ancilla = np.bitwise_or.reduce(q, axis=0)
    masks = []
    for i, (c, p, a) in enumerate(zip(classical, phase, ancilla)):
        live = (1 << min(64, shots-64*i))-1
        masks.append([int(c)&live, int(p)&live, int(a)&live])
    counts = [sum(row[j].bit_count() for row in masks) for j in range(3)]
    return dict(shots=shots, Q=stream.nq, classical_fails=counts[0], phase_fails=counts[1],
                ancilla_fails=counts[2], union_fails=sum((c|p|a).bit_count() for c,p,a in masks),
                tot_tof=sum(map(int, tof)), failure_masks=masks)


def evaluate_panel(core, stream, seed=0, shots=9024, gpu=False, pinned=True, checkpoint=None, workers=1):
    domain = DOMAIN if pinned else bytes.fromhex('4f70656e514461792f4750552f696e707574732f76312f')
    rows = points(seed, shots, domain, workers)
    require(rows, 'No valid input pairs')
    q, b, expected = pack_inputs(stream, rows)
    message = domain + struct.pack('<Q', seed)
    rng = core.rng(q.shape[1], message, skip=shots*64, gap=stream.rng_ops*8) if pinned else core.rng(
        q.shape[1], bytes.fromhex('4f70656e514461792f4750552f6d6561737572656d656e74732f76312f')+struct.pack('<Q', seed), independent=True)
    q, b, phase, tof = core.evaluate(stream.chunks(), q, b, rng, gpu, checkpoint,
        identity=stream.sha256+":"+str(seed)+":"+str(shots)+":"+str(pinned))
    return summarize(stream, q, b, phase, tof, expected, len(rows))


def check_match(actual, expected, masks=True):
    for field in FIELDS:
        require(actual[field] == expected[field], 'Seed-0 mismatch: '+field)
    if masks:
        require('failure_masks' in expected and actual['failure_masks'] == expected['failure_masks'], 'Seed-0 shot masks differ')


def pins():
    return json.loads((HERE/'assets/pins.json').read_text())


def run_logged(command, cwd, log, env=None):
    with Path(log).open('wb') as f:
        result = subprocess.run(list(map(str, command)), cwd=cwd, stdout=f, stderr=subprocess.STDOUT, env=env)
    require(result.returncode == 0, 'Build/reference command failed; inspect workspace logs')


def prepare(upstream, work):
    """Fresh archives only: never patch or build in the user's upstream checkout."""
    upstream, work = Path(upstream).resolve(), Path(work).resolve()
    work.mkdir(parents=True, exist_ok=True)
    pin = pins()
    for name, sha in pin['patch_sha256'].items():
        require(digest(HERE/'assets'/name) == sha, 'Patch digest mismatch')
    for name in ('baseline', 'q1342w260'):
        target = work/name
        require(not target.exists(), 'Build directory already exists; use a fresh --work directory')
        target.mkdir()
        archive = work/'source.tar'
        with archive.open('wb') as f:
            subprocess.run(['git', '-C', str(upstream), 'archive', pin['upstream']], stdout=f, check=True)
        with tarfile.open(archive) as tf:
            tf.extractall(target, filter='data')
        archive.unlink()
        # An archive inside another checkout must not inherit that checkout's
        # git-apply prefix. This empty nested repository receives no commits.
        run_logged(['git', 'init', '--quiet'], target, target/'init.log')
        patches = ['01_evaluator.patch'] + (['q1342w260.patch', '02_omitted_cz.patch'] if name == 'q1342w260' else [])
        for patch in patches:
            run_logged(['git', 'apply', HERE/'assets'/patch], target, target/'patch.log')
        run_logged(['cargo', 'build', '--release', '--bin', 'build_circuit', '--bin', 'eval_circuit'] +
                   (['--bin', 'audit_omit_cz'] if name == 'q1342w260' else []), target, target/'cargo.log')
        run_logged([target/'target/release/build_circuit'], target, target/'build.log')
        require(digest(target/'ops.bin') == pin[name]['sha256'], 'Built stream differs from pinned digest')
    mutant = work/'omitted_cz'
    mutant.mkdir()
    candidate = work/'q1342w260'
    run_logged([candidate/'target/release/audit_omit_cz', candidate/'ops.bin', mutant/'ops.bin'], mutant, mutant/'build.log')
    require(digest(mutant/'ops.bin') == pin['omitted_cz']['sha256'], 'Mutant digest mismatch')
    for name in NAMES:
        target = work/name
        evaluator = work/('q1342w260' if name == 'omitted_cz' else name)/'target/release/eval_circuit'
        env = dict(os.environ, AUDIT_SEEDS='1', AUDIT_START='0')
        run_logged([evaluator, '--audit-panel'], target, target/'rust-seed0.log', env)
        reference = json.loads((target/'audit_panel.jsonl').read_text().splitlines()[0])
        check_match(reference, pin[name]['seed0'], masks=name == 'baseline')
        atomic_json(target/'reference.json', reference)
    print('Pinned streams built and independent Rust seed-0 masks verified.', flush=True)


def cross_check(core, streams, work, gpu, workers=1):
    pin, rows = pins(), {}
    for name in NAMES:
        require(streams[name].sha256 == pin[name]['sha256'], 'Stream digest does not match pinned evidence')
        ref = json.loads((Path(work)/name/'reference.json').read_text())
        check_match(ref, pin[name]['seed0'], masks=name == 'baseline')
        actual = evaluate_panel(core, streams[name], gpu=gpu, workers=workers)
        check_match(actual, pin[name]['seed0'], masks=name == 'baseline')
        check_match(actual, ref, masks=True)
        rows[name] = {k: actual[k] for k in FIELDS}
        rows[name]['mask_sha256'] = hashlib.sha256(json.dumps(actual['failure_masks']).encode()).hexdigest()
        print(name+': 9024 shot masks and all counters match Rust and pinned evidence', flush=True)
    return dict(status='PASS', backend='cuda' if gpu else 'cpu', seed=0, shots_per_stream=9024, streams=rows)


def budget_shots(rate, seconds, requested):
    require(rate > 0 and seconds >= 0 and requested > 0, 'Invalid budget')
    return min(requested, max(0, int(rate*seconds)//64*64))


def run_sweep(core, streams, work, output, gpu, requested, minutes, batch_shots=None, workers=1):
    require(batch_shots is None or batch_shots > 0, 'Batch size must be positive')
    require(workers > 0, 'Worker count must be positive')
    require(requested > 0 and minutes > 0, 'Shot target and budget must be positive')
    # Always rerun the gate with the actual backend. No skip/override flag exists.
    check = cross_check(core, streams, work, gpu, workers=workers)
    identity = {name: streams[name].sha256 for name in NAMES}
    result = dict(schema=1, cross_check=check, stream_sha256=identity, requested_shots_per_stream=requested,
                  sweep_rng='SHAKE256 domain-separated inputs and independent 64-lane measurement streams',
                  streams={}, status='running')
    if batch_shots is not None:
        result['fixed_batch_shots'] = batch_shots
    if Path(output).exists():
        old = json.loads(Path(output).read_text())
        require(old['stream_sha256'] == identity and old['requested_shots_per_stream'] == requested, 'Resume identity differs')
        require(old.get('cross_check') == check, 'Resume backend or cross-check differs')
        if old.get('status') == 'complete':
            return old
        require(old.get('fixed_batch_shots') == batch_shots, 'Resume batch schedule differs')
        result['streams'] = old['streams']
    start = time.monotonic()
    deadline = start+minutes*60
    for index, name in enumerate(NAMES):
        row = result['streams'].setdefault(name, dict(shots=0, classical_fails=0, phase_fails=0, ancilla_fails=0,
            union_fails=0, tot_tof=0, next_seed=1, batches=0, elapsed_seconds=0.0))
        stage_end = time.monotonic()+max(0, deadline-time.monotonic())/(len(NAMES)-index)
        wire_bytes = 8*(streams[name].nq+streams[name].nb+94)
        memory_batch_cap = max(64, min(262144, (512 << 20)//wire_bytes*64))
        size = batch_shots or min(512, memory_batch_cap)
        calibration = []
        while row['shots'] < requested and time.monotonic() < stage_end:
            remaining = stage_end-time.monotonic()
            if batch_shots is None and len(calibration) >= 2:
                rate = sum(n for n,t in calibration)/sum(t for n,t in calibration)
                # Completed batch checkpoints every <= 5m; aim for <= 120s per batch.
                if remaining < 1.25*min(t for n,t in calibration):
                    break
                size = min(memory_batch_cap, max(64, int(rate*min(120, remaining*.7))//64*64))
                row['budgeted_target_shots'] = row['shots']+budget_shots(rate, remaining*.9, requested-row['shots'])
            n = min(size, requested-row['shots'])
            active = Path(work)/name/'active.npz'
            # Persist the pending batch size/seed before running. Resume cannot
            # silently change the deterministic batch represented by a snapshot.
            if row.get('pending_shots'):
                n = row['pending_shots']
            if not row.get('pending_shots'):
                active.unlink(missing_ok=True)
            row['pending_shots'] = n
            atomic_json(output,result)
            tick = time.monotonic()
            measured = evaluate_panel(core, streams[name], seed=row['next_seed'], shots=n, gpu=gpu, pinned=False, checkpoint=active, workers=workers)
            elapsed = time.monotonic()-tick
            calibration.append((n, elapsed))
            calibration = calibration[-2:]  # first two and rolling measured throughput
            for field in ('shots', 'classical_fails', 'phase_fails', 'ancilla_fails', 'union_fails', 'tot_tof'):
                row[field] += measured[field]
            row.pop('pending_shots',None)
            row['next_seed'] += 1
            row['batches'] += 1
            row['elapsed_seconds'] += elapsed
            row['shots_per_second'] = sum(x for x,t in calibration)/sum(t for x,t in calibration)
            atomic_json(output, result)
            active.unlink(missing_ok=True)
            print(json.dumps(dict(stream=name, shots=row['shots'], requested=requested,
                                  batch_seconds=round(elapsed, 2), failures=row['union_fails'])), flush=True)
        row['status'] = 'target_reached' if row['shots'] >= requested else 'budget_limited'
        atomic_json(output, result)
    result['status'] = 'complete' if all(r['shots'] >= requested for r in result['streams'].values()) else 'budget_limited'
    if result['status'] == 'complete':
        result.pop('fixed_batch_shots', None)
    result['wall_seconds'] = time.monotonic()-start
    atomic_json(output, result)
    return result


def cp_upper(k, n):
    """Return the 80-significant-digit field used in the archived JSON schema."""
    if str(HERE.parent / 'src') not in sys.path:
        sys.path.insert(0, str(HERE.parent / 'src'))
    from coherent_error_and_hardware import cp99
    value = cp99(k, n)
    return '1.0' if value == 1 else format(value, '.80g')


def finalize(panel, shor, output):
    result = dict(schema=1, panel=json.loads(Path(panel).read_text()), shor=json.loads(Path(shor).read_text()))
    for row in result['panel']['streams'].values():
        if row['shots']:
            row['cp99_upper'] = {name: cp_upper(row[name], row['shots']) for name in
                ('classical_fails', 'phase_fails', 'ancilla_fails', 'union_fails')}
    # Design endpoint clearly separated from measured N if budgeting stopped early.
    result['design_zero_failure_cp99_at_100000000'] = cp_upper(0, 100_000_000)
    sha = atomic_json(output, result)
    Path(output).with_suffix('.sha256').write_text(sha+'\n')
    print(json.dumps(dict(bytes=Path(output).stat().st_size, sha256=sha)))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=['build', 'prepare', 'cross-check', 'sweep', 'finalize'])
    parser.add_argument('--work', type=Path, default=HERE/'work')
    parser.add_argument('--upstream', type=Path)
    parser.add_argument('--backend', choices=['cpu', 'cuda'], default='cuda')
    parser.add_argument('--batch-shots', type=int, help='Fixed sweep batch size, bypassing calibration')
    parser.add_argument('--workers', type=int, default=1, help='CPU processes generating sweep inputs')
    parser.add_argument('--target-shots', type=int)
    parser.add_argument('--max-minutes', type=float, default=90)
    parser.add_argument('--output', type=Path, default=None)
    parser.add_argument('--panel', type=Path, default=(Path(__file__).resolve().parents[1] / 'results/panel_results.json'))
    parser.add_argument('--shor', type=Path, default=(Path(__file__).resolve().parents[1] / 'results/shor_results.json'))
    args = parser.parse_args()
    if args.output is None:
        filename = {'cross-check': 'cross_check.json', 'finalize': 'reproduced_gpu_results.json'}.get(args.action, 'panel_results.json')
        args.output = HERE.parent / 'results' / filename
    require(args.max_minutes > 0, 'Budget must be positive')
    if args.action == 'prepare':
        require(args.upstream is not None, '--upstream required')
        prepare(args.upstream, args.work)
        return
    if args.action == 'finalize':
        finalize(args.panel, args.shor, args.output)
        return
    library = args.work/('qecc_cuda.so' if args.backend == 'cuda' else 'qecc_cpu.so')
    compile_core(library, cuda=args.backend == 'cuda')
    if args.action == 'build':
        return
    core = Core(library)
    streams = {name: Stream(args.work/name/'ops.bin', args.work/name/'decoded.bin') for name in NAMES}
    if args.action == 'cross-check':
        atomic_json(args.output, cross_check(core, streams, args.work, args.backend == 'cuda'))
    else:
        target = args.target_shots
        if target is None:
            import torch
            label = torch.cuda.get_device_name(0) if torch.cuda.is_available() else 'cpu'
            target = 100_000_000 if 'A100' in label else 50_000_000 if 'L4' in label else 20_000_000
        require(target > 0, 'Target shots must be positive')
        run_sweep(core, streams, args.work, args.output, args.backend == 'cuda', target, args.max_minutes, args.batch_shots, args.workers)


if __name__ == '__main__':
    try:
        main()
    except (ValueError, OSError, subprocess.CalledProcessError) as error:
        # Do not serialize platform exception messages containing local paths.
        print('FAIL: '+(str(error) if isinstance(error, ValueError) else type(error).__name__), file=sys.stderr)
        sys.exit(1)
