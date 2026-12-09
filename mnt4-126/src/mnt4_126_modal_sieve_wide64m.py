import modal
import subprocess
import time
import os
import pathlib

app = modal.App("mnt4-126-sieve-wide64m")
vol = modal.Volume.from_name("mnt4-126-vol", create_if_missing=True)

cuda_image = (
    modal.Image.from_registry("nvidia/cuda:12.8.0-devel-ubuntu22.04", add_python="3.11")
    .pip_install("sympy")
)

V5_PATH = pathlib.Path(__file__).parent / "mnt4_126_modal_sieve_v5.py"

def build_wide64m_cuda(b_sieve: int = (1 << 20)) -> str:
    txt = V5_PATH.read_text()
    start = txt.index("CUDA_V5 = r'''") + len("CUDA_V5 = r'''")
    end = txt.index("\n'''", start)
    src = txt[start:end]

    # 1. Expand box from 128x64x64x32 (16 MB) to 128x128x128x32 (64 MB = 4x volume, 3x NEW outer shell!)
    #    Pays 4D-LLL + M=U^{-1} ONCE per prime instead of 3x!
    src = src.replace('static constexpr int I1_LEN = 64,  I1_HALF = 32;', 'static constexpr int I1_LEN = 128, I1_HALF = 64;')
    src = src.replace('static constexpr int I2_LEN = 64,  I2_HALF = 32;', 'static constexpr int I2_LEN = 128, I2_HALF = 64;')
    src = src.replace('static constexpr uint32_t VOL_SIZE = 128u * 64u * 64u * 32u; // 16,777,216 bytes (16 MB)',
                      'static constexpr uint32_t VOL_SIZE = 128u * 128u * 128u * 32u; // 67,108,864 bytes (64 MB)')

    # 2. Cap Tier-3 sieve table at b_sieve (keep full B_FB = 2^23 in Barrett replay!)
    src = src.replace(
        'else                    { g_t3.push_back(id1); g_t3.push_back(id2); }',
        f'else if (ell <= {b_sieve}u) {{ g_t3.push_back(id1); g_t3.push_back(id2); }}'
    )
    src = src.replace(
        'else                    { f_t3.push_back(id1); f_t3.push_back(id2); }',
        f'else if (ell <= {b_sieve}u) {{ f_t3.push_back(id1); f_t3.push_back(id2); }}'
    )
    assert f'else if (ell <= {b_sieve}u)' in src

    # 3. Tier-1 shared-memory kernel: 4096 blocks (i2_u in 0..127, i3 in 0..31) x 128 threads (i1_u in 0..127)
    assert 'int i2_u = blk & 63, i3 = blk >> 6, i1_u = threadIdx.x;' in src
    src = src.replace(
        'int i2_u = blk & 63, i3 = blk >> 6, i1_u = threadIdx.x;',
        'int i2_u = blk & 127, i3 = blk >> 7, i1_u = threadIdx.x;'
    )
    src = src.replace('__shared__ uint8_t sh[64][128];', '__shared__ uint8_t sh[128][128];')
    src = src.replace(
        'uint32_t base = (((uint32_t)i3 << 19) | ((uint32_t)i2_u << 13) | ((uint32_t)i1_u << 7));',
        'uint32_t base = (((uint32_t)i3 << 21) | ((uint32_t)i2_u << 14) | ((uint32_t)i1_u << 7));'
    )
    src = src.replace('sieve_small_kernel<<<2048, 64>>>', 'sieve_small_kernel<<<4096, 128>>>')

    # 4. 4D-LLL Gram-Schmidt box weights & bounding box K[j]
    src = src.replace(
        'double vi0 = 0.5 * U[i][0], vi1 = (double)U[i][1], vi2 = (double)U[i][2], vi3 = (double)U[i][3];',
        'double vi0 = 0.5 * U[i][0], vi1 = 0.5 * U[i][1], vi2 = 0.5 * U[i][2], vi3 = (double)U[i][3];'
    )
    src = src.replace(
        'double bd = 64.0 * fabs(M[0][4 + j]) + 32.0 * (fabs(M[1][4 + j]) + fabs(M[2][4 + j]) + fabs(M[3][4 + j]));',
        'double bd = 64.0 * (fabs(M[0][4 + j]) + fabs(M[1][4 + j]) + fabs(M[2][4 + j])) + 32.0 * fabs(M[3][4 + j]);'
    )
    src = src.replace('compute_4dlll_exact(id, B_flat, 20, sh_U, sh_K)', 'compute_4dlll_exact(id, B_flat, 28, sh_U, sh_K)')
    src = src.replace('compute_4dlll_exact(id, B_flat, 10, U, K)', 'compute_4dlll_exact(id, B_flat, 14, U, K)')

    # 5. Tier-2 & Tier-3 clipping and 26-bit idx packing
    assert src.count('if (!clip_interval(x1, u0_1, -32, 31, lo, hi)) continue;') == 2
    assert src.count('if (!clip_interval(x2, u0_2, -32, 31, lo, hi)) continue;') == 2
    src = src.replace('if (!clip_interval(x1, u0_1, -32, 31, lo, hi)) continue;',
                      'if (!clip_interval(x1, u0_1, -64, 63, lo, hi)) continue;')
    src = src.replace('if (!clip_interval(x2, u0_2, -32, 31, lo, hi)) continue;',
                      'if (!clip_interval(x2, u0_2, -64, 63, lo, hi)) continue;')
    old_idx1 = 'uint32_t idx = (((uint32_t)(x3 + k0*u0_3) << 19) | ((uint32_t)(x2 + k0*u0_2 + 32) << 13) |\n                                ((uint32_t)(x1 + k0*u0_1 + 32) << 7) | (uint32_t)(x0 + k0*u0_0 + 64));'
    new_idx1 = 'uint32_t idx = (((uint32_t)(x3 + k0*u0_3) << 21) | ((uint32_t)(x2 + k0*u0_2 + 64) << 14) |\n                                ((uint32_t)(x1 + k0*u0_1 + 64) << 7) | (uint32_t)(x0 + k0*u0_0 + 64));'
    assert old_idx1 in src
    src = src.replace(old_idx1, new_idx1)

    old_idx2 = 'uint32_t idx = (((uint32_t)(x3 + k0*u0_3) << 19) | ((uint32_t)(x2 + k0*u0_2 + 32) << 13) |\n                                    ((uint32_t)(x1 + k0*u0_1 + 32) << 7) | (uint32_t)(x0 + k0*u0_0 + 64));'
    new_idx2 = 'uint32_t idx = (((uint32_t)(x3 + k0*u0_3) << 21) | ((uint32_t)(x2 + k0*u0_2 + 64) << 14) |\n                                    ((uint32_t)(x1 + k0*u0_1 + 64) << 7) | (uint32_t)(x0 + k0*u0_0 + 64));'
    assert old_idx2 in src
    src = src.replace(old_idx2, new_idx2)

    # 6. scan_survivors_kernel: SKIP inner w00..w63 core (i1 in [-32,31] && i2 in [-32,31]) -> 100% DISJOINT!
    old_scan = '''    uint32_t idx = (blockIdx.x * blockDim.x + threadIdx.x) * 4u;
    if (idx >= VOL_SIZE) return;'''
    new_scan = '''    uint32_t idx = (blockIdx.x * blockDim.x + threadIdx.x) * 4u;
    if (idx >= VOL_SIZE) return;
    int32_t si1 = (int32_t)((idx >> 7) & 127u) - 64;
    int32_t si2 = (int32_t)((idx >> 14) & 127u) - 64;
    if (si1 >= -32 && si1 <= 31 && si2 >= -32 && si2 <= 31) return;'''
    assert old_scan in src
    src = src.replace(old_scan, new_scan)

    # 7. init_f_survivors_kernel 26-bit unpacking + bump MAX_SURV
    src = src.replace('int32_t i1 = (int32_t)((idx >> 7) & 63u) - I1_HALF;', 'int32_t i1 = (int32_t)((idx >> 7) & 127u) - I1_HALF;')
    src = src.replace('int32_t i2 = (int32_t)((idx >> 13) & 63u) - I2_HALF;', 'int32_t i2 = (int32_t)((idx >> 14) & 127u) - I2_HALF;')
    src = src.replace('int32_t i3 = (int32_t)((idx >> 19) & 31u);', 'int32_t i3 = (int32_t)((idx >> 21) & 31u);')
    src = src.replace('const uint32_t MAX_SURV = 32768;', 'const uint32_t MAX_SURV = 65536;')
    return src

@app.function(gpu="B200", max_containers=6, image=cuda_image, volumes={"/vol": vol}, timeout=3600)
def run_wide64m_worker(cuda_src: str, sq_start: int, sq_count: int, tg: int, tf: int, out_name: str, check_novelty: bool = False):
    with open("/tmp/mnt4_sieve_w64.cu", "w") as f:
        f.write(cuda_src)
    res = subprocess.run(["nvcc", "-O3", "-arch=native", "--use_fast_math", "/tmp/mnt4_sieve_w64.cu", "-o", "/tmp/mnt4_sieve_w64"],
                         capture_output=True, text=True)
    if res.returncode != 0:
        return "COMPILE ERROR:\n" + res.stderr + "\n" + res.stdout
    out_path = f"/vol/{out_name}" if out_name else "/tmp/w64_cal.bin"
    if out_name:
        os.makedirs(os.path.dirname(out_path), exist_ok=True)
    r = subprocess.run(
        ["/tmp/mnt4_sieve_w64", str(1 << 23), str(1 << 27), str(sq_start), str(sq_count), str(tg), str(tf), out_path],
        capture_output=True, text=True
    )
    msg = r.stdout + r.stderr
    if out_name:
        vol.commit()
    elif check_novelty:
        # Measure exact novelty of /tmp/w64_cal.bin vs existing /vol/rels_v5_b23_w00..w63!
        import struct, math
        def load_proj(path):
            s = set()
            data = open(path, "rb").read()
            for off in range(0, len(data), 56):
                c0, c1, d0, d1 = struct.unpack_from("<qqqq", data, off)
                # normalize sign by first nonzero coord
                t = (c0, c1, d0, d1)
                for x in t:
                    if x != 0:
                        if x < 0: t = (-c0, -c1, -d0, -d1)
                        break
                s.add(t)
            return s
        new_s = load_proj("/tmp/w64_cal.bin")
        # Quick check against w00..w05 (plus full w00..w63 scan for exact global novelty!)
        seen = set()
        for w in range(64):
            p = f"/vol/rels_v5_b23_w{w:02d}.bin"
            if os.path.exists(p):
                data = open(p, "rb").read()
                for off in range(0, len(data), 56):
                    c0, c1, d0, d1 = struct.unpack_from("<qqqq", data, off)
                    t = (c0, c1, d0, d1)
                    if t in new_s: seen.add(t)
                    nt = (-c0, -c1, -d0, -d1)
                    if nt in new_s: seen.add(nt)
        msg += f"\n  [NOVELTY CHECK vs ALL 64 w00..w63] cal_hits={len(new_s)} | dup_in_w00_63={len(seen)} | BRAND_NEW={len(new_s)-len(seen)} ({100.0*(len(new_s)-len(seen))/max(1,len(new_s)):.1f}% NEW!!)\n"
    return msg

@app.local_entrypoint()
def main(mode: str = "cal", b_sieve_bits: int = 20, workers: int = 18, sq_per_worker: int = 35000, sq_offset: int = 0, tg: int = 100, tf: int = 68):
    if mode == "cal":
        for bs in (20, 21):
            src = build_wide64m_cuda(1 << bs)
            for (tg_t, tf_t) in [(104, 72), (98, 66)]:
                print(f"\n=== WIDE-64M OUTER SHELL B_SIEVE=2^{bs} tg={tg_t} tf={tf_t} ===")
                print(run_wide64m_worker.remote(src, 0, 200, tg_t, tf_t, "", check_novelty=(bs == 20 and tg_t == 98)))
    elif mode == "prod":
        src = build_wide64m_cuda(1 << b_sieve_bits)
        jobs = [(src, sq_offset + w * sq_per_worker, sq_per_worker, tg, tf, f"rels_v5_b23_w64_s{sq_offset + w * sq_per_worker}.bin", False)
                for w in range(workers)]
        print(f"Launching {workers} WIDE-64M OUTER-SHELL (B_sieve=2^{b_sieve_bits}, max 6 B200s) x {sq_per_worker} sq (offset={sq_offset}, tg={tg}, tf={tf}, ZERO new g-cols)...")
        t0 = time.time()
        for idx, res in enumerate(run_wide64m_worker.starmap(jobs)):
            print(f"\n--- Wide64M {idx:02d} done ({time.time()-t0:.1f}s) ---\n{res}")
        print(f"\nALL WIDE-64M WORKERS COMPLETE in {(time.time()-t0)/60.0:.2f} min!")
