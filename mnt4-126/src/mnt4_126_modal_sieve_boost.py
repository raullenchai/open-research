import modal
import subprocess
import time
import os
import struct

app = modal.App("mnt4-126-sieve-boost")
vol = modal.Volume.from_name("mnt4-126-vol", create_if_missing=True)

cuda_image = (
    modal.Image.from_registry("nvidia/cuda:12.8.0-devel-ubuntu22.04", add_python="3.11")
    .pip_install("sympy")
)

# Read exact verified CUDA_V5 source and patch ONLY two things cleanly:
#   1. Support arbitrary [Q_MIN, Q_MAX] special-q range (including FB primes q in [2^18, 2^23] -> ZERO NEW COLUMNS!)
#   2. Support shifted disjoint i0 slab (I0_SHIFT = 0 or +128 -> i0 in [64, 191] -> 100% disjoint from [-64, 63]!)
import pathlib
V5_PATH = pathlib.Path(__file__).parent / "mnt4_126_modal_sieve_v5.py"

@app.function(gpu="B200", image=cuda_image, volumes={"/vol": vol}, timeout=3600)
def run_boost_worker(cuda_src: str, b_bits: int, l_bits: int, q_min: int, sq_start: int, sq_count: int, tg: int, tf: int, out_name: str):
    with open("/tmp/mnt4_sieve_boost.cu", "w") as f:
        f.write(cuda_src)
    res = subprocess.run(["nvcc", "-O3", "-arch=native", "--use_fast_math", "/tmp/mnt4_sieve_boost.cu", "-o", "/tmp/mnt4_sieve_boost"],
                         capture_output=True, text=True)
    if res.returncode != 0:
        return "COMPILE ERROR:\n" + res.stderr + "\n" + res.stdout
    out_path = f"/vol/{out_name}"
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    r = subprocess.run(
        ["/tmp/mnt4_sieve_boost", str(1 << b_bits), str(1 << l_bits), str(sq_start), str(sq_count), str(tg), str(tf), out_path, str(q_min)],
        capture_output=True, text=True
    )
    vol.commit()
    return r.stdout + r.stderr

def build_boost_cuda(i0_shift: int = 0) -> str:
    txt = V5_PATH.read_text()
    start = txt.index("CUDA_V5 = r'''") + len("CUDA_V5 = r'''")
    end = txt.index("\n'''", start)
    src = txt[start:end]
    # Patch main() to accept argv[8] = q_min (defaults to B_FB + 1) and collect sq_list for ell >= q_min!
    src = src.replace(
        'const char *out_path = (argc > 7) ? argv[7] : "";',
        'const char *out_path = (argc > 7) ? argv[7] : "";\n    uint32_t q_min = (argc > 8) ? (uint32_t)atoi(argv[8]) : (B_FB + 1u);'
    )
    src = src.replace(
        'uint64_t prime_lim64 = (uint64_t)B_FB + std::max<uint64_t>(1000000ULL, (uint64_t)sq_end * 90ULL);',
        'uint64_t prime_lim64 = std::max<uint64_t>(B_FB, (uint64_t)q_min + std::max<uint64_t>(1000000ULL, (uint64_t)sq_end * 90ULL));'
    )
    # Allow ell >= q_min into sq_list EVEN IF ell <= B_FB!
    old_sq_block = '''        if (ell > B_FB) {
            if ((int)sq_list.size() < sq_count) {
                uint64_t tau_l = (17ULL + 5ULL * (ell - w0)) % ell;
                uint64_t x_mod = (uint64_t)(((X_PARAM % (int64_t)ell) + ell) % ell);
                int64_t rx = sqrt_mod_p(mulmod64(x_mod, tau_l, ell), ell);
                if (rx >= 0) {
                    if (sq_seen >= sq_start) sq_list.push_back(Ideal{ell, w0, (uint32_t)rx, lg});
                    sq_seen++;
                }
            }
            continue;
        }'''
    new_sq_block = '''        if (ell >= q_min && ell != 13 && ell != 13331 && ell != 52883 && (int)sq_list.size() < sq_count) {
            uint64_t tau_l = (17ULL + 5ULL * (ell - w0)) % ell;
            uint64_t x_mod = (uint64_t)(((X_PARAM % (int64_t)ell) + ell) % ell);
            int64_t rx = sqrt_mod_p(mulmod64(x_mod, tau_l, ell), ell);
            if (rx >= 0) {
                if (sq_seen >= sq_start) sq_list.push_back(Ideal{ell, w0, (uint32_t)rx, lg});
                sq_seen++;
            }
        }
        if (ell > B_FB) continue;'''
    assert old_sq_block in src, "Failed to locate sq_block in CUDA_V5!"
    src = src.replace(old_sq_block, new_sq_block)

    if i0_shift != 0:
        # Shift i0 from [-64, 63] to [-64 + i0_shift, 63 + i0_shift] (e.g. [64, 191] for i0_shift=+128)!
        # 1. sieve_small_kernel: r = s1*i1 + s2*i2 + s3*i3 - i0_min (where i0_min = -64 + i0_shift)
        i0_min = -64 + i0_shift
        i0_max = 63 + i0_shift
        src = src.replace(
            'int64_t r = (int64_t)sp.s1 * i1 + (int64_t)sp.s2 * i2 + (int64_t)sp.s3 * i3 + I0_HALF;',
            f'int64_t r = (int64_t)sp.s1 * i1 + (int64_t)sp.s2 * i2 + (int64_t)sp.s3 * i3 - ({i0_min});'
        )
        # 2. K[j] bound in compute_4dlll_exact: max |x0| = max(|i0_min|, |i0_max|)
        mx0 = float(max(abs(i0_min), abs(i0_max)))
        src = src.replace(
            'double bd = 64.0 * fabs(M[0][4 + j]) + 32.0 * (fabs(M[1][4 + j]) + fabs(M[2][4 + j]) + fabs(M[3][4 + j]));',
            f'double bd = {mx0:.1f} * fabs(M[0][4 + j]) + 32.0 * (fabs(M[1][4 + j]) + fabs(M[2][4 + j]) + fabs(M[3][4 + j]));'
        )
        # 3. clip_interval and idx packing in t2 and t3
        src = src.replace(
            'if (!clip_interval(x0, u0_0, -64, 63, lo, hi)) continue;',
            f'if (!clip_interval(x0, u0_0, {i0_min}, {i0_max}, lo, hi)) continue;'
        )
        src = src.replace(
            '(uint32_t)(x0 + k0*u0_0 + 64));',
            f'(uint32_t)(x0 + k0*u0_0 - ({i0_min})));'
        )
        # 4. init_f_survivors_kernel i0 unpacking
        src = src.replace(
            'int32_t i0 = (int32_t)(idx & 127u) - I0_HALF;',
            f'int32_t i0 = (int32_t)(idx & 127u) + ({i0_min});'
        )
    return src

@app.local_entrypoint()
def main(mode: str = "fb-sq", workers: int = 10, sq_per_worker: int = 13500, tg: int = 112, tf: int = 78):
    if mode == "fb-sq":
        # Sieve 135,000 g-side FB primes in [2^18, 2^23] -> ZERO NEW COLUMNS! (~7 min on 10x B200!)
        src = build_boost_cuda(i0_shift=0)
        q_min = 1 << 18
        jobs = [(src, 23, 27, q_min, w * sq_per_worker, sq_per_worker, tg, tf, f"rels_v5_b23_fb{w:02d}.bin") for w in range(workers)]
        print(f"Launching {workers} B200 FB-special-q workers x {sq_per_worker} sq (q >= {q_min}, ZERO new cols)...")
    elif mode == "shift-sq":
        # Sieve disjoint shifted slab i0 in [64, 191] on existing g-side sqs [0 .. workers*sq_per_worker)!
        src = build_boost_cuda(i0_shift=128)
        q_min = (1 << 23) + 1
        jobs = [(src, 23, 27, q_min, w * sq_per_worker, sq_per_worker, tg, tf, f"rels_v5_b23_sh{w:02d}.bin") for w in range(workers)]
        print(f"Launching {workers} B200 Shifted-Shell (i0 in [64,191]) workers x {sq_per_worker} sq (ZERO new cols)...")
    else:
        raise ValueError(f"Unknown mode {mode}")
    t0 = time.time()
    for idx, res in enumerate(run_boost_worker.starmap(jobs)):
        print(f"\n--- Boost worker {idx:02d} done ({time.time()-t0:.1f}s) ---\n{res}")
    print(f"\nALL BOOST WORKERS COMPLETE in {(time.time()-t0)/60.0:.2f} min!")
