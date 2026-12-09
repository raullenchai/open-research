import modal
import subprocess
import time
import os
import pathlib

app = modal.App("mnt4-126-sieve-fsq-turbo")
vol = modal.Volume.from_name("mnt4-126-vol", create_if_missing=True)

cuda_image = (
    modal.Image.from_registry("nvidia/cuda:12.8.0-devel-ubuntu22.04", add_python="3.11")
    .pip_install("sympy")
)

HERE = pathlib.Path(__file__).parent
FSQ_PATH = HERE / "mnt4_126_modal_sieve_fsq.py"

def build_fsq_turbo_cuda(b_sieve: int = (1 << 21), q_min_override: int = 0) -> str:
    import sys
    sys.path.insert(0, str(HERE))
    from mnt4_126_modal_sieve_fsq import build_fsq_cuda
    src = build_fsq_cuda()
    # Keep B_FB = 2^23 in replay_fb_barrett_kernel (exact factorization <= 2^23!),
    # but cap T3 sieve array at b_sieve (e.g. 2^20 or 2^21) -> cuts t3 from 17.6ms to ~2.5-4.5ms!
    src = src.replace(
        'else                    { g_t3.push_back(id1); g_t3.push_back(id2); }',
        f'else if (ell <= {b_sieve}u) {{ g_t3.push_back(id1); g_t3.push_back(id2); }}'
    )
    src = src.replace(
        'else                    { f_t3.push_back(id1); f_t3.push_back(id2); }',
        f'else if (ell <= {b_sieve}u) {{ f_t3.push_back(id1); f_t3.push_back(id2); }}'
    )
    assert f'else if (ell <= {b_sieve}u)' in src, "Failed to patch b_sieve!"

    if q_min_override > 0:
        # Support f-side FB special-q in [q_min_override, B_FB] -> ZERO new columns & up to 2 f-LPs!
        old_filt_f = '''    uint32_t flp_ex[2]; uint8_t n_ex = 0;
    if (!finish_2lp(nf_q, d_ffacs + tid * MAX_FAC, d_fcnt[tid], B_FB, L_LP, 1, flp_ex, n_ex)) return;
    uint32_t flp[2] = {q_val, flp_ex[0]};
    uint8_t n_flp = (uint8_t)(1 + n_ex);'''
        new_filt_f = '''    uint32_t flp[2] = {0u, 0u}; uint8_t n_flp = 0;
    if (q_val > B_FB) {
        uint32_t flp_ex[2] = {0u, 0u}; uint8_t n_ex = 0;
        if (!finish_2lp(nf_q, d_ffacs + tid * MAX_FAC, d_fcnt[tid], B_FB, L_LP, 1, flp_ex, n_ex)) return;
        flp[0] = q_val; flp[1] = flp_ex[0]; n_flp = (uint8_t)(1 + n_ex);
    } else {
        if (!finish_2lp(nf_q, d_ffacs + tid * MAX_FAC, d_fcnt[tid], B_FB, L_LP, 2, flp, n_flp)) return;
    }'''
        assert old_filt_f in src, "Failed to match old_filt_f!"
        src = src.replace(old_filt_f, new_filt_f)

        old_sq_f = '''        if (ell > B_FB) {
            if ((int)sq_list.size() < sq_count && powmod64(ell - (3 % ell), (ell - 1) >> 1, ell) == 1) {
                int64_t sm3 = sqrt_mod_p(ell - (3 % ell), ell);
                uint64_t tau_l = (17ULL + 5ULL * (ell - w0)) % ell;
                for (int sg = 0; sg < 2 && (int)sq_list.size() < sq_count; sg++) {
                    uint64_t num = (sg == 0) ? (ell - 1ULL + (uint64_t)sm3) : (ell - 1ULL + ell - (uint64_t)sm3);
                    uint64_t yr = mulmod64(mulmod64(num % ell, inv2, ell), tau_l, ell);
                    int64_t rx = sqrt_mod_p(yr, ell);
                    if (rx >= 0) {
                        if (sq_seen >= sq_start) sq_list.push_back(Ideal{ell, w0, (uint32_t)rx, lg});
                        sq_seen++;
                    }
                }
            }
            continue;
        }'''
        new_sq_f = f'''        if (ell >= {q_min_override}u && ell <= B_FB && (int)sq_list.size() < sq_count && powmod64(ell - (3 % ell), (ell - 1) >> 1, ell) == 1) {{
            int64_t sm3 = sqrt_mod_p(ell - (3 % ell), ell);
            uint64_t tau_l = (17ULL + 5ULL * (ell - w0)) % ell;
            for (int sg = 0; sg < 2 && (int)sq_list.size() < sq_count; sg++) {{
                uint64_t num = (sg == 0) ? (ell - 1ULL + (uint64_t)sm3) : (ell - 1ULL + ell - (uint64_t)sm3);
                uint64_t yr = mulmod64(mulmod64(num % ell, inv2, ell), tau_l, ell);
                int64_t rx = sqrt_mod_p(yr, ell);
                if (rx >= 0) {{
                    if (sq_seen >= sq_start) sq_list.push_back(Ideal{{ell, w0, (uint32_t)rx, lg}});
                    sq_seen++;
                }}
            }}
        }}
        if (ell > B_FB) continue;'''
        assert old_sq_f in src, "Failed to match old_sq_f!"
        src = src.replace(old_sq_f, new_sq_f)
        src = src.replace(
            'uint64_t prime_lim64 = (uint64_t)B_FB + std::max<uint64_t>(1000000ULL, (uint64_t)sq_end * 90ULL);',
            'uint64_t prime_lim64 = (uint64_t)B_FB + 100ULL;'
        )
    return src

@app.function(gpu="B200", max_containers=6, image=cuda_image, volumes={"/vol": vol}, timeout=3600)
def run_fsq_turbo_worker(cuda_src: str, sq_start: int, sq_count: int, tg: int, tf: int, out_name: str):
    with open("/tmp/mnt4_sieve_fsq_t.cu", "w") as f:
        f.write(cuda_src)
    res = subprocess.run(["nvcc", "-O3", "-arch=native", "--use_fast_math", "/tmp/mnt4_sieve_fsq_t.cu", "-o", "/tmp/mnt4_sieve_fsq_t"],
                         capture_output=True, text=True)
    if res.returncode != 0:
        return "COMPILE ERROR:\n" + res.stderr + "\n" + res.stdout
    out_path = f"/vol/{out_name}" if out_name else ""
    if out_path:
        os.makedirs(os.path.dirname(out_path), exist_ok=True)
    r = subprocess.run(
        ["/tmp/mnt4_sieve_fsq_t", str(1 << 23), str(1 << 27), str(sq_start), str(sq_count), str(tg), str(tf), out_path],
        capture_output=True, text=True
    )
    if out_path:
        vol.commit()
    return r.stdout + r.stderr

@app.local_entrypoint()
def main(mode: str = "cal", b_sieve_bits: int = 21, workers: int = 18, sq_per_worker: int = 40000, sq_offset: int = 600000, tg: int = 116, tf: int = 52):
    if mode == "cal":
        for bs in (20, 21):
            s = build_fsq_turbo_cuda(1 << bs)
            for (tg_t, tf_t) in [(116, 52), (110, 48)]:
                print(f"\n=== TURBO F-SQ B_SIEVE=2^{bs} tg={tg_t} tf={tf_t} ===")
                print(run_fsq_turbo_worker.remote(s, 0, 200, tg_t, tf_t, ""))
    elif mode == "ffb-cal":
        s = build_fsq_turbo_cuda(1 << b_sieve_bits, q_min_override=(1 << 18))
        for (tg_t, tf_t) in [(116, 52), (110, 56)]:
            print(f"\n=== TURBO F-FB-SQ [2^18, 2^23] B_SIEVE=2^{b_sieve_bits} tg={tg_t} tf={tf_t} ===")
            print(run_fsq_turbo_worker.remote(s, 0, 200, tg_t, tf_t, ""))
    elif mode == "ffb":
        # 135,000 f-side FB orbits in [2^18, 2^23] -> ZERO NEW COLUMNS, ~6.8 min on 6x B200!
        s = build_fsq_turbo_cuda(1 << b_sieve_bits, q_min_override=(1 << 18))
        jobs = [(s, sq_offset + w * sq_per_worker, sq_per_worker, tg, tf, f"rels_v5_b23_ffb{w:02d}.bin")
                for w in range(workers)]
        print(f"Launching {workers} TURBO F-FB-SQ [2^18,2^23] (B_sieve=2^{b_sieve_bits}, max 6 B200s) x {sq_per_worker} sq (tg={tg}, tf={tf})...")
        t0 = time.time()
        for idx, res in enumerate(run_fsq_turbo_worker.starmap(jobs)):
            print(f"\n--- Turbo F-FB {idx:02d} done ({time.time()-t0:.1f}s) ---\n{res}")
        print(f"\nALL TURBO F-FB WORKERS COMPLETE in {(time.time()-t0)/60.0:.2f} min!")
    elif mode == "prod":
        src = build_fsq_turbo_cuda(1 << b_sieve_bits)
        jobs = [(src, sq_offset + w * sq_per_worker, sq_per_worker, tg, tf, f"rels_v5_b23_fsqt{sq_offset//sq_per_worker + w:02d}.bin")
                for w in range(workers)]
        print(f"Launching {workers} TURBO F-SQ (B_sieve=2^{b_sieve_bits}, max 6 B200s) x {sq_per_worker} sq (offset={sq_offset}, tg={tg}, tf={tf})...")
        t0 = time.time()
        for idx, res in enumerate(run_fsq_turbo_worker.starmap(jobs)):
            print(f"\n--- Turbo F-SQ {idx:02d} done ({time.time()-t0:.1f}s) ---\n{res}")
        print(f"\nALL TURBO F-SQ WORKERS COMPLETE in {(time.time()-t0)/60.0:.2f} min!")
