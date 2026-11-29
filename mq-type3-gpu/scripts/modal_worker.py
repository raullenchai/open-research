"""Research launcher. Raullen Chai (MachineFi Labs), raullen@machinefi.com."""
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

import modal
import os

app = modal.App("mq-type3-l40s-worker")
vol = modal.Volume.from_name("mq-type3-vol", create_if_missing=True)

image = (
    modal.Image.from_registry("nvidia/cuda:12.8.0-devel-ubuntu22.04", add_python="3.11")
    .apt_install("g++")
    .add_local_file(
        str(ROOT / "src" / "mq_gf31_int8_v4.cu"),
        "/root/mq_gf31_int8_v4.cu",
    )
    .add_local_file(
        str(ROOT / "src" / "bw2_gf31_gpu_tiled.cu"),
        "/root/bw2_gf31_gpu_tiled.cu",
    )
    .add_local_file(
        str(ROOT / "data" / "challenge-3-39-0.bz2"),
        "/root/challenge-3-39-0.bz2",
    )
)

def prepare_challenge(guess: int):
    import bz2
    if not 0 <= guess < 31:
        raise ValueError("guess must be in GF(31): 0..30")
    Path("/root/challenge-3-39-0.txt").write_bytes(
        bz2.decompress(Path("/root/challenge-3-39-0.bz2").read_bytes())
    )

@app.function(
    image=image,
    gpu="L40S",
    cpu=2.0,
    memory=16384,  # BW1 host memory allocation.
    timeout=86400,
    volumes={"/vol": vol},
)
def run_bw1_l40s(guess: int):
    import subprocess
    prepare_challenge(guess)
    os.makedirs("/vol/work", exist_ok=True)
    bin_path = f"/vol/work/S_g{guess}.bin"
    ckpt_path = f"/vol/work/ckpt_g{guess}.bin"
    done_flag = f"/vol/work/done_g{guess}.flag"
    if os.path.exists(done_flag):
        print(f"Guess {guess} already done.")
        return "ALREADY_DONE"

    subprocess.check_call(
        "nvcc -O3 -arch=native --use_fast_math /root/mq_gf31_int8_v4.cu -o /root/mq_gf31_int8_v4",
        shell=True,
    )
    # Run BW1 on local fast NVMe (/tmp) and move finished S_g*.bin to /vol for zero network-FS stall
    local_bin = f"/tmp/S_g{guess}.bin"
    local_ckpt = f"/tmp/ckpt_g{guess}.bin"
    if os.path.exists(bin_path) and os.path.getsize(bin_path) >= 26_139_947_000:
        print(f"Found completed {bin_path} on volume, skipping BW1.")
        return "BW1_SKIPPED"

    cmd = f"/root/mq_gf31_int8_v4 bw1 /root/challenge-3-39-0.txt 7 384 {guess} {local_bin} {local_ckpt}"
    print(f"Running: {cmd}", flush=True)
    subprocess.check_call(cmd, shell=True)
    subprocess.check_call(f"mv {local_bin} {bin_path} && rm -f {local_ckpt}", shell=True)
    vol.commit()
    print(f"BW1 complete for guess {guess}, saved to {bin_path}", flush=True)
    return "BW1_OK"

@app.function(
    image=image,
    gpu="L40S",
    cpu=8.0,
    memory=122880,  # BW2 needs substantially more host memory than BW1.
    timeout=43200,
    volumes={"/vol": vol},
)
def run_bw2_l40s(guess: int):
    import subprocess
    prepare_challenge(guess)
    vol.reload()
    bin_path = f"/vol/work/S_g{guess}.bin"
    log_path = f"/vol/work/bw2_g{guess}.log"
    done_flag = f"/vol/work/done_g{guess}.flag"
    sol_path = "/vol/work/SOLUTION_FOUND.txt"

    subprocess.check_call(
        'nvcc -O3 -arch=native -Xcompiler "-O3 -march=native -fopenmp" '
        '/root/bw2_gf31_gpu_tiled.cu -lcufft -lcublas -o /root/bw2_gf31_gpu_tiled',
        shell=True,
    )
    cmd = f"/root/bw2_gf31_gpu_tiled {bin_path} /root/challenge-3-39-0.txt {guess}"
    print(f"Running: {cmd}", flush=True)
    out_lines = []
    with subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1) as proc:
        for line in proc.stdout:
            print(line, end="", flush=True)
            out_lines.append(line)
        rc = proc.wait()
    full_out = "".join(out_lines)
    with open(log_path, "w") as f:
        f.write(full_out)
    if rc != 0:
        vol.commit()
        raise RuntimeError(f"BW2 failed with rc={rc}")

    if "VERIFIED SOLUTION (78/78" in full_out:
        with open(sol_path, "w") as f:
            f.write(full_out)
        vol.commit()
        print(f"*** WORLD RECORD SOLUTION FOUND AT x_38={guess}! ***", flush=True)
        return f"SOLUTION_FOUND:{guess}"

    if os.path.exists(bin_path):
        os.remove(bin_path)
    with open(done_flag, "w") as f:
        f.write("REJECTED_FULL_RANK\n")
    vol.commit()
    print(f"Guess {guess} rejected & cleaned up.", flush=True)
    return f"REJECTED:{guess}"

@app.local_entrypoint()
def main(guess: int = 18, guesses: str = ""):
    q = [int(x.strip()) for x in guesses.split(",") if x.strip()] if guesses else [guess]
    print(f"=== Launching Modal L40S split BW1->BW2 queue: {q} ===")
    for g in q:
        r1 = run_bw1_l40s.remote(g)
        print(f"[x_38={g}] BW1 result: {r1}", flush=True)
        if r1 == "ALREADY_DONE":
            continue
        r2 = run_bw2_l40s.remote(g)
        print(f"[x_38={g}] BW2 result: {r2}", flush=True)
        if str(r2).startswith("SOLUTION_FOUND"):
            print(f"*** STOPPING QUEUE: SOLUTION FOUND AT x_38={g}! ***", flush=True)
            break
