"""Research launcher. Raullen Chai (MachineFi Labs), raullen@machinefi.com."""
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

import modal

app = modal.App("mq-type3-gpu-bench")

image = (
    modal.Image.from_registry("nvidia/cuda:12.8.0-devel-ubuntu22.04", add_python="3.11")
    .apt_install("g++")
    .add_local_file(
        str(ROOT / "src" / "mq_gf31_int8_v4.cu"),
        "/root/mq_gf31_int8_v4.cu",
    )
)

def _run_bench():
    import subprocess
    smi = subprocess.check_output(
        "nvidia-smi --query-gpu=name,memory.total --format=csv,noheader", shell=True, text=True
    ).strip()
    subprocess.check_call(
        "nvcc -O3 -arch=native --use_fast_math /root/mq_gf31_int8_v4.cu -o /root/mq_gf31_int8_v4",
        shell=True,
    )
    out = subprocess.check_output("/root/mq_gf31_int8_v4", shell=True, text=True)
    return f"GPU: {smi}\n{out}"

@app.function(image=image, gpu="L40S", timeout=300)
def bench_l40s():
    return _run_bench()

@app.function(image=image, gpu="H100", timeout=300)
def bench_h100():
    return _run_bench()

@app.function(image=image, gpu="B200", timeout=300)
def bench_b200():
    return _run_bench()

@app.local_entrypoint()
def main():
    f_l40s = bench_l40s.spawn()
    f_h100 = bench_h100.spawn()
    f_b200 = bench_b200.spawn()
    for name, fut in [("L40S", f_l40s), ("H100", f_h100), ("B200", f_b200)]:
        print(f"\n================ {name} ================")
        try:
            print(fut.get())
        except Exception as e:
            print(f"ERROR: {e}")
