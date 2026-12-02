# Related-Key Boomerang Attacks on Full HIGHT

**Raullen Chai, Xinxin Fan — MachineFi Labs**

[Paper (PDF)](paper/main.pdf) · [LaTeX source](paper/main.tex) · [Offline verifier](run_quick_verify.py)

Disjoint three-byte periodic relays support related-key boomerang attacks on all 32 rounds of HIGHT, including whitening, over explicitly defined weak-key classes. This package contains the paper, reference implementation, verification suites, native recovery solvers, and archived experimental results.

## Headline results

| Result | Rounds | Weak-key class | Cost / measured outcome |
| :--- | :--- | :--- | :--- |
| Low-Buffer Adaptive Boomerang | 32 | $2^{103.39}$ keys | $2^{65.34}$ modeled encryptions; 5 MiB active buffer |
| Algebraic-MITM Rectangle | 32 | $2^{110.54}$–$2^{111.75}$ keys | $2^{63.95}$–$2^{65.09}$ arithmetic work; 88.7–164.7 EB tables, before RAM costs |
| Conditional multi-tile coverage | 32 | Approximately $2^{120.82}$ keys | Cumulative modeled work at most $2^{80}$, subject to additional cumulative-query assumptions |
| Live CPU recovery | 16 / 20 | $2^{106.7}$ / $2^{110.8}$ keys | 20/20 and 5/5 exact 128-bit key recoveries |
| Live dual-GPU recovery | 25 | $2^{114.81}$ keys | 3/3 exact 128-bit key recoveries; mean 790.42 s (13.17 min) |

Full-round costs are analytical; live key recovery reaches 25 contiguous whitened rounds (78.125% of HIGHT). The attacks require chosen related-key access. The low-buffer construction uses near-codebook data, and active-buffer figures exclude auxiliary storage and runtime memory. The 16-round total repeats ten keys on two CPUs. Trial counts do not establish population success rates. The paper's corrected cost accounting supersedes historical totals in archived logs.

## Quick offline verification

From this directory, with Python 3 and its standard library only:

```bash
python3 run_quick_verify.py
```

Expected result: **6/6 PASS**. No network, GPU, compiler, or third-party Python packages are needed. The six suites check HIGHT known-answer vectors and round constants; exact weak-key sets and four-key closure; a concrete carry-obstruction counterexample; bottom-whitening key-byte necessity; algebraic meet-in-the-middle identities; and all 13 archived JSON logs against the paper.

## CPU verification

The 16/20-round CPU solver requires ARM64 NEON (Apple Silicon or Linux aarch64), a C11 compiler, and pthreads. It is a shared library accessed through Python `ctypes`, with no standalone entry point or x86 SIMD fallback.

```bash
cc -O3 -shared -fPIC src/hight_live_cpu_16r_20r.c -o hight_live_cpu_16r_20r.so -lpthread
python3 src/verify_live_differential_kat.py
```

The verifier performs the static oracle-isolation audit and differential known-answer / roundtrip checks against the Python reference across 16, 20, 22, 23, 24, 25, and 32 rounds. These checks are distinct from rerunning the archived recovery benchmarks.

## Reproduce 25-round GPU recovery

Requires Python 3, NVIDIA CUDA Toolkit (`nvcc` 12.x or newer with support for the target GPU), a compatible host compiler, and an NVIDIA GPU. Experiments used two NVIDIA Grace Blackwell GB10 GPUs (`sm_121`). Use a toolkit supporting that architecture; `-arch=native` targets the installed device.

```bash
nvcc -O3 -arch=native -Xcompiler -fPIC -shared src/hight_live_gpu_25r.cu -o hight_live_gpu_25r.so -lpthread
python3 src/verify_live_differential_kat.py --gpu-so ./hight_live_gpu_25r.so

# End-to-end recovery on one local GPU:
python3 src/replay_live_gpu_25r.py --nodes local

# Or distribute recovery over two SSH-accessible GPU hosts:
python3 src/replay_live_gpu_25r.py --nodes gpu-node-1,gpu-node-2
```

The replay driver builds and deploys its shared library automatically. Remote hosts need Python 3, CUDA, and working SSH/SCP access; `nvcc` must be on PATH, or supplied with `--nvcc`. Replay output is written to `results/hight_live_gpu_25r_replay.json`, preserving the archived benchmark. Runtime depends on hardware and host configuration; the reported 13.17-minute mean is from the archived dual-GPU trials.

For the 23/24-round variants:

```bash
nvcc -O3 -arch=native -Xcompiler -fPIC -shared src/hight_live_gpu_23r_24r.cu -o hight_live_gpu_23r_24r.so -lpthread
python3 src/verify_live_differential_kat.py --gpu-so ./hight_live_gpu_23r_24r.so
python3 src/replay_live_gpu_23r_24r.py --nodes local
```

## Additional experiments

Full CP-SAT search scripts require Python 3.9+, NumPy, Google OR-Tools (`pip install numpy ortools`), and a C11 compiler. To regenerate the explicit 39,464-tile dictionary, set `export=True` on the `relaxed_5mb` entry in `src/hight_32r_tile_dictionary.py` and run that script. The compact archive omits this array. The conditional coverage estimate also requires auxiliary dictionary storage and roughly $2^{77}$ cumulative base-key queries; 5 MiB is a per-tile active-buffer bound.

## Directory map

```text
paper/                 PDF, LaTeX source, bibliography, class and support files
src/                   Reference cipher, algebraic checks, CP-SAT searches,
                       C11/NEON and CUDA solvers, differential checks and replay drivers
results/               13 archived JSON experiment logs
run_quick_verify.py    Six standard-library verification suites
```

Build the paper from `paper/` with `tectonic main.tex` (a TeX bundle may need to be downloaded on first use).

## License

Code is released under the repository's [Apache License 2.0](../LICENSE). Third-party paper support files retain their respective notices and licensing terms.
