# Related-Key Boomerang Attacks on Full HIGHT

**Authors:** Raullen Chai and Xinxin Fan (MachineFi Labs) · [← Open Research Index](../README.md)

[IACR ePrint 2026/3341](https://eprint.iacr.org/2026/3341) · [Paper (PDF)](paper/main.pdf) · [Offline verifier](run_quick_verify.py)

Disjoint three-byte periodic relays support related-key boomerang attacks on all 32 rounds of HIGHT, including whitening, over explicitly defined weak-key classes. This package contains the paper, reference implementation, verification suites, native recovery solvers, and archived experimental results.

## Headline results

| Result | Rounds | Weak-key class | Cost / measured outcome |
| :--- | :--- | :--- | :--- |
| Low-Buffer Adaptive Boomerang (I) | 32 | $2^{103.39}$–$2^{104.98}$ keys | $2^{65.24}$–$2^{65.51}$ encryptions; 5–9 MiB active buffer ($2^{63.38}$–$2^{63.42}$ distinct queries/key) |
| Algebraic-MITM Recovery (II) | 32 | $2^{110.54}$–$2^{110.95}$ keys | $2^{63.95}$–$2^{64.08}$ arithmetic work (CP two-table join or 80 GiB adaptive boomerang + external sort) |
| Multi-offset shared-$K_0$ dictionary | 32 | $2^{120.21}$–$2^{120.82}$ keys | Cumulative work $\le 2^{80}$ across 22,079–39,464 tiles (147.6 EB shared $K_0$ codebook) |
| Live CPU 128-bit recovery | 16 / 20 | $2^{106.71}$ / $2^{110.81}$ keys | 10/10 on each of 2 CPUs (16r) and 5/5 (20r); mean 3.71 s and 19.50 s |
| Live dual-GPU 128-bit recovery | 23 / 24 / 25 | $2^{116.33}$ / $2^{114.81}$ keys | 3/3 exact 128-bit recoveries at each round count; 25r mean 790.42 s (13.17 min) |

Full-round complexity figures are analytical; end-to-end black-box key recovery is executed up to 25 contiguous whitened rounds (78.125% of HIGHT), with a standalone verifiable 25-round boomerang quartet witness provided in Table 7 of the paper.

## Quick offline verification

From this directory, with Python 3 and its standard library only:

```bash
python3 run_quick_verify.py
```

Expected result: **7/7 PASS** in under 1 second. No network, GPU, compiler, or third-party Python packages are needed. The seven suites check HIGHT known-answer vectors and round constants; exact weak-key sets and four-key closure; a concrete carry-obstruction counterexample; bottom-whitening key-byte necessity; algebraic meet-in-the-middle identities; all 13 archived JSON logs against the paper; and the standalone 25-round boomerang quartet witness from Table 7.

## CPU verification and live 16r/20r recovery

The 16/20-round CPU solver requires ARM64 NEON (Apple Silicon or Linux aarch64), a C11 compiler, and pthreads:

```bash
python3 src/verify_live_differential_kat.py
python3 src/replay_live_cpu_16r_20r.py --rounds 16 --trials 1
```

`verify_live_differential_kat.py` runs the static oracle-isolation audit and differential known-answer / roundtrip checks across 16, 20, 22, 23, 24, 25, and 32 rounds; `replay_live_cpu_16r_20r.py` compiles `src/hight_live_cpu_16r_20r.c` automatically and executes live black-box 128-bit master-key recovery within a < 5 MiB buffer.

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

Full CP-SAT search scripts require Python 3.9+, NumPy, Google OR-Tools (`pip install numpy ortools`), and a C11 compiler. To regenerate the explicit 39,464-tile dictionary, set `export=True` on the `relaxed_5mb` entry in `src/hight_32r_tile_dictionary.py` and run that script. Multi-offset coverage stores the base key $K_0$'s $2^{64}$-block codebook once ($128\text{ EiB} / 147.6\text{ EB}$) while querying distinct related-key offsets across tiles with a 5 MiB per-tile active structure buffer.

## Directory map

```text
paper/                 Compiled paper PDF (main.pdf)
src/                   Reference cipher, algebraic checks, CP-SAT searches,
                       C11/NEON and CUDA solvers, differential checks and replay drivers
results/               13 archived JSON experiment logs
run_quick_verify.py    Seven standard-library verification suites (< 1 s)
```

## License

Code is released under the repository's [Apache License 2.0](../LICENSE). Third-party paper support files retain their respective notices and licensing terms.
