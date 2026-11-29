# Fukuoka MQ Challenge Type III: n=39 solved

**Raullen Chai, Xinxin Fan (MachineFi Labs)** · **Email: {raullen, xinxin}@machinefi.com** · **Public Repo:** [`raullenchai/open-research/mq-type3-gpu`](https://github.com/raullenchai/open-research/tree/main/mq-type3-gpu)

A verified solution to **challenge-3-39-0**, with **39 variables and 78 quadratic equations over GF(31)**, advances the Type III record from n=38 to n=39, subject to official leaderboard confirmation. Eight of the 31 hybrid guesses were evaluated across a heterogeneous GPU cluster in approximately **96 hours (4.0 days), 2026-11-24–2026-11-28**. The winning guess, **x_38=18**, ran on one NVIDIA L40S. Submitted to the Fukuoka MQ Challenge on **2026-11-28 PST / 2026-11-29 JST**; official leaderboard confirmation is pending.

The previous record was n=38, m=76, by Chou, Niederhagen, and Bo-Yin Yang, dated 2020-08-03: 23.34 days (560.2 hours, rounded) on two AMD EPYC 7742 processors. See the [official challenge news](https://www.mqchallenge.org/news.html) for the historical announcement. Runtime comparisons involve different instances and hardware.

## Verify in one command

From this research directory, with Python 3 and no third-party dependencies:

```sh
python3 scripts/verify_solution.py
```

Expected: `PASS: challenge-3-39-0 — 78/78 equations == 0 mod 31`.
The verifier reads the bundled compressed challenge directly, validates its metadata and coefficient dimensions, and evaluates every original equation using integer arithmetic. It also works from any working directory when invoked by its absolute path.

## Verified solution

Coordinates are ordered **x_0 through x_38**:

```text
[29, 16, 14, 28, 3, 25, 21, 3, 25, 28, 2, 11, 15,
 16, 23, 12, 19, 26, 12, 24, 11, 26, 20, 13, 22, 2,
 20, 18, 21, 8, 3, 14, 3, 6, 14, 2, 27, 0, 18]
```

## Architecture

1. **Hybrid XL:** fix x_38 to each value in GF(31), yielding n_eff=38 and m=78 at D=7. The linearization has N=45,379,620 monomials and affine Hilbert surplus −658,008. The verified root certifies rank(B_18) ≤ N−1; no full-scale equality or full-rank certificate was obtained.
2. **F5 pruning and square compression:** reduce 78·binom(43,5) = 75,082,644 unpruned Macaulay rows to R_F5=54,453,321 (1.200×N). Fold R_extra=9,073,701 rows into a square operator using a race-free, four-target, warp-coalesced gather. The campaign reports zero rank loss in 200/200 small-degree tests. This and the verified n=39 solution support the heuristic compression A_a=C D_rho B_a empirically; they are not a general rank-preservation theorem or full-scale rank tests.
3. **BW1, `src/mq_gf31_int8_v4.cu`:** one-pass m=80 padded INT8 Tensor Core matrix-free SpMM (`mma.sync.aligned.m16n8k32.s8`), 10 warps / 320 threads per block, 19,464 bytes (approximately 19.5 decimal KB) union shared memory, and stride-9 padding to reduce bank conflicts relative to stride 8 (complete elimination is unmeasured). Asymmetric Block Wiedemann uses b=192, m_L=384, M=576, and L=354,546. Five-bit packing places each block row in a 128-byte cache line. The two packed buffers occupy 13.940 GB (13.94 GB rounded); total explicit kernel allocations are approximately 14.004 GB before CUDA runtime overhead. L+1 samples plus the 16-byte header occupy exactly 26,140,041,232 bytes (26.14 GB).
4. **BW2/BW3, `src/bw2_gf31_gpu_tiled.cu`:** out-of-core two-dimensional tiled GPU Half-GCD (PM-Basis) over GF(31)[z], zero-copy prefix recursion, structured H=[S_top; I_m_L], and final column slice P2·P1[:,0:n_R]. Observed host working sets fall from approximately 220 GB to 104–118 GB. At the top-level residual, S_top (192·384·L), P1 (576²·p), P1_left (576·192·p), and G (576·384·L/2) coexist: 65,349,918,720 + 442,368·p bytes, approximately 117.6 GB at p≈118,000 before allocator/trim transients. Persistent cuBLAS buffers serve small-degree products; large products use VRAM-aware tiling. An OpenMP Barrett-mod31 RREF region using min(8, omp_get_max_threads()) threads per base-step call takes 0.399 ms/call, or 2.36 minutes for all base steps on Xeon. BW3 checks 39 projected coordinates of Aw, normalizes by the constant coordinate, and tests all 78 original equations. Its first_nz guard is redundant after the search for the highest nonzero coefficient.

## Algebraic model and campaign caveats

The formal semi-regular Hilbert series after one specialization is (1−z²)^78/(1−z)^39, with coefficients through degree 7: 1, 39, 702, 7618, 54093, 248235, 594776, −658008. It predicts a degree; it does not prove the rank of this input.

| n | m | k | Degree-7 coefficient | Predicted D | N | Guesses |
|---:|---:|---:|---:|---:|---:|---:|
| 39 | 78 | 0 | +247,456 | 8 | 314,457,495 | 1 |
| 39 | 78 | 1 | −658,008 | 7 | 45,379,620 | 31 |
| 39 | 78 | 2 | −1,252,784 | 7 | 38,320,568 | 961 |
| 40 | 80 | 1 | −365,560 | 7 | 53,524,680 | 31 |

The k=2 choice does not reach D=6. The n=40 row is a scaling projection (1.18× larger N), not a completed solve. Useful BW1 work is approximately 2^61.2 GF(31) MACs per guess or 2^65.2 over an expected 16 guesses under a uniformly positioned winning-specialization model. This strongly overdetermined Type III system is a hardware calibration point, not a direct security estimate for UOV or MAYO.

The released CUDA files are unchanged campaign snapshots. The checkpoint interval is 5000 iterations, not a multiple of the 64-sample batch (`S_BATCH` in the source). Mid-batch crashes followed by recovery can omit up to 63 unflushed samples; checkpoint writes are non-atomic and not bound to the input. The winning x_38=18 run completed cleanly without mid-run checkpoint recovery. Hardening requires flushing and durably synchronizing the sequence batch before an atomic, input-bound checkpoint commit.

Small-degree FP64 cuBLAS integer products are exact under the stated accumulator bounds. Large-degree cuFFT products require inverse-transform error below 1/2; the campaign uses `llround` without an online fractional-part guard. Such a guard is recommended, but cannot alone certify negative results. Independent original-equation verification certifies the published positive solution.

## Measured hardware benchmarks

We measured all devices at N=45,379,620, D=7, b=192, m_L=384. The synthetic benchmark uses four timed iterations after one warmup. Effective T-MAC/s = N·780·192/(10^12·t_step); useful non-pivot work is R_F5·702·192≈7.34×10^12 MACs/step, while T·80·704·192≈1.04×10^13 MACs/step is an upper bound on padded MMA work. The `warp_active_m` guard skips equation tiles beyond keep(u), so the executed padded count is 704·192·∑_u 16⌈keep(u)/16⌉ MACs/step. Components and totals are rounded independently.

| GPU / environment | Memory | SMs | SpMM (s) | Fold4 (s) | Step (s) | Effective T-MAC/s |
|---|---:|---:|---:|---:|---:|---:|
| RTX PRO 6000 Blackwell / Colab G4 | 96 GB | 188 | 0.0933 | 0.0221 | 0.1155 | 58.86 |
| B200 / Modal | 192 GB | 148 | 0.1096 | 0.0156 | 0.1252 | 54.27 |
| H100 / Modal | 80 GB | 132 | 0.1196 | 0.0160 | 0.1356 | 50.11 |
| L40S / Modal | 48 GB | 142 | 0.1093 | 0.0518 | 0.1611 | 42.17 |
| DGX Spark / GB10 | 128 GiB unified (~121 GiB available to user space) | 48 | 0.3751 | 0.1556 | 0.5307 | 12.81 |
| L4 / Colab | 24 GB | 58 | 0.4342 | 0.1428 | 0.5771 | 11.78 |

| GPU | BW1 (hours) | BW2 (hours) | Measurement scope |
|---|---:|---:|---|
| RTX PRO 6000 Blackwell | 11.24–11.28 | 3.91–4.05 | Full runs; 15.15–15.33 hours/guess for BW1+BW2 |
| B200 | 12.3 | — | BW1 step-extrapolated |
| H100 | 13.4 | — | BW1 step-extrapolated |
| L40S | 16.65–17.18 | 6.68–6.71 | Full BW1; BW2 after large-tile threshold fix |
| DGX Spark | 54.03–54.55 | 16.44–16.50 | Full runs; zero OOM in ~121 GiB available to user space |
| L4 | — | — | Per-step benchmark only |

RTX PRO 6000 full BW1 runs (11.24–11.28 h) were slightly faster than the four-iteration synthetic benchmark projection (11.37 h), due to real-instance sparsity and lower per-step variance across long runs. B200 (12.3 h) and H100 (13.4 h) BW1 times are step-extrapolated, not full-run measurements.

Fold4 logical-traffic rates reach 78–88% of nominal memory bandwidth on the GDDR6/GDDR7/LPDDR devices (L40S, L4, DGX Spark, RTX PRO 6000), consistent with bandwidth-bound behavior. H100 and B200 have nearly identical Fold4 times (0.0160 s vs 0.0156 s), at ~28–65% of peak HBM bandwidth, indicating launch/TLB/random-gather overhead rather than pure HBM bandwidth saturation. These rates are not measured DRAM counters; caching can reduce physical traffic.

The SpMM range of 15.5–18.0 SM·s covers the five workstation/datacenter GPUs (RTX PRO 6000, B200, H100, L40S, DGX Spark). The power-limited 72 W NVIDIA L4 (58 SMs) measures 58 × 0.4342 = 25.2 SM·s.

L40S BW2 previously took 8.10–8.23 hours. The updated free-VRAM threshold is >38 GiB, selecting tiles 96/64/48/32 according to transform size. At n_fft=524,288, TILE=32 allocates approximately 20 GiB for the real plus four complex buffers, before cuFFT workspaces and byte staging, superseding the stale `< 12 GB` source comments. The winning L40S run used approximately 16.95 hours BW1, 6.71 hours BW2 (**24,169.18 seconds refers to BW2 alone**), and 124.11 seconds BW3, with generator #0 and delta=236,352.

### Cloud cost per guess

At the Modal GPU rates used for this campaign:

| GPU | GPU rate | BW1 cost per guess | Basis |
|---|---:|---:|---|
| B200 | $6.25/hr | $76.9 | 12.3-hour step-extrapolated BW1 |
| H100 | $3.95/hr | $52.9 | 13.4-hour step-extrapolated BW1 |
| L40S | $1.95/hr | ~$31.0 | BW1 step benchmark |
| L40S | $1.95/hr | $32.5–$33.5 | 16.65–17.18-hour full BW1 runs |
| DGX Spark | $0 marginal cloud cost | $0 cloud cost | Local workstation |

**L40S offers the lowest BW1 cost per guess among the tested Modal GPUs.** Relative to its ~$31.0 benchmark cost, H100 costs approximately 71% more and B200 approximately 148% more. These are GPU charges for BW1; BW2 and other cloud resources are additional. The local Spark incurs no cloud charge; hardware and electricity costs are separate.

The 2020 n=38, m=76 full solve took 560.2 hours on two EPYC 7742 CPUs. The larger n=39, m=78 instance took 11.24–11.28 hours BW1 and 15.15–15.33 hours BW1+BW2 **per k=1 guess** on one RTX PRO 6000 Blackwell. Different problem sizes and full-search versus single-guess scopes prevent interpreting these figures as a controlled speedup.

## Reproduce on a CUDA host

Requirements: an NVIDIA GPU supporting the source's INT8 MMA instruction, a compatible CUDA toolkit with `nvcc`, cuBLAS and cuFFT, a C++ compiler with OpenMP, and Python 3. The Modal launchers specify CUDA 12.8.0. BW2 requires substantial **host RAM** (observed working set 104–118 GB, with allocator/trim transients additional) in addition to GPU memory. Allow storage for the 26.14 GB sequence, checkpoint, and working files.

From this directory on the target GPU machine:

```sh
mkdir -p build work
python3 -c 'import bz2,pathlib; pathlib.Path("work/challenge-3-39-0.txt").write_bytes(bz2.decompress(pathlib.Path("data/challenge-3-39-0.bz2").read_bytes()))'
nvcc -O3 -arch=native --use_fast_math src/mq_gf31_int8_v4.cu -o build/mq_gf31_int8_v4
nvcc -O3 -arch=native -Xcompiler "-O3 -march=native -fopenmp" src/bw2_gf31_gpu_tiled.cu -lcufft -lcublas -o build/bw2_gf31_gpu_tiled
export OMP_NUM_THREADS=8
build/mq_gf31_int8_v4 bw1 work/challenge-3-39-0.txt 7 384 18 work/S_g18.bin work/ckpt_g18.bin
build/bw2_gf31_gpu_tiled work/S_g18.bin work/challenge-3-39-0.txt 18
python3 scripts/verify_solution.py
```

BW1 arguments after `bw1` are input, degree, left block size, fixed value, sequence path, and checkpoint path. BW2 takes the sequence, original input, and fixed value; it also performs BW3. Check for `VERIFIED SOLUTION (78/78` in its output: a successful process exit alone does not certify a solution. The standalone verifier checks the published vector independently.

For the built-in SpMM/Fold4 microbenchmark, run `build/mq_gf31_int8_v4` without arguments. It uses a synthetic benchmark system at the stated dimensions; it does not solve the official instance. On Spark, after compiling, `bash scripts/run_spark_worker.sh 18 1 18` runs the winning guess. Runtime outputs are generated under `work/` and are not publication artifacts.

For Modal, install and authenticate its CLI separately, then explicitly launch:

```sh
modal run scripts/modal_worker.py --guess 18
modal run scripts/modal_bench.py
```

These commands provision paid GPU resources; the benchmark launches L40S, H100, and B200 jobs. Both Python launchers resolve local files via `Path(__file__).resolve().parent.parent`. The worker decompresses the bundled input inside its container. Its persistent volume can skip completed guesses; use a fresh volume name in the script for a fresh campaign. Rejected sequences are deleted by the workers after BW2; preserve them separately if required for a rerun.

## Verification evidence and paper

Toy n=10: BW1 3.48 ms, BW2 0.620 s, BW3 0.12 ms, 20/20 equations zero. Toy n=20 (k=1, x_19=22): BW1 88.77 ms, BW2 33.949 s, BW3 0.78 ms, 40/40 equations zero, delta=221; x_19=21 was rejected.

The full campaign evaluated x_38 in {0,13,14,15,16,17,18,30}. This set resulted from parallel cluster scheduling across non-overlapping worker ranges (`0`, `13..18`, `30`). All seven rejected guesses reached delta=236,352=floor(45,379,620/192); the winning run also has that delta. No valid root was recovered for any of the seven rejected guesses. **Delta alone does not certify full rank or exclude silent numerical/projection failures**: original-equation verification is decisive for positive solutions.

- [Paper (PDF)](paper/paper.pdf) and [LaTeX source](paper/paper.tex).
- [Solution record](artifacts/SOLUTION_challenge-3-39-0.txt), [submission record](artifacts/SUBMISSION_mqchallenge_type3_n39.md), and [campaign ledger](artifacts/ledger.md).
- [SHA-256 manifest](artifacts/SHA256SUMS) records the publication files.

Check file integrity from this directory:

```sh
shasum -a 256 -c artifacts/SHA256SUMS
```

Rebuild the paper with:

```sh
/opt/homebrew/bin/tectonic --outdir paper paper/paper.tex
```

For an offline build, add `--bundle /private/tmp/marqua-tex-bundle` when that TeX bundle is available.
