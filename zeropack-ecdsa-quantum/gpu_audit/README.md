# Reproducing the ZeroPack GPU audit

The three T4 streams start at ECDSA.Fail submission #708, commit `d7aa3103ae0c207993585f336cbc5b44fb3623ac`. Preparation builds the baseline, applies the ZeroPack circuit changes, then derives the omitted-CZ control. Each serialized circuit must match its pinned SHA-256 before sampling. [Build pins](assets/pins.json)

## Command-line replay

Use a CUDA-capable NVIDIA GPU, NVCC, Git, Cargo, Python 3.12+, NumPy and PyTorch. Install Python package `zstandard` or the `zstd` command. The optional `coincurve` package accelerates input generation. Run from this directory with a fresh work directory.

```sh
git clone https://github.com/eigenlayer/ecdsafail.git ecdsafail
python3 -BO run_gpu_panel.py prepare --upstream ecdsafail --work runtime_work
python3 -BO run_gpu_panel.py cross-check --work runtime_work --backend cuda
python3 -BO run_gpu_panel.py sweep --work runtime_work --backend cuda --target-shots 10000000 --batch-shots 262144 --workers 8 --max-minutes 90
python3 -BO gpu_shor_statevector.py --device cuda --max-qubits 24 --max-minutes 30
python3 -BO run_gpu_panel.py finalize
```

The cross-check compares seed zero against the independently built Rust evaluator on 9,024 shots, including wire cleanup, per-shot masks and the exact Toffoli numerator. The 10M replay then uses seeds 1–39 per stream. Its first 38 batches have 262,144 shots each and its final batch has 38,528. If the time budget expires, retain the work directory and partial panel JSON together to resume. Check the actual shot counts and completion status in the output. Wall times and the resulting JSON hash vary by run.

The CLI writes new results beside the archived results, with the final export named `reproduced_gpu_results.json`. For Colab select a GPU runtime and run the six-cell notebook in order. The notebook clones the public suite and upstream benchmark, checks seed zero, runs both experiments and downloads a fresh export. [ZeroPack GPU notebook](ZeroPack_GPU_Suite.ipynb)

## Offline integration tests

```sh
python3 -BO tests/test_gpu_suite_local.py
```

The 21 tests require a local C++17 compiler, NumPy, PyTorch and zstd support. They cover bit-sliced gate semantics, measurement masks, seed scheduling, checkpoint recovery, Fourier transforms and toy-curve statevectors. The paper's DGX results are reported aggregates. The supplied GPU build assets reproduce the three T4 streams.
