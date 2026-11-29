# SHA-256 QuickSilver and Half-Gates benchmark

Run from the `crypto_circuit_minimization/` root on macOS Apple Silicon with
Homebrew CMake, OpenSSL 3 and GMP already installed, plus Apple clang and Python 3.
All third-party checkouts, exported circuits, binaries, logs, and per-session OT
state stay in `/tmp/emp-bench`. No protocol source patches are required.

```sh
sh src/baselines/zk_gc_bench/build_emp.sh
python3 src/baselines/zk_gc_bench/prepare.py
sh src/baselines/zk_gc_bench/build_harness.sh
python3 src/baselines/zk_gc_bench/run.py
python3 src/baselines/zk_gc_bench/audit_report.py
```

The runner writes `reports/zk_gc_benchmark.json` incrementally and sets its
`status` to `PASS` only when the full campaign completes. It prints every run
and a final table. Exact upstream commits are in `build_emp.sh` and the report.
Older compatible releases are intentional: current EMP 1.0 replaced the requested
`setup_zk_bool`/`BristolFormat` interfaces. Upstream ARM crypto flags are retained.
`CMAKE_POLICY_VERSION_MINIMUM=3.5` allows these older projects under CMake 4;
`CMAKE_INSTALL_NAME_DIR` fixes their macOS shared-library lookup. The upstream
build includes its test binaries, but the benchmark validation is separate.

The Bristol source is the pinned emp-tool
`emp-tool/circuits/files/bristol_fashion/sha256.txt`: 135,073 gates and 22,573 ANDs.
The requested Leuven URL returned HTTP 404 during preparation, so the explicitly
allowed bundled source was used. NIST inputs come from the pinned official
usnistgov/Circuits repository, `data/slp/sha/`. Source, exports, and vector-file
SHA-256 hashes are recorded. Third-party circuits are not copied into this repo.

## Bit conventions and verification

These are **compression circuits**, not arbitrary-length message hash circuits.
Words are parsed from message bytes big-endian. Within each 32-bit wire word,
bits are least-significant first.

* NIST and v4 variable-IV inputs: eight IV words in standard order, then sixteen
  message words in standard order. Outputs: eight digest words in standard order.
* NIST and v4 fixed-IV inputs: sixteen message words in standard order. The output
  declaration lists canonical digest bit indices `[96,64,160,161]` first, then all
  remaining indices in ascending order. Canonical indices are word-major, LSB-first.
* Bristol variable-IV inputs: sixteen message words in **reverse word order**,
  then eight IV words in **reverse word order**. Digest words are also reversed.
  Bits within every word remain LSB-first.

`src/export_bristol.py SOURCE.slp[.gz] DEST.fashion` uses the existing strict,
standard-library-only SLP parser. All four NIST/v4 SLPs use the same polarity
lowering: each wire is a base wire plus a complement bit; NOT toggles the bit,
XOR/XNOR propagate it, and AND materializes cached complements of its inputs.
AND counts are asserted unchanged. Constants share a zero wire made by XOR(x,x).
The bundled Bristol baseline is already Bristol and is retained unchanged.

The pinned `emp-tool/circuits/circuit_file.h` `BristolFormat` parser treats every
unary gate as NOT, so EQW is unsupported. If outputs are not already the final
contiguous wires, negative outputs use one INV and positive outputs use up to
two (the first is cached). Final output slots may duplicate an internal inversion
when an alias needs a separate slot. `--naive` reproduces the old lowering;
`prepare.py` records both gate tallies in the manifest and report. Polarity
propagation can increase INV counts when a complement spreads through XORs to
many distinct AND inputs; it is exact, but is not a global minimum-cost polarity
assignment. INV has no cryptographic gate communication cost, but has CPU cost.

Run `python3 src/baselines/zk_gc_bench/test_export.py` for exhaustive three-input
checks of generated circuits, constants, aliases, fanout and output order.

`prepare.py` evaluates every export with an independent Python Bristol evaluator
and also checks the original SLP. Each circuit gets 32 deterministic vectors:
16 padded one-block messages checked against `hashlib.sha256` and 16 arbitrary
blocks (and arbitrary IVs for variable-IV) checked against the independent FIPS
compression implementation in `src/sha256_verify.py`. A fixed-IV compression of
an arbitrary block is not itself `hashlib.sha256(block)` because that adds padding.
Tests provide evidence, not exhaustive formal equivalence.

EMP's `BristolFormat` and `BristolFashion` use different headers. Preparation emits
both: `.fashion` is standard Bristol Fashion; `.txt` changes only the header to
`input_count 0 output_count` for `BristolFormat`. The gate list is unchanged.
Every C++ process runs all 32 vectors through plaintext `BristolFormat::compute`
before timing; expected outputs come from the independently checked vector file.
All loaded gate/wire counts and AND/XOR/INV tallies are recorded per party/run.

## Timing and security statement

Two independent local processes communicate over TCP loopback. Each configuration
has one warmup and five timed sessions. Within each N, circuit/protocol order is
shuffled with a fixed seed each round. All five circuits run at N=1,64,256 in
both protocols, unconditionally: 180 sessions (30 warmup and 150 timed).
Each session gets a new scratch directory, so Ferret preprocessing is never reused.

Timing uses `steady_clock` after connection and a synchronization barrier, before
protocol setup. It includes fresh setup/OT, private-input delivery, N independent
compressions, all 256 PUBLIC digest-bit checks per compression, protocol
finalization, flushing, and a final completion barrier. Parsing, plaintext checks,
process launch, and connection establishment are excluded. `setup_ms` is also
recorded as a diagnostic; `wall_ms` is the primary end-to-end protocol measurement.
N repeats independent evaluations, cycling through the 32 vectors in one protocol
session; it does not hash a message of N blocks.

ZK calls `setup_zk_bool<BoolIO<NetIO>>`, with all input bits owned by the prover,
and checks `finalize_zk_bool` for cheating. This is the upstream Boolean
QuickSilver implementation with Ferret preprocessing. GC calls
`setup_semi_honest`, whose upstream implementation instantiates `HalfGateGen` /
`HalfGateEva`; the first half of input bits belong to the garbler, the second
half to the evaluator, exercising both direct labels and OT. Digests are revealed
to both parties and checked bit-for-bit. These are different security models:
malicious-prover Boolean ZK versus semi-honest 2PC. Compare circuits within each
protocol; do not interpret their timings as equal-security substitutes.

Bytes are exact `NetIO.counter` deltas per party, including protocol setup and
finalization. They measure application payload, not TCP/IP headers or packet
retransmissions. Upstream `NetIO.sync()` directly sends one byte per party outside
that counter: the two timing barriers add two uncounted bytes per party. They are
explicitly excluded from the reported counter metric. ZK reads the underlying
NetIO counter rather than BoolIO's bit-level counter.

The report contains all raw runs, medians, sample standard deviations (n-1),
min/max, source hashes, and signed percent changes `100*(v4/baseline-1)` against
Bristol and NIST (NIST only for fixed-IV). No outliers are removed. Single-host
loopback results include scheduler and shared-CPU effects; five samples do not
establish statistical significance for small differences. CPU/OS/compiler metadata
exclude hostnames and private absolute paths. The benchmark does not claim WAN
performance or full application/process startup latency.

The final audit independently rechecks hashes, loaded gate counts, sample coverage,
medians and sample standard deviations, and verifies tracked upstream sources are
unmodified. It attaches compiler/build provenance and requires exact coverage of all 180
sessions, including the warmup flags.
