# Packaged synthesis baselines

Run commands below from the repository root in a POSIX shell. Synthesis is
optional and is not part of the lightweight verification. Python 3, a C++17
compiler, Git, and external mockturtle/ABC checkouts are needed for synthesis.

Packaged files:

| File | Purpose |
|---|---|
| `xag_resub_converged.cpp` | v7: resubstitution and MC cut rewriting until counts/depths stop changing (at most ten rounds) |
| `xag_resub_bench.cpp` | Historical single-round v4 resubstitution benchmark |
| `xag_resub_export.cpp` | Export resynthesized v4 SLPs |
| `xag_mc_bench.cpp` | Historical v3 XAG/MC rewriting control |
| `run_abc_final.py` | Historical NIST/v3 ABC `resyn2; dc2; resyn2; map -a` control |
| `xag_unit.genlib` | Unit gate-cost mapping library |
| `xag_mc.genlib` | Multiplicative-cost mapping library |

The reports retain their original list-of-records format. Each record binds its
driver and packaged dependencies with SHA-256. Mockturtle additionally binds the
run log and **uncompressed** input SLP bytes. NIST SLPs are external inputs whose
hashes are also recorded in `paper/baselines.json`.

## Mockturtle

The recorded run used commit `a3f817de4005ee6ae12b4dd1ffcf4a4f910691d7`,
Apple clang version 21.0.0, Apple M4 Pro, and macOS 26.5.1.
Prepare a separate working directory; the drivers use paths relative to it.
Set `NIST` to the `data/slp/sha` directory of a `usnistgov/Circuits` checkout.

```sh
REPO="$PWD"
NIST=/path/to/Circuits/data/slp/sha
WORK="$(mktemp -d)"
git clone --recursive https://github.com/lsils/mockturtle.git "$WORK/mockturtle"
git -C "$WORK/mockturtle" checkout a3f817de4005ee6ae12b4dd1ffcf4a4f910691d7
git -C "$WORK/mockturtle" submodule update --init --recursive
MT="$WORK/mockturtle"
mkdir -p "$WORK/circuits"
cp "$NIST/sha256-input512.slp" "$WORK/circuits/nist_fixed512.slp"
cp "$NIST/sha256-iv256+input512.slp" "$WORK/circuits/nist_var768.slp"
gzip -dc "$REPO"/circuits/track8_sha256/*v4-nextgen-a21776-*.slp.gz > "$WORK/circuits/v4_fixed512_a21776.slp"
gzip -dc "$REPO"/circuits/track8_sha256/*v4-nextgen-a22246-*.slp.gz > "$WORK/circuits/v4_var768_a22246.slp"
clang++ -std=c++17 -O3 -DNDEBUG \
  -I"$MT/include" -I"$MT/lib/kitty" -I"$MT/lib/parallel_hashmap" \
  -I"$MT/lib/lorina" -I"$MT/lib/fmt" -I"$MT/lib/bill" \
  -I"$MT/lib/percy" -I"$MT/lib/abcsat" -I"$MT/lib/abcesop" \
  -I"$MT/lib/nauty" -I"$MT/lib/json" \
  -DFMT_HEADER_ONLY "$REPO/src/baselines/xag_resub_converged.cpp" \
  -o "$WORK/xag_resub_converged"
(cd "$WORK" && ./xag_resub_converged > xag_resub_converged.log)
```

This produces `mockturtle_xag_resub_converged.json`,
`xag_resub_converged.log`, and four `converged_out/*.slp` exports in `$WORK`.
The exports are packaged with deterministic gzip headers in
`circuits/track8_sha256/resub_exports/`; `packaged_export` in the benchmark
report locates each archive, and `export_slp_sha256` binds its uncompressed bytes.
The historical `export_path` is retained to match the original run log. Before comparing results, check the staged
SLP SHA-256s against `reports/mockturtle_xag_resub_benchmark.json`.
The recorded four cases have identical AND/XOR counts and AND/gate depths in
rounds 1 and 2. This is a **metric fixed point**, not a structural network
identity test or proof of global optimality. Simulation compares 4,096 vectors
(seed `0x20261127`); it is not universal equivalence certification. Timings vary.

The other C++ drivers build with the same compiler command, substituting their
filename and executable name. `xag_resub_bench` uses the same four staged inputs;
`xag_resub_export` uses the two v4 inputs. `xag_mc_bench` instead needs
`circuits/v3_fixed512_a21899.slp` and `circuits/v3_var768_a22270.slp` alongside
NIST. The latter v3 input was removed from the current non-dominated portfolio;
recover it from the historical archive to reproduce that historical control.

## ABC

The historical report records ABC 1.01 results. Its exact source commit and BLIF
input digests were not recorded; driver/genlib hashes do not recover that missing
provenance. Install an ABC 1.01 `yosys-abc` executable on `PATH` (for example from
a matching Yosys installation). If building a supplied ABC checkout directly:

```sh
make -C /path/to/abc -j2
mkdir -p "$WORK/bin"
ln -s /path/to/abc/abc "$WORK/bin/yosys-abc"
export PATH="$WORK/bin:$PATH"
yosys-abc -c 'version'
```

The preserved driver expects `$HOME/abc-bench/{name}.blif` for
`nist_fixed512`, `nist_var768`, `v3_fixed512_a21899`, and
`v3_var768_a22270`, and writes `abc_benchmark_results.json` there.
Use the historical BLIF inputs if available. To construct equivalent BLIF inputs
from the four corresponding SLPs, stage their uncompressed files as
`$WORK/circuits/{name}.slp` (including both historical v3 inputs), then run:

```sh
export WORK
python3 -B - <<'PY'
import os
from pathlib import Path
out = Path.home() / 'abc-bench'
out.mkdir(exist_ok=True)
for name in ('nist_fixed512', 'nist_var768', 'v3_fixed512_a21899', 'v3_var768_a22270'):
    lines = [f'.model {name}']
    def expand(tokens):
        for token in tokens:
            if ':' not in token:
                yield token
            else:
                import re
                a, b = token.split(':')
                prefix, lo = re.fullmatch(r'(.*?)(\d+)', a).groups()
                hi = int(re.search(r'\d+$', b).group())
                yield from (prefix + str(i) for i in range(int(lo), hi + 1))
    active = False
    for line in (Path(os.environ['WORK']) / 'circuits' / (name + '.slp')).read_text().splitlines():
        words = line.split()
        if not words or words[0].startswith('#'): continue
        if words[0] in ('Inputs:', 'Outputs:'):
            lines.append(('.inputs ' if words[0] == 'Inputs:' else '.outputs ') + ' '.join(expand(words[1:])))
        elif line == 'begin SLP': active = True
        elif line.startswith('end '): active = False
        elif active:
            op, dst, *args = words
            table = {'AND': ['11 1'], 'XOR': ['01 1', '10 1'],
                     'XNOR': ['00 1', '11 1'], 'NOT': ['0 1']}[op]
            lines += ['.names ' + ' '.join(args + [dst]), *table]
    (out / (name + '.blif')).write_text('\n'.join(lines + ['.end', '']))
PY
cp src/baselines/xag_unit.genlib src/baselines/xag_mc.genlib "$HOME/abc-bench/"
python3 -B src/baselines/run_abc_final.py
```

The driver spells out the `resyn2` expansion and runs both libraries for each
input. ABC measurements concern NIST/v3, not v4. Do not overwrite archived
benchmark reports with a new run without recording its tool version and inputs.

## Lightweight audit

```sh
python3 -B paper/check_sources.py
```

This checks packaged hashes, all 14 deterministically regenerated CNFs, nine
UNSAT proof artifact hashes and verification records, five decoded SAT witnesses,
and the v7 ablation rows. It invokes no SAT solver or synthesis executable.
Existing paper snapshot checks remain enforced; stale `paper/evidence.json`
references must be refreshed after the outstanding proof work is complete.

## R3 converged-export certification

All four exports were regenerated at the pinned mockturtle commit on Apple M2 Pro
with Apple clang 17.0.0. Their uncompressed hashes are identical to the historical
benchmark; the original timings remain unchanged. The fresh run is separately
recorded in `reports/mockturtle_xag_resub_regenerated.json`.

From the package root, build the independent verifier with zlib support:

```sh
WORK=/tmp/ccm-work
mkdir -p "$WORK"
TMPDIR="$WORK" clang++ -O3 -std=c++17 src/independent_bdd_verifier.cpp -lz \
  -o "$WORK/independent_bdd_verifier"
"$WORK/independent_bdd_verifier" \
  --via circuits/track8_sha256/sha256-input512-ripple-v4-nextgen-a21776-ad1604-g111208-gd5104-xx89338-22220.slp.gz \
  --json "$WORK/cpp_fixed.json" \
  circuits/track8_sha256/resub_exports/v4_fixed512_a21776_converged.slp.gz
"$WORK/independent_bdd_verifier" --json "$WORK/cpp_variable.json" \
  circuits/track8_sha256/resub_exports/v4_var768_a22246_converged.slp.gz
```

`--via` checks the export against the original using exact affine normalization
and ROBDD-proved substitutions, then proves the original against the built-in
SHA-256 reference. Simulation only proposes substitutions; every accepted
substitution needs exact ROBDD equality. Unproved proposals remain unused. Both
links check all 256 outputs. This is a transitive universal proof. The direct
Fixed-IV export/reference attempt exceeded the ROBDD node limit and was
inconclusive. Variable-IV needs no intermediate circuit. The verifier's built-in
self-tests run before either mode. `src/independent_bdd_verifier_v72.cpp` preserves
the exact historical verifier bound by the two-machine reports.

The packaged certification reports add `input_slp_sha256` (decompressed input),
`verifier_cpp_sha256` (source bytes), and, for Fixed-IV,
`via_input_slp_sha256` (decompressed intermediate) to the raw verifier output.
Build/run commands and hardware/compiler versions are recorded without private
paths or hostnames. `paper/check_sources.py` requires those bindings, both report
hashes, and all four packaged export hashes; `verify_all_records.py` independently
parses, recounts, and vector-checks the exports in addition to the headline corpus.
