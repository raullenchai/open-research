#!/usr/bin/env python3
"""
Merge multi-machine / multi-shard Stage 1 relation JSONL files for BN80 STNFS
and optionally launch Stages 2-4 (Filter/UP-SGE -> Block Wiedemann -> Phase-B Descent).
"""

import argparse
import glob
import json
import os
import subprocess
import sys
import time


def main():
    parser = argparse.ArgumentParser(description="Merge Stage 1 STNFS relation shards")
    parser.add_argument("inputs", nargs="+", help="Input JSONL shard files or glob patterns")
    parser.add_argument("--out", required=True, help="Output merged JSONL file path")
    parser.add_argument("--run-stages24", action="store_true",
                        help="Immediately invoke ./build/bn80_stnfs on the merged relations")
    parser.add_argument("--preset", default=None, help="Preset name for Stages 2-4")
    parser.add_argument("--u", type=int, default=None, help="Seed u for Stages 2-4")
    parser.add_argument("--threads", type=int, default=0, help="Thread count for Stages 2-4")
    args = parser.parse_args()

    t0 = time.time()
    files = []
    for pat in args.inputs:
        expanded = sorted(glob.glob(pat))
        if expanded:
            files.extend(expanded)
        elif os.path.exists(pat):
            files.append(pat)
        else:
            print(f"[WARN] No match for input: {pat}", file=sys.stderr)

    if not files:
        print("[ERROR] No shard files found!", file=sys.stderr)
        sys.exit(1)

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    seen = set()
    total_lines = 0
    unique_lines = 0

    with open(args.out, "w", encoding="utf-8") as fout:
        for fp in files:
            with open(fp, "r", encoding="utf-8") as fin:
                for line in fin:
                    line = line.strip()
                    if not line:
                        continue
                    total_lines += 1
                    try:
                        obj = json.loads(line)
                        key = (tuple(obj["a0"]), tuple(obj["a1"]))
                    except Exception:
                        continue
                    if key not in seen:
                        seen.add(key)
                        fout.write(line + "\n")
                        unique_lines += 1

    print(
        f"[merge_shards] Merged {len(files)} shard(s): {total_lines:,} raw lines -> "
        f"{unique_lines:,} coordinate-unique relations in {time.time() - t0:.2f}s -> {args.out}"
    )
    print("  (Note: full O(1) Q_HASH unit + C_12 deduplication runs automatically in Stage 2.)")

    if args.run_stages24:
        cmd = ["./build/bn80_stnfs", "--rels-in", args.out]
        if args.preset:
            cmd += ["--preset", args.preset]
        if args.u is not None:
            cmd += ["--u", str(args.u)]
        if args.threads > 0:
            cmd += ["--threads", str(args.threads)]
        print(f"[merge_shards] Launching Stages 2-4: {' '.join(cmd)}")
        rc = subprocess.call(cmd)
        sys.exit(rc)


if __name__ == "__main__":
    main()
