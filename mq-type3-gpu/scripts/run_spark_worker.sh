#!/usr/bin/env bash
set -euo pipefail
export PATH=/usr/local/cuda/bin:$PATH
# Raullen Chai (MachineFi Labs), raullen@machinefi.com
ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
mkdir -p "$ROOT/work"
cd "$ROOT/work"
if [ ! -f challenge-3-39-0.txt ]; then
    python3 -c 'import bz2, pathlib, sys; pathlib.Path("challenge-3-39-0.txt").write_bytes(bz2.decompress(pathlib.Path(sys.argv[1]).read_bytes()))' "$ROOT/data/challenge-3-39-0.bz2"
fi

# Usage: ./run_spark_worker.sh <start_guess> <step> <end_guess>
# e.g. spark1: ./run_spark_worker.sh 0 1 14
#      spark2: ./run_spark_worker.sh 30 -1 16
START=$1
STEP=$2
END=$3

g=$START
while true; do
    if [ -f SOLUTION_FOUND.txt ]; then
        echo "[$(date)] SOLUTION_FOUND.txt exists, stopping."
        exit 0
    fi
    BIN="S_g${g}.bin"
    CKPT="ckpt_g${g}.bin"
    DONE_FLAG="done_g${g}.flag"
    if [ ! -f "$DONE_FLAG" ]; then
        echo "========================================================"
        echo "[$(date)] Starting challenge-3-39-0 guess x_38 = $g (m_L=384, b=192)"
        echo "========================================================"
        "$ROOT/build/mq_gf31_int8_v4" bw1 challenge-3-39-0.txt 7 384 "$g" "$BIN" "$CKPT"
        echo "[$(date)] BW1 finished for guess $g; running GPU Tiled BW2 + Verified BW3..."
        "$ROOT/build/bw2_gf31_gpu_tiled" "$BIN" challenge-3-39-0.txt "$g" | tee "bw2_g${g}.log"
        if grep -q "VERIFIED SOLUTION (78/78" "bw2_g${g}.log"; then
            cp "bw2_g${g}.log" SOLUTION_FOUND.txt
            echo "[$(date)] *** WORLD RECORD SOLUTION FOUND AT x_38 = $g! ***"
            exit 0
        fi
        # Clean up generated sequence and checkpoint after a rejected guess
        rm -f "$BIN" "$CKPT"
        touch "$DONE_FLAG"
        echo "[$(date)] Guess $g cleanly rejected & cleaned up."
    fi
    if [ "$g" -eq "$END" ]; then
        echo "[$(date)] Finished assigned range $START..$END."
        break
    fi
    g=$((g + STEP))
done
