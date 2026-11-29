#!/bin/sh
set -eu
HERE=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
BASE=/tmp/emp-bench
for protocol in zk sh2pc; do
  clang++ -std=c++17 -O3 -march=armv8-a+simd+crypto+crc -pthread \
    -I"$BASE/install/include" -I/opt/homebrew/opt/openssl@3/include -I/opt/homebrew/opt/gmp/include \
    "$HERE/bench_emp_$protocol.cpp" -L"$BASE/install/lib" -L/opt/homebrew/opt/openssl@3/lib \
    -Wl,-rpath,"$BASE/install/lib" -lemp-tool -lssl -lcrypto \
    $(test "$protocol" != zk || printf '%s' '-lemp-zk') \
    -o "$BASE/bench_emp_$protocol" > "$BASE/harness-$protocol.log" 2>&1
done
