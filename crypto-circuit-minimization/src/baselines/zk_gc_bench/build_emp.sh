#!/bin/sh
# Pinned upstream sources; all third-party artifacts stay in scratch.
set -eu
BASE=/tmp/emp-bench
mkdir -p "$BASE/circuits"
for pair in \
 emp-tool:636b07de93027901705d4d7c2a263add882c2ce6 \
 emp-ot:d5f4fc89433c1e391de16c209bcca1a08755507b \
 emp-zk:d16142e5945c9d7c7e7a1bea9a6cc5252a891dd7 \
 emp-sh2pc:ddb557b00cd27efe2864b0adc9e85bc1dc78c1c0; do
 repo=${pair%%:*}; commit=${pair#*:}
 if [ ! -d "$BASE/$repo/.git" ]; then git clone "https://github.com/emp-toolkit/$repo.git" "$BASE/$repo"; fi
 git -C "$BASE/$repo" checkout "$commit"
 short=${repo#emp-}
 cmake -S "$BASE/$repo" -B "$BASE/build-$short" \
   -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER=clang++ \
   -DCMAKE_INSTALL_PREFIX="$BASE/install" \
   -DCMAKE_INSTALL_NAME_DIR="$BASE/install/lib" \
   -DCMAKE_PREFIX_PATH="$BASE/install;/opt/homebrew/opt/gmp" \
   -DOPENSSL_ROOT_DIR=/opt/homebrew/opt/openssl@3 \
   -DCMAKE_POLICY_VERSION_MINIMUM=3.5 > "$BASE/build-$short.log" 2>&1
 cmake --build "$BASE/build-$short" -j4 >> "$BASE/build-$short.log" 2>&1
 cmake --install "$BASE/build-$short" >> "$BASE/build-$short.log" 2>&1
done
if [ ! -d "$BASE/nist/.git" ]; then git clone https://github.com/usnistgov/Circuits.git "$BASE/nist"; fi
git -C "$BASE/nist" checkout 12030e3187853d670158608d986568416b425307
