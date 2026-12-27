#!/usr/bin/env bash
# Compiles the MMVII library objects with the conda-forge clang (the compiler of the macOS CI) and forbids the
# functions the macOS SDK deprecates (sprintf...), to catch -Werror failures on Linux before the macOS CI.
#   tools/check_clang.sh [-v <clang version>] [<ninja target>]        e.g.  tools/check_clang.sh -v 19
# -v: the version printed by the step "Compiler" of the macOS CI job (default: latest on conda-forge).
# Needs conda. It uses its own environment, mmvii-clang (created on the first run, dependencies of environment.yml
# with clang instead of the conda compilers), so that the environment of your builds is left untouched.
# Builds in build/clang-check (git-ignored).
set -euo pipefail
VER=""
if [ "${1:-}" = "-v" ]; then VER="=$2"; shift 2; fi
TARGET=${1:-P2007_object}
SRC=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)   # the checkout this script belongs to
ENVN=mmvii-clang
B="$SRC/build/clang-check"
source "$(conda info --base)/etc/profile.d/conda.sh"

if ! conda env list | grep -q "^$ENVN "; then
  YML=$(mktemp)
  grep -vE '^\s*- (c-compiler|cxx-compiler)\s*$' "$SRC/environment.yml" | sed "s/^name: .*/name: $ENVN/" > "$YML"
  conda env create -q -f "$YML"
  rm -f "$YML"
  conda install -q -y -n $ENVN "clangxx$VER" llvm-openmp
  if [ "$(uname)" = Linux ]; then conda install -q -y -n $ENVN gxx_linux-64; fi   # libstdc++ and sysroot for clang
fi
set +u; conda activate $ENVN; set -u   # the activation scripts of conda use unset variables
echo "Compiler: $(clang++ --version | head -1)"

# deprecated by the macOS SDK (-Wdeprecated-declarations there), not by glibc: forbidden by a forced include
mkdir -p "$B"
cat > "$B/poison.h" <<'H'
#include <cstdio>
#include <cstring>
#include <cstdlib>
#pragma GCC poison sprintf vsprintf gets tmpnam
H
cmake -S "$SRC" -B "$B" -G Ninja -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_C_COMPILER=clang -DCMAKE_CXX_COMPILER=clang++ \
      -DCMAKE_CXX_FLAGS="-include $B/poison.h" > "$B/configure.log" 2>&1 || { tail -20 "$B/configure.log"; exit 1; }
ninja -C "$B" -k 0 "$TARGET"   # -k 0: every error in one run
