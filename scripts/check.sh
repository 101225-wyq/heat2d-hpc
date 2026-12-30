#!/usr/bin/env bash
# Offline serial checks for WSL Ubuntu. Keep instrumentation out of Release builds.
set -euo pipefail
cd -- "$(dirname -- "$0")/.."

# Keep Debug checks at -Og. With ASan/UBSan and -O1 GCC 13 warns in
# optional::emplace's inlined vector destructor even on a disengaged optional.
flags="-Wall -Wextra -Wpedantic -Werror -Og -g -fno-omit-frame-pointer"
flags+=" -fsanitize=address,undefined -fno-sanitize-recover=all"
cmake -S . -B build-quality -G Ninja \
    -DCMAKE_BUILD_TYPE=Debug -DCMAKE_CXX_COMPILER=g++ \
    -DCMAKE_CXX_FLAGS_DEBUG="$flags" \
    -DBUILD_TESTING=ON -DHEAT2D_COUNTERS=OFF -DHEAT2D_MPI=OFF -DHEAT2D_OPENMP=OFF
cmake --build build-quality --parallel 2
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 \
UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1 \
    ctest --test-dir build-quality --output-on-failure --no-tests=error -j 1
