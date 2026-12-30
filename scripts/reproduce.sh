#!/usr/bin/env bash
# Fresh local build + live numerical checks + offline analysis of recorded timings.
set -euo pipefail
cd "$(dirname "$0")/.."
py=${PYTHON:-python3}
simd=${SIMD:-OFF}
case "$simd" in ON|OFF) ;; *) echo 'SIMD must be ON or OFF' >&2; exit 2;; esac
"$py" -c 'import sys, numpy, matplotlib; print(sys.version.split()[0], numpy.__version__, matplotlib.__version__); sys.exit(sys.version_info < (3,10))'
b=$(mktemp -d build-replay.XXXXXX)
echo "Output $b"
cmake -S . -B "$b" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_OPENMP=ON -DHEAT2D_MPI=ON -DHEAT2D_SIMD="$simd" \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror'
cmake --build "$b" -j "${JOBS:-4}"
ctest --test-dir "$b" --no-tests=error --output-on-failure
"$py" -B scripts/demo.py "$b" | tee "$b/demo.txt"
if [[ "$simd" == ON ]]; then
  "$py" -B scripts/check_symbols.py "$b" | tee "$b/symbols.txt"
fi
"$b/heat2d_solve" verify "$b/validation"
"$py" -B scripts/plot.py "$b/validation"
"$py" -B scripts/cover.py "$b/validation" "$b/cover.svg"
cp -r evidence/unified evidence/overlap "$b/"
"$py" -B scripts/unified_report.py "$b/unified"
"$py" -B scripts/unified_report.py "$b/unified/confirm" --confirm
"$py" -B scripts/unified_plot.py "$b/unified"
"$py" -B scripts/overlap_report.py "$b/overlap"
"$py" -B scripts/overlap_report.py "$b/overlap/confirm" --confirm
for k in {1..5}; do
  "$py" -B scripts/overlap_report.py "$b/overlap/focus/$k" --focus
done
"$py" -B scripts/overlap_diagram.py "$b/overlap"
"$py" -B scripts/overlap_plot.py "$b/overlap"
for f in unified/{summary,phases}.csv unified/confirm/{summary,phases}.csv \
         overlap/summary.csv overlap/confirm/summary.csv overlap/focus/{1..5}/summary.csv; do
  cmp "evidence/$f" "$b/$f"
done
echo "Verified 11 tables. New numerical field and figures in $b"
