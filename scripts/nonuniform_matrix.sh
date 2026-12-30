#!/usr/bin/env bash
# Build and validate all four configurations before benchmarking. Run from the repository root.
set -euo pipefail
root=${1:?usage: bash scripts/nonuniform_matrix.sh BUILD_ROOT}
mkdir -p "$root"
for variant in base packed batch both; do
    b="$root/$variant"
    packed=OFF
    batch=OFF
    case "$variant" in packed|both) packed=ON;; esac
    case "$variant" in batch|both) batch=ON;; esac
    cmake -S . -B "$b" -G Ninja -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off' \
        -DHEAT2D_MPI=ON -DHEAT2D_OPENMP=ON -DHEAT2D_SIMD=OFF \
        -DHEAT2D_NONUNIFORM_PACKED="$packed" -DHEAT2D_NONUNIFORM_BATCH="$batch"
    cmake --build "$b" -j 6 --target nonuniform_bench nonuniform_scale_check \
        heat2d_nonuniform heat2d_nonuniform_omp heat2d_nonuniform_mpi \
        nonuniform_tests nonuniform_balance nonuniform_omp_tests nonuniform_mpi_tests
    ctest --test-dir "$b" --no-tests=error --output-on-failure -R '^nonuniform_' \
        -E '^nonuniform_(scale_records$|hybrid_)'
    OMP_NUM_THREADS=4 OMP_DYNAMIC=false OMP_WAIT_POLICY=PASSIVE \
        mpiexec --bind-to none -n 4 "$b/nonuniform_scale_check" 64 256 1024 > "$b/heat.csv"
    cat "$b/heat.csv"
    for solver in heat2d_nonuniform heat2d_nonuniform_omp heat2d_nonuniform_mpi; do
        prefix=()
        if [[ $solver == heat2d_nonuniform_mpi ]]; then prefix=(mpiexec -n 4); fi
        OMP_NUM_THREADS=4 OMP_DYNAMIC=false "${prefix[@]}" "$b/$solver" verify > "$b/$solver.csv"
        cmp "$root/base/heat2d_nonuniform.csv" "$b/$solver.csv"
    done
done
{
    for variant in base packed batch both; do
        if [[ $variant == base ]]; then head -1 "$root/base/heat.csv" | sed 's/^/variant,/'; fi
        tail -n +2 "$root/$variant/heat.csv" | sed "s/^/$variant,/"
    done
} > "$root/heat.csv"
