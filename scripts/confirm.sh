#!/usr/bin/env bash
# Follow-up on this WSL topology: one logical CPU per core, ids 0,2,...,30.
set -euo pipefail
build=${1:?provide Release build directory}
out=${2:?provide a new output directory}
mkdir "$out"
export OMP_NUM_THREADS=16 OMP_DYNAMIC=false OMP_PROC_BIND=close
ids=$(seq -s, 0 2 30)
export OMP_PLACES="{$(seq -s '},{' 0 2 30)}"
export OMP_DISPLAY_AFFINITY=true OMP_AFFINITY_FORMAT='thread=%n cpus=%A'
taskset -c "$ids" "$build"/heat2d_compare omp 2048 300 10 > "$out"/omp.csv 2> "$out"/affinity.log
for i in {0..15}; do
    grep -Fxq "thread=$i cpus=$((2*i))" "$out"/affinity.log
done
unset OMP_PLACES OMP_PROC_BIND OMP_DISPLAY_AFFINITY OMP_AFFINITY_FORMAT OMP_NUM_THREADS
taskset -c 0 "$build"/heat2d_compare serial 2048 120 5 > "$out"/serial.csv
if [[ ${3:-} == --counters ]]; then
    for i in {1..5}; do
        order=(0 8)
        if (( i % 2 == 0 )); then order=(8 0); fi
        for depth in "${order[@]}"; do
            taskset -c 0 "$build"/cache_probe 2048 60 "$depth" |
                awk -v i="$i" 'NR==1 && i==1 && first==1 {print "repeat," $0}
                               NR==2 {print i "," $0}' first="$((depth==0))"
        done
    done > "$out"/counters.csv
fi
