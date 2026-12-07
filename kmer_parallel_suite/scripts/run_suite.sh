#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
group="${1:-all}"
case "$group" in cpu|gpu|hybrid|all);;*) echo 'Usage: bash scripts/run_suite.sh cpu|gpu|hybrid|all [reads.txt] [new-result-directory]' >&2; exit 2;;esac
flags=(-O3 -std=c++17 -Xcompiler=-pthread)
if [ -n "${GPU_ARCH:-}" ]; then flags+=("-arch=$GPU_ARCH"); fi
make cpu
python3 scripts/verify_cpu_methods.py
python3 scripts/verify_baselines.py
if [ "$group" != cpu ]; then
    make counting NVCCFLAGS="${flags[*]}"
    python3 scripts/test_algorithms.py
    python3 scripts/verify_sort.py --cpu-only
    python3 scripts/verify_counting.py
    python3 scripts/verify_baselines.py --gpu
fi
input_path="${2:-data/repetitive_300k.txt}"
if [ "$#" -lt 2 ] && [ ! -f "$input_path" ]; then
    python3 scripts/generate.py --out "$input_path" --reads 300000 --length 150 --kind repetitive
fi
out_path="${3:-results/suite_$(date +%Y%m%d_%H%M%S)}"
if [ -e "$out_path" ]; then echo 'Choose a new results directory' >&2; exit 2; fi
if [ "$group" = all ]; then groups=(cpu gpu hybrid); else groups=("$group"); fi
for selected in "${groups[@]}"; do
    python3 scripts/benchmark_suite.py --group "$selected" --input "$input_path" --out "$out_path/$selected" \
        --k "${K:-31}" --bits "${BITS:-24}" --streams 1 --buffers 2 \
        --batch-bytes "${BATCH_BYTES:-4194304}" --repeats "${REPEATS:-5}"
done
