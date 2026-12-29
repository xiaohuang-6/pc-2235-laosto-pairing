#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

TMPDIR_BUILD="$(mktemp -d)"
trap 'rm -rf "$TMPDIR_BUILD"' EXIT

# 1. Strictly compile zero-dependency ISO C++17 engine and verify byte-identical rebuild
g++ -O2 -std=c++17 -Wall -Wextra -Wpedantic -Werror "$SCRIPT_DIR/src/laosto_pairing.cpp" -o "$TMPDIR_BUILD/laosto_pairing"
"$TMPDIR_BUILD/laosto_pairing" "$TMPDIR_BUILD/sim_out" >/dev/null

for f in t2g_splitting_curves.csv delta_suppression_scan.csv tc_dome_bulk_vs_2deg.csv \
         lifshitz_tc_curves.csv bkt_vs_bcs_curves.csv hc2_rashba_pauli.csv finite_k_eu_averages.csv sim_summary.json; do
    diff -u "$SCRIPT_DIR/data/$f" "$TMPDIR_BUILD/sim_out/$f"
done
echo "CPP17_DETERMINISTIC_REBUILD=8/8_BYTE_IDENTICAL"

# 2. Run strict Python verifier (refuses python3 -O / PYTHONOPTIMIZE=1)
python3 -B "$SCRIPT_DIR/verify.py" "$@"
