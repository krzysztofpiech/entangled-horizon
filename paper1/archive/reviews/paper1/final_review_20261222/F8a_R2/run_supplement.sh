#!/bin/bash
# Additional data published after the original audit. 22 single evaluations, no traversal.
set -euo pipefail
export LC_ALL=C OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
A=$(cd "$(dirname "$0")" && pwd)
repo=$(git -C "${1:-$A}" rev-parse --show-toplevel)
rev=52dbbf9b985c08997070a7521d25147eb79ed548
w=$(mktemp -d)
echo "New scratch directory $w"
cd "$w"
python -c "import sys; sys.exit(0 if __debug__ else 1)"
ag=reviews/ai/F8a_R1_audit_AG/20261222_2255Z
for part in SHA256SUMS sample_complete_roots_r1.tsv hardest_core_leaves_r1.tsv; do
    git -C "$repo" show "$rev:$ag/$part" > "$part"
done
cp "$A"/{verify_topology.py,qh_slab_inputs_r2.bits,certify_qh_slab_r2.cpp} .
git -C "$repo" show "$rev:reviews/paper1/final_review_20261222/F8a_R1_neon_audit/check_input_physicality_exact.py" > physical.py
{
    echo "Supplement source $rev"
    grep -E '(sample_complete_roots_r1|hardest_core_leaves_r1).tsv$' SHA256SUMS | sha256sum -c -
    sha256sum physical.py qh_slab_inputs_r2.bits
    python physical.py qh_slab_inputs_r2.bits
    g++ -O2 -std=c++17 -fopenmp -ffp-contract=off -fno-fast-math -frounding-math -I. "$A/tests/stress.cpp" -o stress
    timeout 115 python -u "$A/tests/ag_sample.py"
} | tee supplement.log
