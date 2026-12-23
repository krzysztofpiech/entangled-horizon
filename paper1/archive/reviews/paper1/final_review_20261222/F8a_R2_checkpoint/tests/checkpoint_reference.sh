#!/bin/bash
# Called in the regression scratch directory. Never run unrestricted R2.
set -euo pipefail
A=$1
repo=$2
git -C "$repo" show d614217fe61a9f1f1d7fc0aa7d02ce29f7ffad92:reviews/paper1/final_review_20261222/F8a_R2/certify_qh_slab_r2.cpp > original.cpp
echo '9ebf390d1ae9dc4b92e4ea72bcae09ca8b2ab04769d367f84b86b34db96911f6  original.cpp' | sha256sum -c -
python3 "$A/tests/checkpoint_reference.py"
g++ -O2 -std=c++17 -fopenmp -fno-fast-math -frounding-math -ffp-contract=off reference.cpp -o reference
rc=0
timeout 90 ./reference "$A/qh_slab_inputs_r2.bits" 0.22508 2 reference.tsv > reference.out || rc=$?
test "$rc" = 1
grep -E 'Stage [123] .*pruned|Total certified|Min certified|Numeric failures|FP failure|Unresolved cells' reference.out
grep -q 'Unresolved cells .*: 2041$' reference.out
grep -q 'INCOMPLETE' reference.tsv
