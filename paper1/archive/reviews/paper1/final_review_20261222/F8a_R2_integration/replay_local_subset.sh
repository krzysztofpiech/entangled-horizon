#!/bin/bash
# no full replay: run from a fresh scratch directory next to "original"
set -euo pipefail
export LC_ALL=C OMP_NUM_THREADS=2 OMP_DYNAMIC=false OPENBLAS_NUM_THREADS=1
cp ../original/{certify_qh_slab_r2.cpp,qh_slab_inputs_r2.bits} .
cp ../original/verify_topology.py verify_r2.py
FLAGS=(-O2 -std=c++17 -fopenmp -ffp-contract=off -fno-fast-math -frounding-math -I../original)
python ../original/tests/limited.py
g++ "${FLAGS[@]}" limited.cpp -o limited
timeout 75 python ../original/tests/limited_test.py ../original/tests/fixtures/paths.tsv > limited.log
g++ "${FLAGS[@]}" ../original/tests/stress.cpp -o stress
awk 'NR==1 || ($1=="early0" && ($3==23 || $3==24)) || ($1=="s2_722000" && ($3==23 || $3==24)) || ($1=="s3_37000" && ($3==22 || $3==23))' ../original/tests/fixtures/stress.tsv > selected.tsv
timeout 45 ./stress < selected.tsv > selected_result.tsv
python physical.py qh_slab_inputs_r2.bits > physical.log
for f in probes.log exact.log tiny.log topology.log limited.log; do cmp "$f" ../original/logs/"$f" && echo "$f byte-identical"; done
awk 'NR==1 || ($1=="early0" && ($3==23 || $3==24)) || ($1=="s2_722000" && ($3==23 || $3==24)) || ($1=="s3_37000" && ($3==22 || $3==23))' ../original/logs/stress.tsv | cmp - selected_result.tsv && echo "selected_result.tsv byte-identical"
