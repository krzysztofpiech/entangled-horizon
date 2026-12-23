#!/bin/bash
set -euo pipefail
export LC_ALL=C OMP_NUM_THREADS=2 OMP_DYNAMIC=false OPENBLAS_NUM_THREADS=1
A=../original
FLAGS=(-O2 -std=c++17 -fopenmp -ffp-contract=off -fno-fast-math -frounding-math -I"$A" -I.)
echo "$(uname -sm) / $(g++ --version | head -1) / $(python --version)"
sha256sum "$A/certify_qh_slab_r2.cpp" "$A/qh_slab_inputs_r2.bits"
g++ "${FLAGS[@]}" -Wall -Wextra "$A/certify_qh_slab_r2.cpp" -o certify_r2
sha256sum certify_r2
objdump -d certify_r2 > asm.txt
if grep -Ei 'v(fm|fnm)(add|sub)' asm.txt; then exit 1; fi
echo 'No FMA match in disassembly'
for flag in -ffast-math -ffinite-math-only -DNDEBUG; do
  if g++ "${FLAGS[@]}" "$flag" -fsyntax-only "$A/certify_qh_slab_r2.cpp" > negative.txt 2>&1; then exit 1; fi
  grep -m1 '#error' negative.txt
done
# Only invalid main arguments: cannot start full replay.
set +e
./certify_r2 test.bits 0.22509 2 absent.tsv > invalid.log 2>&1
rc=$?
set -e
test "$rc" = 2 && test ! -e absent.tsv
cat invalid.log
g++ "${FLAGS[@]}" "$A/tests/probes.cpp" -o probes_r2
timeout 45 ./probes_r2 > probes.log
timeout 45 ./probes_r2 raw | python "$A/tests/exact.py" > exact.log
g++ "${FLAGS[@]}" "$A/tests/tiny.cpp" -o tiny
timeout 45 ./tiny | python "$A/tests/exact.py" --tiny > tiny.log
g++ "${FLAGS[@]}" "$A/tests/trace_fixture.cpp" -o fixture
./fixture
python "$A/tests/check_topology.py" verify_r1.py "$A/verify_topology.py" > topology.log
python "$A/verify_topology.py" fixture.tsv >> topology.log
cat probes.log exact.log tiny.log
tail -6 topology.log
