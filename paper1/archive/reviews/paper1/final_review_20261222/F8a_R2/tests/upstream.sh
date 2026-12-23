#!/bin/bash
# Called in a scratch directory with the original sibling sources and a tested R2 build.
set -euo pipefail
r1=$1
follow=$2
tests=$3
flags=(-O2 -std=c++17 -fopenmp -ffp-contract=off -fno-fast-math -frounding-math -I.)
python prepare_bits.py qh_slab_inputs.json roundtrip.bits
cmp roundtrip.bits qh_slab_inputs_r2.bits
echo 'Input manifest byte comparison passed'
for name in test_r1 test_kimi_r1; do
    sed 's/_r1/_r2/g' "$r1/$name.cpp" > "$name.cpp"
    g++ "${flags[@]}" "$name.cpp" -o "$name"
    timeout 45 "./$name"
done
python verify_constants_and_trig.py
python "$tests/inputs_trig.py"
sed 's/_r1/_r2/g' "$follow/check_root_grid.py" > check_root_grid.py
mkdir root_test
cp certify_qh_slab_r2.cpp root_test/
cp verify_r2.py root_test/verify_topology.py
python check_root_grid.py root_test
sed 's/_r1/_r2/g' "$follow/actual_trig_probe.cpp" > actual_trig_probe.cpp
g++ "${flags[@]}" -I"$follow" actual_trig_probe.cpp -o actual_trig
./actual_trig > adversarial_trig.tsv
sed 's/Actual R1/Actual R2/' "$follow/verify_adversarial_trig.py" > verify_adversarial_trig.py
python verify_adversarial_trig.py
sed 's/_r1/_r2/g' "$follow/probe_logged.cpp" > probe_logged.cpp
g++ "${flags[@]}" probe_logged.cpp -o probe_logged
test "$(wc -l < "$follow/critical_cases.tsv")" = 10
timeout 90 ./probe_logged qh_slab_inputs_r2.bits "$follow/critical_cases.tsv" > critical.log
cat critical.log
python - "$follow/probe_logged.log" <<'PY'
from pathlib import Path
import sys
def data(path):
    return [s.split(' sec=')[0] for s in Path(path).read_text().splitlines() if s.startswith(('historical_id=','near_candidate '))]
new,old=data('critical.log'),data(sys.argv[1])
assert len(new)==len(old)==14
for a,b in zip(new,old):
    assert a.split(' passed=')[1]==b.split(' passed=')[1]
print('14 bounded Stage 3 decisions match the archived R1 log. Identical numerical records:',sum(a==b for a,b in zip(new,old)))
PY
