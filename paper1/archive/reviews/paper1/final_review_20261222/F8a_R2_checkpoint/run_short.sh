#!/bin/bash
# Bounded regression only. Never invoke the production checker on a valid input/target pair.
set -euo pipefail
export LC_ALL=C OMP_NUM_THREADS=2 OMP_DYNAMIC=false OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
A=$(cd "$(dirname "$0")" && pwd)
T="$A/tests"
repo=$(git -C "${1:-$A}" rev-parse --show-toplevel)
rev=7d802815b531114de31dd0b31acd9b63ec5d5b07
src=reviews/paper1/final_review_20261222/F8a_R1
w=$(mktemp -d)
L="$w/logs"
echo "New scratch directory $w"
cd "$w"
mkdir logs r1 follow prep
git -C "$repo" archive "$rev:$src" | tar -xf - -C r1
git -C "$repo" archive "$rev:${src}_Qwen_Kimi_followup" | tar -xf - -C follow
git -C "$repo" show "$rev:reviews/ai/Paper1_v012_working_20261222/Horizon-v012-review.zip" > v012.zip
git -C "$repo" show "$rev:reviews/ai/F7_checkpoint_20261222/Horizon_F7d.zip" > f7.zip
for part in certify.py prep.csv; do unzip -p f7.zip "Horizon_F7d/$part" > "$part"; done
for part in check_corners.py check_remainder.py; do git -C "$repo" show "$rev:reviews/ai/F8f_interpolation_20261222/$part" > "$part"; done
for part in qh_slab_inputs.json qh_slab_cert.log; do unzip -p v012.zip "evidence/$part" > "$part"; done
for part in prep_qh_slab.py certify_witness.py; do unzip -p v012.zip "evidence/$part" > "prep/$part"; done
cp "$A"/{certify_qh_slab_r2.cpp,prepare_bits.py,verify_constants_and_trig.py,qh_slab_inputs_r2.bits} .
cp "$A/verify_topology.py" verify_r2.py
cp r1/certify_qh_slab_r1.cpp .
cmp qh_slab_inputs_r2.bits r1/qh_slab_inputs_r1.bits
cp qh_slab_inputs_r2.bits test.bits
export PYTHONPATH="$w${PYTHONPATH:+:$PYTHONPATH}"
python -c "import sys; sys.exit(0 if __debug__ else 1)"
flags=(-O2 -std=c++17 -fopenmp -ffp-contract=off -fno-fast-math -frounding-math -I.)
{
    echo "Input revision $rev"
    uname -sm
    g++ --version | head -1
    python --version
    python -c "import mpmath,flint,numpy,scipy;print('mpmath',mpmath.__version__,'flint',flint.__version__,'numpy',numpy.__version__,'scipy',scipy.__version__)"
    (cd r1 && sha256sum -c SHA256SUMS)
    sha256sum v012.zip f7.zip qh_slab_inputs.json qh_slab_cert.log check_corners.py check_remainder.py certify.py prep.csv prep/*.py
    timeout 90 python prep/prep_qh_slab.py
    cmp prep/qh_slab_inputs.json qh_slab_inputs.json
    echo 'Rebuilt JSON byte-identical'
} > "$L/sources.log" 2>&1
{
    echo "g++ ${flags[*]} -Wall -Wextra certify_qh_slab_r2.cpp -o certify_qh_slab_r2"
    g++ "${flags[@]}" -Wall -Wextra certify_qh_slab_r2.cpp -o certify_qh_slab_r2
    sha256sum certify_qh_slab_r2.cpp qh_slab_inputs_r2.bits certify_qh_slab_r2
    objdump -d certify_qh_slab_r2 > asm.txt
    if grep -Ei 'v(fm|fnm)(add|sub)' asm.txt; then echo 'FMA found'; exit 1; fi
    echo 'No FMA match in disassembly'
    for flag in -ffast-math -ffinite-math-only -DNDEBUG; do
        if g++ "${flags[@]}" "$flag" -fsyntax-only certify_qh_slab_r2.cpp > negative.txt 2>&1; then exit 1; fi
        grep -m1 '#error' negative.txt
    done
} > "$L/compiler.log" 2>&1

# The expensive branch is never called by the production main. Two independent
# queues use separate executables. Wall time is bounded for each numerical step.
paths(){
    python "$T/choose_seeds.py" > "$L/selection.log"
    g++ "${flags[@]}" "$T/walk.cpp" -o walk
    timeout 300 ./walk > "$L/paths.tsv" 2> "$L/walk.log"
    g++ "${flags[@]}" "$T/stress.cpp" -o stress
    timeout 160 ./stress < "$T/fixtures/stress.tsv" > "$L/stress.tsv"
}
guards(){
    g++ "${flags[@]}" -DBASELINE "$T/probes.cpp" -o probes_r1
    timeout 45 ./probes_r1 > "$L/baseline.log"
    g++ "${flags[@]}" "$T/probes.cpp" -o probes_r2
    timeout 45 ./probes_r2 > "$L/probes.log"
    timeout 45 ./probes_r2 raw | python "$T/exact.py" > "$L/exact.log"
    g++ "${flags[@]}" "$T/tiny.cpp" -o tiny
    timeout 45 ./tiny | python "$T/exact.py" --tiny > "$L/tiny.log"
    g++ "${flags[@]}" "$T/trace_fixture.cpp" -o fixture
    ./fixture
    python "$T/check_topology.py" r1/verify_topology.py verify_r2.py > "$L/topology.log"
    python verify_r2.py fixture.tsv >> "$L/topology.log"
    python "$T/limited.py"
    g++ "${flags[@]}" limited.cpp -o limited
    python "$T/limited_test.py" "$T/fixtures/paths.tsv" > "$L/limited.log"
    timeout 230 bash "$T/upstream.sh" "$w/r1" "$w/follow" "$T" > "$L/upstream.log" 2>&1
}
echo 'Testing guards, numerics, selected paths and frozen threshold cases'
paths & pid=$!
guards
wait "$pid"
python "$T/compare.py" "$L" | tee "$L/compare.log"
echo 'Verifying actual block matrices and whole boxes'
timeout 260 bash "$T/matrices.sh" "$T" "$L" > "$L/matrices.log" 2>&1 & pid=$!
timeout 240 python -u "$T/arb_boxes.py" "$L/paths.tsv" "$L/stress.tsv" "$L/probes.log" > "$L/arb.log" 2>&1
wait "$pid"
test "$(grep -c '^RESULT ' "$L/arb.log")" = 12
bash "$T/kimi.sh" > "$L/kimi_r2.log" 2>&1
echo "Bounded R2 regression passed. New logs in $L"
