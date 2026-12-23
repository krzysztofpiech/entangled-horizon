#!/bin/bash
# Bounded real selections only. The merge test uses an invented trace.
set -euo pipefail
export LC_ALL=C OMP_DYNAMIC=false PYTHONDONTWRITEBYTECODE=1
A=$(cd "$(dirname "$0")" && pwd)
repo=$(git -C "${1:-$A}" rev-parse --show-toplevel)
w=$(mktemp -d)
echo "New scratch directory $w"
cd "$w"
export TMPDIR="$w"
mkdir logs
python3 -c 'import sys; sys.exit(0 if sys.version_info>=(3,11) and __debug__ else 1)'
flags=(-O2 -std=c++17 -fopenmp -fno-fast-math -frounding-math -ffp-contract=off)
cp "$A/certify_qh_slab_r2.cpp" .
{
    uname -sm
    python3 --version
    g++ --version | head -1
    echo g++ "${flags[@]}" -Wall -Wextra certify_qh_slab_r2.cpp -o worker
    g++ "${flags[@]}" -Wall -Wextra certify_qh_slab_r2.cpp -o worker
    sha256sum worker
    (cd "$A" && sha256sum certify_qh_slab_r2.cpp qh_slab_inputs_r2.bits replay.py verify_topology.py)
    ./worker --preflight "$A/qh_slab_inputs_r2.bits" 0.22508
} > logs/build.log 2>&1
echo 'Worker compiled and probed'
python3 "$A/tests/limited.py"
g++ "${flags[@]}" limited.cpp -o limited
timeout 45 python3 -u "$A/tests/checkpoint_inject.py" > logs/inject.log 2>&1
echo 'Injected failures rejected'
g++ "${flags[@]}" -I"$A" "$A/tests/trace_fixture.cpp" -o fixture
./fixture
timeout 75 python3 -u "$A/tests/checkpoint_safety.py" > logs/safety.log 2>&1
tail -1 logs/safety.log
bash "$A/tests/checkpoint_reference.sh" "$A" "$repo" > logs/reference.log 2>&1
echo 'Bounded seven-root reference ready'
timeout 240 python3 -u "$A/tests/checkpoint_process.py" > logs/process.log 2>&1
tail -1 logs/process.log
echo "Bounded checkpoint tests passed. Logs in $w/logs"
