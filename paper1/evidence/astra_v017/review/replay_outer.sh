#!/usr/bin/env bash
# See README for the required working tree and pinned versions.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
unset HIGH PYTHONOPTIMIZE
echo '3384dfb65278f14b258bee701ee69232505359981e0c126e8cebde6de5e1f5ee  Horizon_F7c.zip' | sha256sum -c -
echo '35256dc7ccc7533c3fad2b5258c34240dd18594674ceaa88c6f1ccb0f5cd7938  v012.zip' | sha256sum -c -
echo '3801a10e56cfb6269a10618ec1ead0b8ba6463c17a51ed909303bdd41de5e759  qh_slab_inputs_r2.bits' | sha256sum -c -
export PYTHONPATH=$PWD/Horizon_F7c:${PYTHONPATH:-}
(cd Horizon_F7c && sha256sum -c SHA256SUMS > ../f7c.checks && wc -l ../f7c.checks)
(cd F8f && sha256sum -c --ignore-missing ../../pkg/evidence/F8f_SHA256SUMS)
(cd F8g && sha256sum -c --ignore-missing ../../pkg/evidence/F8g_SHA256SUMS)
python3 -c 'import scipy,flint,numpy;print(scipy.__version__,flint.__version__,numpy.__version__)'
python3 F8g/q_screen.py
cmp F8g/q_screen_leaves.json ../pkg/evidence/q_screen_leaves.json && echo "Screen identical"
python3 F8g/replay_strip.py IR
python3 F8f/check_witness.py
mkdir rerun_aux
unzip -q -j v012.zip 'evidence/fixed.py' 'evidence/certify_witness.py' -d rerun_aux
python3 rerun_aux/fixed.py
