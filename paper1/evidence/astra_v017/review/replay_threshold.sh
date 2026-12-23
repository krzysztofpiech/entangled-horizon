#!/usr/bin/env bash
# Run in a new directory containing Horizon_F7d.zip (hash below).
# Python with python-flint 0.9.0, GNU g++ with C++20, unzip, sha256sum.
set -euo pipefail
unset HIGH PYTHONOPTIMIZE
echo 'c530bfca810b9b3e1f9fb6804e8e338c319e44ebd2b778c6178677d345b0b53e  Horizon_F7d.zip' | sha256sum -c -
mkdir verify_f7d
unzip -q Horizon_F7d.zip -d verify_f7d
cd verify_f7d/Horizon_F7d
sha256sum -c SHA256SUMS
python3 -V
g++ --version
python3 -c 'import flint;print("python-flint",flint.__version__)'
python3 global_bounds.py
python3 nodes.py 2
python3 transform.py
sha256sum grid.bin
sha256sum -c GRID.sha256
cp fast.csv original.csv
bash fast.sh 2
cat fast.csv
cmp fast.csv original.csv
echo 'All 16 rows identical to archived fast.csv'
