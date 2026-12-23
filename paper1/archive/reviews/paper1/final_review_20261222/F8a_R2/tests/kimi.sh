#!/bin/bash
set -euo pipefail
A=$(cd "$(dirname "$0")" && pwd)
g++ -O2 -std=c++17 -fopenmp -ffp-contract=off -fno-fast-math -frounding-math -I. "$A/kimi_r2.cpp" -o kimi_r2
timeout 45 ./kimi_r2
timeout 45 python "$A/kimi_arb.py"
