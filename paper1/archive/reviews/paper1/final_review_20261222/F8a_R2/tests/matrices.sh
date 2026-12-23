#!/bin/bash
set -euo pipefail
python "$1/capture.py" "$2/stress.tsv"
g++ -O2 -std=c++17 -fopenmp -ffp-contract=off -fno-fast-math -frounding-math -I. capture.cpp -o capture
timeout 70 ./capture < in.txt > captured.txt
timeout 180 python "$1/witnesses.py"
