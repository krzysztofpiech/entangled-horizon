#!/usr/bin/env bash
# Run from scratch with the original ZIP extracted as pkg/, fresh directory build/.
set -euo pipefail
(cd pkg && sha256sum -c SHA256SUMS)
cmp pkg/Horizon-Paper1-v017.pdf ../attachments/*/Horizon-Paper1-v017.pdf
echo "Standalone manuscript PDF and package copy identical."
mkdir build
cp -r pkg/{*.tex,figures,data,frozen,plot_results.py} build/
cd build
pdflatex --version | head -2
for i in 1 2; do
  pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error Horizon-Paper1-v017.tex > pass$i.log || { tail -18 pass$i.log; exit 1; }
done
grep -iE 'warning|overfull|Output written' pass2.log || true
# Regeneration uses only the supplied plotting program and files, in the working copy.
export MPLCONFIGDIR=$PWD/cache
export HORIZON_ORDER=200
python3 plot_results.py
python3 - <<'PY'
import numpy as np,pandas as pd,matplotlib
from pathlib import Path
print("versions:",np.__version__,pd.__version__,matplotlib.__version__)
for filename in ("setup_densities","tradeoff_curve","crossover_limit_curve"):
    p=Path("data")/(filename+".csv")
    old=pd.read_csv("../pkg"/p).to_numpy()
    new=pd.read_csv(p).to_numpy()
    print(filename,len(old),"rows, max abs difference",np.max(abs(old-new)))
PY
