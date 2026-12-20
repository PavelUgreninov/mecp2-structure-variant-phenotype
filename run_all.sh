#!/usr/bin/env bash
# Reproduce every table and figure from the inputs in data/.
#   conda env create -f environment.yml && conda activate mecp2-svp
#   bash run_all.sh            # uses the downloaded copies in data/raw (as used for the article)
#   bash run_all.sh --refresh  # downloads every input again (ClinVar and the PDB change over time)
set -euo pipefail
cd "$(dirname "$0")"
PY=${PYTHON:-python}
$PY -I scripts/01_fetch.py "$@"
for step in 02_domains 03_structures 04_interfaces 05_compare 06_conservation 07_variants 08_severity 09_figures \
            10_latex_tables; do
    echo "== $step"
    $PY -I "scripts/$step.py"
done
