#!/usr/bin/env bash
# End-to-end: fetch CPTAC ccRCC -> execute and verify the reference analysis
# -> assemble the grounded Code Agent evaluation case.
# Deps: python3 + cptac (pip install cptac) and Rscript (base R, no Bioconductor).
set -euo pipefail
cd "$(dirname "$0")"

echo "==> [1/3] fetch CPTAC ccRCC four layers (cached/resumable; large matrices stay on disk)"
python3 fetch_data.py

echo "==> [2/3] verify: run reference multi-hop analysis + grounded checks"
python3 verify_multihop.py

echo "==> [3/3] assemble grounded case (Blocks 0-8)"
python3 build_case.py

echo
echo "DONE. Inspect case/case.json and out/verifier_report.json"
