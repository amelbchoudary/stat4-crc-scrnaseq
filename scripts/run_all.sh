#!/usr/bin/env bash
# Run the whole pipeline in order, from the project root.
#
#   bash scripts/run_all.sh
#
# Steps 1 and 2 are the slow ones (SCTransform, conserved markers, SingleR).
# Each step writes its own outputs, so a later step can be re-run on its own.
set -euo pipefail

cd "$(dirname "$0")/.."

echo "== tests (no data needed)"
Rscript tests/run_tests.R

for step in 01_qc_cluster 02_annotate 03_abundance 04_de 05_go; do
  echo "== ${step}"
  Rscript "scripts/${step}.R"
done

echo "== done; see results/"
