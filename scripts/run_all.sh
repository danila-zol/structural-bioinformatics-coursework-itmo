#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
project_root="$PWD"
project_python="${PDL1_PYTHON:-$project_root/.conda/envs/pdl1/bin/python}"
if [[ ! -x "$project_python" ]]; then
  printf '%s\n' 'Create the conda environment first, or set PDL1_PYTHON to its Python executable.' >&2
  exit 1
fi
export MPLCONFIGDIR="$project_root/.cache/matplotlib"
export OPENBLAS_NUM_THREADS=2
export OMP_NUM_THREADS=2
export MKL_NUM_THREADS=2
mkdir -p logs figures results data/processed "$MPLCONFIGDIR"
"$project_python" scripts/analyze.py > logs/analysis.log
"$project_python" scripts/validate_analysis.py
"$project_python" scripts/make_figures.py > logs/figures.log
"$project_python" scripts/build_references.py > logs/reference-build.log
"$project_python" scripts/build_documents.py > logs/document-build.log
"$project_python" scripts/validate_submission.py
"$project_python" scripts/render_previews.py
