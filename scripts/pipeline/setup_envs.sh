#!/usr/bin/env bash
# Create (if missing) the conda environments used by 01_lineage_pipeline.sh.
# Called automatically at the start of the pipeline; safe to run repeatedly.
# Requires conda or mamba with the conda-forge and bioconda channels.
set -euo pipefail
command -v conda >/dev/null 2>&1 || { echo "ERROR: conda not found. Install Miniforge/Miniconda first: https://github.com/conda-forge/miniforge" >&2; exit 1; }
MGR=conda; command -v mamba >/dev/null 2>&1 && MGR=mamba
CH=(-c conda-forge -c bioconda)

ensure_env() {   # name, packages...
  local name="$1"; shift
  if conda env list | awk '{print $1}' | grep -qx "$name"; then
    echo "conda env '$name' already present"
  else
    echo "Creating conda env '$name': $*"
    $MGR create -y -n "$name" "${CH[@]}" "$@"
  fi
}

ensure_env bactinspector bactinspector
ensure_env snippy        snippy=4.6.0 blast       # blast: blastn used by 03_locate_cps.py
ensure_env gubbins       gubbins=3.4.2
