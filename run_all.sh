#!/usr/bin/env bash
# Reproduce every figure and table in manuscript order. Run from the repository root.
# Steps 0 (genome assembly, Kleborate, Pathogenwatch, snippy matrix) happen outside this repo; see README.
set -euo pipefail

# --- A. Recombination pipeline (slow; skip if results/pipeline already exists) -------------
if [[ ! -d results/pipeline/bactinspector_analysis_noref ]]; then
  echo "results/pipeline/... not found: run the pipeline first (README, section 'Reproduce', step 2)."; exit 1
fi

# --- B. Figures and tables, in manuscript order --------------------------------------------
Rscript scripts/01_fig1_geotemporal_distribution.R        # Fig 1
Rscript scripts/02_fig2_cluster_sensitivity.R             # Fig 2a-c, Suppl Fig 1
Rscript scripts/03_fig3_vaccine_coverage.R                # Fig 3a-d, Suppl Fig 2, Suppl Table 2
Rscript scripts/04_fig4_optimised_formulation.R           # Fig 4, Suppl Fig 3, Suppl Table 3
Rscript scripts/05_fig5_lineage_context_recombination.R   # Suppl Fig 4, Table 1, Suppl Table 4, Fig 5a-c, Fig 6, Suppl Fig 5
Rscript scripts/06_descriptive_counts.R                   # numbers quoted in the Results text
