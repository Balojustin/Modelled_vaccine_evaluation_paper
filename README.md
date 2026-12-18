# Predicted coverage of a proposed 20-K-locus capsule vaccine among neonatal *Klebsiella pneumoniae* in Nigeria, 2016–2026

Code, input data descriptions and instructions to reproduce the analyses in:

> Balogun FJ, Nwoko E-SQA, Asika JE, Akande ET, Adeniyi A, Ikhimiukor O, Oaikhena AO, Odih EE, Okwor TJ, Alabi OS, Okeke IN.
> *Predicted coverage of a proposed 20-K-locus capsule vaccine formulation among neonatal Klebsiella pneumoniae isolates in Nigeria, 2016–2026.* [JOURNAL / preprint DOI]

- Repository: [GITHUB_URL]
- Archived release (Zenodo): [ZENODO_DOI]
- Corresponding author: [Okeke IN, iruka.n.okeke@gmail.com]

---

## What the study did

We analysed 183 neonatal *K. pneumoniae* blood/CSF genomes from 15 Nigerian sites (12 states, 2016–2026) and asked:

1. How much of this collection does the 20-locus "top-8-per-region" capsule formulation (Stanton et al.) cover?
2. Would a 20-locus set chosen from Nigerian data do better once it is cross-validated?
3. Are the neonatal lineages and K loci a random subset of 840 Nigerian background genomes (493 human-infection genomes as the null pool)?
4. Does K-locus diversity within lineages track recombination, including recombination that overlaps the capsule locus?

### Headline results

| Result | Value |
|---|---|
| Predicted coverage, raw (primary) | 60.1% (110/183); 95% site-bootstrap CI 42.8–73.1 |
| Predicted coverage, cluster-adjusted | 61.8% (48.3–72.1) |
| Isolates in multi-isolate clusters | 59/183 (32%) in 20 clusters (same site, ≤10 Pathogenwatch SNVs, ≤28 days) |
| Nigeria-optimised 20-locus set, apparent | 79.2% |
| Nigeria-optimised set, site- and region-blocked CV | 46.4% (advantage over top-8 set −13.7 points; CI −29.1 to +19.4) |
| Neonatal STs / K loci found in the background | 51/64 STs (88.0% of genomes); 42/44 K loci (98.9%) |
| Rarefied K richness vs r/m, 20 lineages | Spearman ρ = 0.68 |
| Rarefied K richness vs capsule-block rate | ρ = 0.94 |
| Non-modal-K isolates in clades with a capsule-overlapping block | 150/164 (91.5%) |

Coverage is the share of sequenced isolates whose K locus is in the vaccine set. The collection is a convenience sample and is **not** nationally representative.

---

## Repository layout

```
data/        neo_isolates_vaccine_paper.xlsx (Sheet1 neonatal, Sheet2 background, Sheet4 ID->ST)
             + inputs you add: pathogenwatch_difference-matrix.csv, neo_vac_core_snp_dists.csv, TE_metadata.csv
scripts/     00_config.R                     seed (2026), paths, the 20-locus vaccine set (defined once)
             01_fig1_geotemporal_distribution.R
             02_fig2_cluster_sensitivity.R
             03_fig3_vaccine_coverage.R
             04_fig4_optimised_formulation.R
             05_fig5_lineage_context_recombination.R
             06_descriptive_counts.R
             pipeline/00_make_lineage_table.py, 01_lineage_pipeline.sh, 02_run_gubbins_by_lineage.py,
                      03_locate_cps.py, 04_alignment_stage_audit.py
results/     everything is written here (created on first run)
run_all.sh   runs 01-06 in manuscript order
```

Run every script from the repository root. Seed: **2026**.

## Which script makes which figure or table

| Manuscript item | Script | Output (in `results/<folder>/`) |
|---|---|---|
| Fig 1a, 1b | 01 | `fig1/Fig1`, `Fig1a`, `Fig1b` |
| Fig 2a, 2b | 02 | `fig2_cluster_sensitivity/Fig2ab_window_sensitivity` |
| Fig 2c | 02 | `Fig2c_loci_affected_by_clustering` |
| Suppl Fig 1a / 1b | 02 | `SuppFig1a_1c_calibration` (panel A) / `SuppFig1b_concordance` (panel A) |
| Fig 3a, 3b | 03 | `fig3_vaccine_coverage/Fig3a_*`, `Fig3b_*` |
| Fig 3c | 03 | `Fig3c_Klocus_per_ST` |
| Fig 3d | 03 | `Fig3d_map_coverage_by_region` |
| Suppl Fig 2 | 03 | `SuppFig2_ST_per_Klocus` |
| Suppl Table 2 | 03 | `SuppTable2_isolates_in_clusters.csv` |
| Fig 4 | 04 | `fig4_optimised_formulation/Fig4_optimised_formulation_raw` |
| Suppl Fig 3 | 04 | `SuppFig3_optimised_formulation_cluster_adjusted` |
| Suppl Table 3 | 04 | `SuppTable3_site_blocked_cv_by_site.csv` |
| Suppl Fig 4a, 4b | 05 | `fig5_lineage_context/SuppFig4a_*`, `SuppFig4b_enrichment_vs_background` |
| Table 1 | 05 | `Table1_random_subset_test.csv` |
| Suppl Table 4 | 05 | `SuppTable4_enrichment_vs_null_pool.csv` |
| Fig 5a / 5b / 5c | 05 | `Fig5a_K_diversity_by_lineage` / `Fig5b_rm_vs_K_richness` / `Fig5c_rm_masked_vs_unmasked` |
| Fig 6 | 05 | `Fig6_cps_block_map` |
| Suppl Fig 5 | 05 | `SuppFig5_masked_rm_vs_K_richness` |
| Numbers in Results text | 03-06 | `*_summary.txt`, `descriptive_counts/` |

`Extra_*` files are panels or composites not in the manuscript. The `*_summary.txt` files still use the original internal panel labels (e.g. "Fig 5e-5j"); this table is the authority. Suppl Table 1 is the metadata sheet supplied with the paper.

## Inputs and where they come from

| File | Source |
|---|---|
| `neo_isolates_vaccine_paper.xlsx` | supplied (Kleborate 3.2.4 / Kaptive 3.0 calls + metadata) |
| `pathogenwatch_difference-matrix.csv` | Pathogenwatch pairwise SNV matrix, 183 neonatal genomes |
| `neo_vac_core_snp_dists.csv` | `snp-dists` on the Snippy core alignment of the neonatal genomes |
| `TE_metadata.csv` | id, year, month, day, site, st for the neonatal isolates |
| `lineage_isolate_table.csv` | `scripts/pipeline/00_make_lineage_table.py` (from Sheet4) |

## How to reproduce

### Quick route: use the pipeline outputs included in this repository

Gubbins and Snippy outputs are large, so the repository contains only the files the analysis scripts read, **generated by the pipeline below** (Snippy 4.6.0 + Gubbins 3.4.2, one reference per lineage chosen with Bactinspector, reference-free reruns, with and without capsule masking):

```
results/pipeline/bactinspector_analysis_noref/            lineage_rm.csv  cps_blocks.csv  cps_recombinant_taxa.csv  trees/
results/pipeline/bactinspector_analysis_noref_cpsmask/    lineage_rm.csv
```

With these in place, you only need the three input files in `data/` (see "Inputs") and:

```bash
bash run_all.sh
```

### Full route: curate the genomes and run the pipeline from scratch

**Step 0 - get the assemblies** (each file must be named `<isolate_id>.fasta`, where `isolate_id` is the ID in `data/lineage_isolate_table.csv` / Sheet4 of the spreadsheet).

- Genomes with a `GCA_` accession (NCBI assemblies): download with the NCBI `datasets` CLI, then rename to the isolate ID.
  ```bash
  datasets download genome accession GCA_xxxxxxxxx.x --include genome --filename GCA_xxxxxxxxx.x.zip
  unzip GCA_xxxxxxxxx.x.zip -d tmp && cp tmp/ncbi_dataset/data/GCA_xxxxxxxxx.x/*.fna assemblies/<isolate_id>.fasta
  ```
- Genomes with an `ERR` accession (ENA sequencing reads): download the reads from ENA (for example with `enaBrowserTools` `enaDataGet -f fastq ERRxxxxxxx`) and assemble them with the assembler and settings given in the Methods of the paper.
  <!-- TODO (authors): state assembler/version, e.g. Shovill/SPAdes -->
- Genomes without a public accession (some neonatal and background isolates; see the accession columns in the spreadsheet) are not available from this route until they are deposited; see the data availability statement.

**Steps 1-3**

```bash
# 1. lineage table + per-lineage genome folders
python3 scripts/pipeline/00_make_lineage_table.py --fasta-dir assemblies/

# 2. per-lineage reference -> Snippy -> Gubbins (20 lineages with more than 10 genomes)
bash scripts/pipeline/01_lineage_pipeline.sh
python3 scripts/pipeline/03_locate_cps.py --results-root bactinspector_analysis --kaptive-gbk <Kaptive K-locus .gbk>
P="python3 scripts/pipeline/02_run_gubbins_by_lineage.py --lineage-table data/lineage_isolate_table.csv"
$P --results-root bactinspector_analysis --stage rerun-noref
$P --results-root bactinspector_analysis --stage rerun-noref --mask-cps --cps-table bactinspector_analysis/cps_coordinates.csv
$P --results-root bactinspector_analysis_noref --stage collect --cps-table bactinspector_analysis/cps_coordinates.csv
$P --results-root bactinspector_analysis_noref_cpsmask --stage collect --cps-table bactinspector_analysis/cps_coordinates.csv
mkdir -p results/pipeline && mv bactinspector_analysis_noref bactinspector_analysis_noref_cpsmask results/pipeline/

# 3. figures and tables
bash run_all.sh
```

**Status:** refactored from the scripts used for the paper (relative paths, shared settings, manuscript-numbered outputs, `stop()` instead of silent skipping). The analysis code was not changed, but the refactored set has not been executed end to end; compare its output with the published numbers before release. Cluster-definition code is still repeated in scripts 02-05 (kept identical to the originals so numbers do not move).

## Software

**Dependencies install themselves.** Every R script sources `scripts/00_config.R`, which installs any missing R packages (tidyverse, readxl, patchwork, sf, rnaturalearth, ape, phangorn, etc.) before they are loaded. The Python scripts install missing pip packages (pandas, numpy, biopython, matplotlib, openpyxl) on first run. `scripts/pipeline/setup_envs.sh`, called at the start of `01_lineage_pipeline.sh`, creates the conda environments for bactinspector, Snippy 4.6.0 (plus BLAST+) and Gubbins 3.4.2. You only need R, Python 3 and conda/mamba (conda-forge and bioconda channels) installed, and internet access on first run.

| Component | Version |
|---|---|
| R | 4.6.0 (tidyverse, readxl, lubridate, igraph, patchwork, scales, sf, rnaturalearth, ggrepel, ape, phangorn) |
| Python | 3.10.20 (numpy, pandas, biopython, matplotlib) |
| Kleborate | 3.2.4 |
| Kaptive | 3.0 |
| Snippy | 4.6.0 |
| Gubbins | 3.4.2 |
| Bactinspector, snp-sites, snp-dists, BLAST+ | [VERSIONS] |

Random procedures (bootstrap, null draws, repeated cross-validation) use a fixed seed: [SEED, CONFIRM]. Record `sessionInfo()` for the final run in `docs/`.

---

## Notes for readers

- Coverage describes sequenced isolates, not national prevalence. Regions are unevenly sampled (North West = one site) and region is confounded with study and period.
- The 20-locus vaccine set was transcribed from Stanton et al.; [CONFIRM AGAINST SOURCE TABLE].
- Regional and period *p*-values are descriptive; isolates are not independent within sites and clusters.
- Recombination analyses cover 20 lineages and are exploratory.

---

## Data and ethics

Genome accessions and metadata are in Suppl. Table 1. Ethical approval: UI/EC/24/0275 (structured survey) and UI/EC/22/0113 (GHRU retrospective surveillance), University of Ibadan/University College Hospital Research Ethics Committee.

## Licence

Code: [MIT / Apache-2.0 — CHOOSE]. Data and supplementary tables: [CC BY 4.0 — CHOOSE, CHECK WITH DATA OWNERS].

## Citation

See `CITATION.cff`. If you use this code, please cite the paper and the Zenodo archive.

## Funding

NIHR Global Health Research Unit on Genomic Surveillance of Antimicrobial Resistance (NIHR133307); Gates Foundation (INV-067684, INV-096113, INV-036234); DELGEME Plus (Science for Africa Foundation, Del-22-013). The funders had no role in the content of this work.
