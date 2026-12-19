###############################################################################
# 00_config.R : settings shared by every analysis script
#
# Run all scripts from the REPOSITORY ROOT, e.g.   Rscript scripts/03_fig3_vaccine_coverage.R
# Each script sources this file first.
###############################################################################

if (!file.exists("scripts/00_config.R"))
  stop("Run this script from the repository root (the folder that contains scripts/, data/ and results/).")

# ---- R packages: installed automatically if missing ---------------------------
# Every script sources this file BEFORE loading its libraries, so a fresh R
# installation only needs:  Rscript scripts/<script>.R
R_PACKAGES <- c("tidyverse", "readxl", "patchwork", "scales", "lubridate", "igraph",
                "ggrepel", "sf", "rnaturalearth", "rnaturalearthdata", "geodata",
                "ape", "phangorn")
ensure_packages <- function(pkgs = R_PACKAGES) {
  repos <- c(CRAN = "https://cloud.r-project.org")
  # check installed-ness WITHOUT loading the package (loading, then reinstalling, corrupts the session)
  is_missing <- function(p) !nzchar(vapply(p, function(x) system.file(package = x), ""))
  miss <- pkgs[is_missing(pkgs)]
  if (length(miss)) {
    message("Installing missing R packages: ", paste(miss, collapse = ", "))
    # If R comes from conda/mamba, install the pre-built conda-forge binaries. Building sf, terra,
    # tidyverse etc. from source needs system libraries (GDAL, GEOS, PROJ, udunits, libxml2, ...)
    # that a conda R does not have.
    prefix <- normalizePath(file.path(R.home(), "..", ".."), mustWork = FALSE)
    conda_exe <- Sys.which("conda")
    if (!nzchar(conda_exe)) conda_exe <- Sys.which(file.path(prefix, "bin", "conda"))
    if (dir.exists(file.path(prefix, "conda-meta")) && nzchar(conda_exe)) {
      cf <- paste0("r-", tolower(gsub("[._]", "-", miss)))
      message("conda R detected: installing ", paste(cf, collapse = " "), " from conda-forge")
      # proj-data / gdal data files are needed by sf at run time (missing -> "PROJ: proj_create_from_database failed")
      system2(conda_exe, c("install", "-y", "-p", shQuote(prefix), "-c", "conda-forge",
                           cf, "proj", "proj-data", "gdal", "libgdal-core"))
      miss <- pkgs[is_missing(pkgs)]
      if (length(miss)) stop("conda could not install: ", paste(miss, collapse = ", "),
          ". Try the clean environment instead:  conda env create -f environment.yml && conda activate kleb-vaccine",
          call. = FALSE)   # do not fall back to a source build inside conda R: it fails
    }
    # otherwise (system R / RStudio): CRAN. On Linux you may first need system libraries,
    # e.g. Ubuntu: sudo apt install libgdal-dev libgeos-dev libproj-dev libudunits2-dev libxml2-dev
    #              libfontconfig1-dev libfreetype6-dev libharfbuzz-dev libfribidi-dev libuv1-dev cmake
    if (length(miss)) install.packages(miss, repos = repos)
  }
  # state boundaries for the Fig 3d map (not on CRAN)
  if (!requireNamespace("rnaturalearthhires", quietly = TRUE))
    try(install.packages("rnaturalearthhires", repos = c("https://ropensci.r-universe.dev", repos)), silent = TRUE)
  still <- pkgs[is_missing(pkgs)]
  if (length(still)) stop("Could not install: ", paste(still, collapse = ", "),
                          ". See README ('Software') for a one-line conda install.", call. = FALSE)
}
ensure_packages()
{ # make sure PROJ / GDAL find their data in a conda installation
  prefix <- normalizePath(file.path(R.home(), "..", ".."), mustWork = FALSE)
  if (dir.exists(file.path(prefix, "conda-meta"))) {
    if (dir.exists(file.path(prefix, "share", "proj"))) Sys.setenv(PROJ_DATA = file.path(prefix, "share", "proj"), PROJ_LIB = file.path(prefix, "share", "proj"))
    if (dir.exists(file.path(prefix, "share", "gdal"))) Sys.setenv(GDAL_DATA = file.path(prefix, "share", "gdal"))
  }
}

# ---- Reproducibility ---------------------------------------------------------
SEED <- 2026            # random seed used for every bootstrap / permutation in the paper
BOOT_SEED <- SEED       # (Fig 2 and Fig 3 scripts use this name)

# ---- Inputs (data/) ----------------------------------------------------------
DATA_DIR    <- "data"
PATH_XLSX   <- file.path(DATA_DIR, "neo_isolates_vaccine_paper.xlsx")   # Sheet1 neonatal, Sheet2 background, Sheet4 ID->ST
PATH_PW     <- file.path(DATA_DIR, "pathogenwatch_difference-matrix.csv")  # neonatal Pathogenwatch SNV matrix
PATH_SNIPPY <- file.path(DATA_DIR, "neo_vac_core_snp_dists.csv")           # snp-dists on the neonatal Snippy core alignment
PATH_META   <- file.path(DATA_DIR, "TE_metadata.csv")                      # id, year, month, day, site, st

# ---- Outputs (results/), named by manuscript number --------------------------
RESULTS_DIR <- "results"

# ---- Python pipeline outputs read by script 05 -------------------------------
# produced by scripts/pipeline/02_run_gubbins_by_lineage.py (stages rerun-noref, collect)
GUBBINS_NOREF_DIR  <- file.path(RESULTS_DIR, "pipeline", "bactinspector_analysis_noref")
GUBBINS_MASKED_DIR <- file.path(RESULTS_DIR, "pipeline", "bactinspector_analysis_noref_cpsmask")

# ---- The 20-locus "top 8 per region" vaccine set (Stanton et al.) ------------
# Defined ONCE here; every script uses it.
# !! Transcribed from the published figure. Verify against the S4 Table of
# !! Stanton et al. before release; if it changes, ALL results must be regenerated.
VACCINE_KL <- c("KL2","KL102","KL25","KL15","KL62","KL30","KL10","KL17","KL23",
                "KL51","KL112","KL39","KL149","KL64","KL48","KL28","KL8","KL81",
                "KL116","KL53")
TOP8_KL <- VACCINE_KL   # alias used by scripts 04 and 05
stopifnot(length(VACCINE_KL) == 20, !anyDuplicated(VACCINE_KL))

# ---- Helpers -----------------------------------------------------------------
# Stop with a clear message (instead of silently skipping an analysis).
require_file <- function(path, what = "input") {
  if (!file.exists(path))
    stop(sprintf("Missing %s: '%s'. See README.md ('Inputs') for how to obtain or generate it.", what, path),
         call. = FALSE)
  invisible(path)
}
make_outdir <- function(sub) {
  d <- file.path(RESULTS_DIR, sub)
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  d
}
