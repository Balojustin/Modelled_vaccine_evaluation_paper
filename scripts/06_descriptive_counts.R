###############################################################################
# Descriptive counts quoted in the Results text (not produced by scripts 01-05)
#
#   - isolates, sites, states, regions
#   - isolates and predicted coverage by study and by collection period
#   - ESBL / carbapenemase carriage and the main acquired genes
#   - most frequent STs and K loci; number of singleton STs
#   - region x study table
#   - cluster-size summary (reads results/fig3_vaccine_coverage/SuppTable2_isolates_in_clusters.csv,
#     so run 03_fig3_vaccine_coverage.R first)
#
# Output: results/descriptive_counts/descriptive_counts.txt (+ CSV tables)
# Run from the repository root:  Rscript scripts/06_descriptive_counts.R
###############################################################################
source("scripts/00_config.R")   # installs any missing R packages, sets seed/paths
suppressPackageStartupMessages({ library(tidyverse); library(readxl) })
source("scripts/00_config.R")
require_file(PATH_XLSX, "isolate spreadsheet")
CLUSTER_CSV <- file.path(RESULTS_DIR, "fig3_vaccine_coverage", "SuppTable2_isolates_in_clusters.csv")
require_file(CLUSTER_CSV, "cluster list (run scripts/03_fig3_vaccine_coverage.R first)")
OUTDIR <- make_outdir("descriptive_counts")

ST_COL   <- "klebsiella_pneumo_complex__mlst__ST"
KL_COL   <- "klebsiella_pneumo_complex__kaptive__K_locus"
ESBL_COL <- "klebsiella_pneumo_complex__amr__Bla_ESBL_acquired"
CARB_COL <- "klebsiella_pneumo_complex__amr__Bla_Carb_acquired"

x <- read_excel(PATH_XLSX, sheet = 1) %>%
  mutate(Study = str_squish(Study),                       # "BARNARDS " has a trailing space in the raw table
         KL = .data[[KL_COL]], ST = .data[[ST_COL]],
         covered = KL %in% VACCINE_KL,
         esbl = !is.na(.data[[ESBL_COL]]) & .data[[ESBL_COL]] != "-",
         carb = !is.na(.data[[CARB_COL]]) & .data[[CARB_COL]] != "-")
stopifnot(nrow(x) == 183)

has_gene <- function(col, gene)
  str_detect(coalesce(col, ""), paste0("(^|[;,])", gene, "[*?^]*([;,]|$)"))
pct <- function(k, n) sprintf("%d/%d (%.1f%%)", k, n, 100 * k / n)

lines <- character()
add <- function(...) lines <<- c(lines, paste0(...))
sec <- function(t) add("\n== ", t, " ==")

sec("Collection")
add("Isolates: ", nrow(x), "; sites: ", n_distinct(x$Site), "; states: ", n_distinct(x$State),
    "; regions: ", n_distinct(x$Region))
add("Years: ", min(x$`Collection year`, na.rm = TRUE), "-", max(x$`Collection year`, na.rm = TRUE))
add("Host tissue: ", paste(names(table(x$`Host tissue`)), table(x$`Host tissue`), collapse = "; "))

sec("Vaccine-set coverage (point estimates, raw count; intervals come from script 03)")
add("All isolates: ", pct(sum(x$covered), nrow(x)))
cov_by <- function(g) x %>% group_by(across(all_of(g))) %>%
  summarise(n = n(), covered = sum(covered), pct = round(100 * covered / n, 1), .groups = "drop")
by_study  <- cov_by("Study");              print(by_study)
by_period <- cov_by("Collection period");  print(by_period)
by_region <- cov_by("Region");             print(by_region)
by_site   <- cov_by("Site");               print(by_site)
write_csv(by_study,  file.path(OUTDIR, "coverage_by_study.csv"))
write_csv(by_period, file.path(OUTDIR, "coverage_by_period.csv"))
write_csv(by_region, file.path(OUTDIR, "coverage_by_region.csv"))
write_csv(by_site,   file.path(OUTDIR, "coverage_by_site.csv"))
for (i in seq_len(nrow(by_study)))  add("Study ", by_study$Study[i], ": ", pct(by_study$covered[i], by_study$n[i]))
for (i in seq_len(nrow(by_period))) add("Period ", by_period$`Collection period`[i], ": ", pct(by_period$covered[i], by_period$n[i]))

sec("Resistance genes")
add("ESBL gene carriers: ", pct(sum(x$esbl), nrow(x)))
add("Carbapenemase gene carriers: ", pct(sum(x$carb), nrow(x)))
for (g in c("CTX-M-15")) add(g, ": ", sum(has_gene(x[[ESBL_COL]], g)))
for (g in c("NDM-1", "NDM-5", "NDM-7", "OXA-181", "OXA-48")) add(g, ": ", sum(has_gene(x[[CARB_COL]], g)))

sec("Lineages and capsule types")
st_tab <- x %>% count(ST, sort = TRUE); kl_tab <- x %>% count(KL, sort = TRUE)
write_csv(st_tab, file.path(OUTDIR, "ST_counts.csv")); write_csv(kl_tab, file.path(OUTDIR, "KL_counts.csv"))
add("Distinct STs: ", nrow(st_tab), "; singleton STs: ", sum(st_tab$n == 1))
add("Top STs: ", paste(sprintf("%s (%d)", head(st_tab$ST, 8), head(st_tab$n, 8)), collapse = ", "))
add("Distinct K loci: ", nrow(kl_tab))
add("Top K loci: ", paste(sprintf("%s (%d)", head(kl_tab$KL, 8), head(kl_tab$n, 8)), collapse = ", "))
add("Untypeable / no K locus call: ", sum(is.na(x$KL) | x$KL %in% c("unknown", "Unknown", "-", "NK")))

sec("Region x study")
rs <- x %>% count(Region, Study) %>% pivot_wider(names_from = Study, values_from = n, values_fill = 0)
print(rs); write_csv(rs, file.path(OUTDIR, "region_by_study.csv"))

sec("Clusters (primary rule: same site, PW <= 10 SNVs, <= 28 days)")
cl <- read_csv(CLUSTER_CSV, show_col_types = FALSE)
cs <- cl %>% distinct(cluster_id, cluster_size)
add("Isolates in clusters: ", nrow(cl), " of ", nrow(x), " (", sprintf("%.1f%%", 100 * nrow(cl) / nrow(x)), ")")
add("Multi-isolate clusters: ", nrow(cs), "; size range ", min(cs$cluster_size), "-", max(cs$cluster_size),
    "; median ", median(cs$cluster_size))
add("Sites with clusters: ", n_distinct(cl$site))
add("Independent units after cluster adjustment: ", nrow(x) - nrow(cl) + nrow(cs))

writeLines(lines, file.path(OUTDIR, "descriptive_counts.txt"))
cat(lines, sep = "\n")
