###############################################################################
# Figure 5: National lineage context for the neonatal isolates
#
# Questions
#   A. Are the neonatal lineages (ST) and K loci found in the Nigerian
#      background collection?                                      -> Fig 5a
#   B. Is the neonatal set a random subset of the background?
#      Observed neonatal diversity and vaccine coverage are compared with
#      random draws of the same size from the background
#      (national, and within regions with enough background genomes).
#                                                                   -> Fig 5b
#      Which lineages / K loci are over- or under-represented?      -> Fig 5c
#   C. Exploratory: do recombination and capsule switching help explain K
#      diversity within lineages?                                   -> Fig 5d-5j
#      Fig 5d (K diversity per lineage) needs only the spreadsheet; 5e needs
#      Gubbins r/m values per lineage and, optionally, per-lineage trees and
#      Gubbins GFF files (see the OPTIONAL INPUTS block in the config).
#
# Inputs: the spreadsheet (neonatal = sheet 1, background = sheet 2); for the
# cluster-adjusted comparisons also the neonatal Pathogenwatch matrix and
# TE_metadata.csv (same cluster rule as the Fig 2 and Fig 4 scripts).
# Outputs: figures (PNG + PDF) and Fig5_summary.txt.
###############################################################################

source("scripts/00_config.R")   # installs any missing R packages, sets seed/paths
suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(lubridate)
  library(igraph)
  library(patchwork)
  library(scales)
})

# ----------------------------- CONFIG ---------------------------------------
source("scripts/00_config.R")   # seed, paths, TOP8_KL (shared)
for (f in c(PATH_XLSX, PATH_PW, PATH_META)) require_file(f)
SHEET_NEO   <- 1
SHEET_BG    <- 2
OUTDIR      <- make_outdir("fig5_lineage_context")

PW_THRESHOLD <- 10
TIME_WINDOW  <- 28

# Background used as the null population:
#   "human_infection"        Clinical significance == "Infection"   (default)
#   "all_excl_neonatal_ward" everything except neonatal-ward environmental isolates
#   "all"                    every background genome
BG_NULL <- "human_infection"

N_NULL          <- 100000   # random draws per comparison
MIN_REGION_N    <- 20     # a region gets its own matched comparison if the
MIN_BG_RATIO    <- 2      #   neonatal set has >= MIN_REGION_N isolates there and the
                          #   null pool has >= MIN_BG_RATIO x that many genomes
MIN_N_PRESENCE  <- 3      # Fig 5a: STs / loci shown (neonatal isolates)
MIN_N_ENRICH    <- 4      # Fig 5c: STs / loci tested (neonatal isolates)
MIN_LINEAGE_N   <- 11     # Fig 5d/e: lineages with >= this many genomes
RARE_N          <- 10     # rarefaction size for K-locus richness per lineage

# TOP8_KL (= VACCINE_KL, Stanton et al.) is defined in scripts/00_config.R

ST_COL <- "klebsiella_pneumo_complex__mlst__ST"
KL_COL <- "klebsiella_pneumo_complex__kaptive__K_locus"

# ---- OPTIONAL INPUTS for the recombination / switching analysis (Fig 5e) ----
# CSV with one row per lineage: lineage (e.g. "ST15"), r_m (Gubbins r/m for a
# lineage-specific run). Leave NULL to skip. Check the column names that your
# Gubbins version writes before computing r/m.
LINEAGE_RM_CSV <- file.path(GUBBINS_NOREF_DIR, "lineage_rm.csv")
# Directory of per-lineage trees named <lineage>.nwk whose tip labels are the
# isolate IDs (neonatal Names / background ID); minimum-change counts are
# estimated by Fitch parsimony (needs ape and phangorn). Leave NULL to skip.
TREE_DIR       <- file.path(GUBBINS_NOREF_DIR, "trees")
# Directory with <lineage>/gubbins.recombination_predictions.gff files and the
# capsule-locus (cps) coordinates in the alignment used for Gubbins; used to
# flag isolates whose KL differs from the lineage majority KL. Leave NULL to skip.
GUBBINS_DIR    <- GUBBINS_NOREF_DIR
CPS_START      <- NA_integer_
CPS_END        <- NA_integer_
# Alternatively, the cps_recombinant_taxa.csv written by run_gubbins_by_lineage.py
# --stage collect (columns lineage, taxon; tip labels already matched to isolate IDs).
CPS_TAXA_CSV   <- file.path(GUBBINS_NOREF_DIR, "cps_recombinant_taxa.csv")
# cps_blocks.csv from --stage collect (one row per recombination block overlapping the cps):
# used for the block counts in Fig 5f and the block map (Fig 5j). NULL = use cps_blocks_subclade from lineage_rm.csv.
CPS_BLOCKS_CSV <- file.path(GUBBINS_NOREF_DIR, "cps_blocks.csv")
MIN_BLOCK_BP   <- 1000     # sub-clade blocks shorter than this are not counted as capsule events
FLANK_BP       <- 60000    # window shown either side of the capsule locus in Fig 5j
# lineage_rm.csv from the capsule-masked rerun (run_gubbins_by_lineage.py --stage rerun-noref --mask-cps, then
# --stage collect on <results-root>_noref_cpsmask). NULL = skip the masked-r/m panels (Fig 5h, 5i).
LINEAGE_RM_MASKED_CSV <- file.path(GUBBINS_MASKED_DIR, "lineage_rm.csv")
# The paper's results use all of these. Fail loudly rather than silently dropping panels.
# (Set environment variable ALLOW_MISSING_RECOMBINATION=1 to run the spreadsheet-only parts.)
if (Sys.getenv("ALLOW_MISSING_RECOMBINATION") != "1") {
  require_file(LINEAGE_RM_CSV, "Gubbins r/m table (lineage_rm.csv; run the pipeline, README step 2)")
  require_file(CPS_BLOCKS_CSV, "capsule recombination blocks (cps_blocks.csv)")
  require_file(CPS_TAXA_CSV, "capsule recombinant taxa (cps_recombinant_taxa.csv)")
  require_file(LINEAGE_RM_MASKED_CSV, "capsule-masked r/m table (lineage_rm.csv from the --mask-cps rerun)")
  if (!dir.exists(TREE_DIR)) stop("Missing lineage tree directory: ", TREE_DIR, call. = FALSE)
  for (pk in c("ape", "phangorn")) if (!requireNamespace(pk, quietly = TRUE)) stop("Package '", pk, "' is required (K-switch counts).")
} else {
  LINEAGE_RM_CSV <- CPS_BLOCKS_CSV <- CPS_TAXA_CSV <- LINEAGE_RM_MASKED_CSV <- TREE_DIR <- GUBBINS_DIR <- NULL
}

dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
theme_set(theme_bw(base_size = 11) +
            theme(panel.grid.minor = element_blank(),
                  plot.title = element_text(face = "bold", size = 10.5),
                  plot.subtitle = element_text(size = 8.5)))
# Axis text and labels: black and slightly larger
theme_update(axis.text    = element_text(colour = "black", size = 10.5),
             axis.title   = element_text(colour = "black", size = 12.5),
             strip.text   = element_text(colour = "black", size = 10),
             legend.text  = element_text(colour = "black", size = 10),
             legend.title = element_text(colour = "black", size = 10.5))

save_fig <- function(p, name, w, h) {
  ggsave(file.path(OUTDIR, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(OUTDIR, paste0(name, ".pdf")), p, width = w, height = h)
}

# ------------------------- 0. HELPERS ---------------------------------------
read_dist <- function(path) {
  df <- read_csv(path, show_col_types = FALSE)
  names(df)[1] <- "Name"
  m <- as.matrix(df[, -1]); rownames(m) <- df$Name
  storage.mode(m) <- "numeric"; m
}
clean_kl <- function(k) {
  if_else(is.na(k) | str_detect(tolower(k), "unknown|untypeable|^-$"), "Untypeable", as.character(k))
}
pc    <- function(x, d = 1) sprintf(paste0("%.", d, "f"), 100 * x)
fmt_p <- function(p) ifelse(p < 0.001, "< 0.001", sprintf("%.3f", p))

h       <- function(x, ch = "=") c(x, strrep(ch, nchar(x)), "")
para    <- function(...) c(strwrap(paste0(...), width = 100), "")
bullets <- function(...) {
  c(unlist(purrr::map(c(...), ~ strwrap(.x, width = 100, initial = "- ", prefix = "  "))), "")
}
txt_table <- function(df) {
  df <- df %>% mutate(across(everything(), as.character))
  w <- purrr::map_int(seq_along(df), function(j) max(nchar(c(names(df)[j], df[[j]]), type = "width")))
  pad <- function(v, wj) str_pad(v, wj, side = "right")
  header <- paste(purrr::map_chr(seq_along(df), function(j) pad(names(df)[j], w[j])), collapse = "  ")
  rule   <- paste(purrr::map_chr(w, function(wj) strrep("-", wj)), collapse = "  ")
  rows   <- purrr::map_chr(seq_len(nrow(df)), function(i)
    paste(purrr::map_chr(seq_along(df), function(j) pad(df[[j]][i], w[j])), collapse = "  "))
  c(header, rule, rows, "")
}

# ------------------------- 1. LOAD DATA -------------------------------------
raw_neo <- read_excel(PATH_XLSX, sheet = SHEET_NEO)
raw_bg  <- read_excel(PATH_XLSX, sheet = SHEET_BG)

period_lab <- function(p) if_else(str_detect(as.character(p), "1"), "Period 1 (2016-2020)", "Period 2 (2021-2026)")

neo <- raw_neo %>% transmute(
  id = as.character(Names), run = as.character(`Run accession`),
  ST = as.character(.data[[ST_COL]]), KL = clean_kl(.data[[KL_COL]]),
  region = trimws(as.character(Region)), site = as.character(Site),
  period = period_lab(`Collection period`))

bg <- raw_bg %>% transmute(
  id = as.character(ID),
  ST = as.character(.data[[ST_COL]]), KL = clean_kl(.data[[KL_COL]]),
  region = trimws(as.character(Region)), site = as.character(Site),
  period = period_lab(`Collection period`),
  sample = as.character(Sample), clin = as.character(`Clinical significance`)) %>%
  mutate(source = case_when(
    str_detect(coalesce(sample, ""), regex("neonatal ward", ignore_case = TRUE)) ~ "Neonatal-ward environment",
    clin %in% "Infection"    ~ "Human infection",
    clin %in% "Colonisation" ~ "Colonisation",
    TRUE                     ~ "Other"))

pool <- switch(BG_NULL,
  human_infection        = bg %>% filter(source == "Human infection"),
  all_excl_neonatal_ward = bg %>% filter(source != "Neonatal-ward environment"),
  all                    = bg,
  stop("BG_NULL must be human_infection, all_excl_neonatal_ward or all"))
message("Neonatal isolates: ", nrow(neo), "; background genomes: ", nrow(bg),
        "; null pool (", BG_NULL, "): ", nrow(pool))

# Clusters for the neonatal set (cluster-adjusted comparisons)
neo$cluster <- NA_integer_
neo$date <- as.Date(NA)
neo$tip_id <- neo$id        # alignment / tree tip label (set from the PW matrix IDs below)
have_clusters <- TRUE   # PW matrix and TE_metadata are required (checked above)
if (have_clusters) {
  PW0 <- read_dist(PATH_PW); ids0 <- rownames(PW0)
  te <- read_csv(PATH_META, show_col_types = FALSE); names(te) <- tolower(names(te))
  te <- te %>% mutate(date = make_date(year, month, day)) %>% select(id, date, site_te = site)
  neo$pw_id <- case_when(neo$id %in% ids0 ~ neo$id, neo$run %in% ids0 ~ neo$run, TRUE ~ NA_character_)
  stopifnot(!anyNA(neo$pw_id), !anyDuplicated(neo$pw_id))
  ids <- sort(neo$pw_id); PW <- PW0[ids, ids]      # ignores extra rows such as a reference
  neo <- neo[match(ids, neo$pw_id), ]
  neo$tip_id <- neo$pw_id    # snippy / Pathogenwatch IDs are the alignment IDs used for trees
  tm  <- te[match(ids, te$id), ]
  neo$date <- tm$date; neo$site_te <- tm$site_te
  same_site <- outer(neo$site_te, neo$site_te, "==")
  day_gap   <- abs(outer(as.numeric(neo$date), as.numeric(neo$date), "-"))
  A <- (PW <= PW_THRESHOLD) & same_site & !is.na(day_gap) & day_gap <= TIME_WINDOW
  diag(A) <- FALSE
  neo$cluster <- as.integer(components(graph_from_adjacency_matrix(A * 1, mode = "undirected"))$membership)
  neo_adj <- neo %>% arrange(date, id) %>% group_by(cluster) %>% slice(1) %>% ungroup()
  message("Cluster-adjusted neonatal set: ", nrow(neo_adj), " of ", nrow(neo), " isolates.")
} else {
  neo_adj <- NULL
  message("Pathogenwatch matrix or TE_metadata not found: cluster-adjusted comparisons skipped.")
}

# Integer codes for fast resampling
st_levels <- sort(unique(c(neo$ST, bg$ST))); kl_levels <- sort(unique(c(neo$KL, bg$KL)))
add_codes <- function(d) d %>% mutate(st_i = match(ST, st_levels), kl_i = match(KL, kl_levels),
                                      cov = KL %in% TOP8_KL)
neo <- add_codes(neo); bg <- add_codes(bg); pool <- add_codes(pool)
if (!is.null(neo_adj)) neo_adj <- add_codes(neo_adj)

# ------------------------- 2. FIG 5a: PRESENCE IN THE BACKGROUND ------------
bg_p1 <- bg %>% filter(period == "Period 1 (2016-2020)")
bg_p2 <- bg %>% filter(period == "Period 2 (2021-2026)")
presence_cat <- function(x, v1, v2, v) {
  case_when(x %in% v1 ~ "In background, Period 1",
            x %in% v2 ~ "In background, Period 2 only",
            TRUE      ~ "Not in background")
}
cat_levels <- c("In background, Period 1", "In background, Period 2 only", "Not in background")
pres_long <- bind_rows(
  neo %>% transmute(period, level = "Sequence type", cat = presence_cat(ST, bg_p1$ST, bg_p2$ST)),
  neo %>% transmute(period, level = "K locus",       cat = presence_cat(KL, bg_p1$KL, bg_p2$KL))) %>%
  count(period, level, cat) %>%
  group_by(period, level) %>% mutate(share = n / sum(n)) %>% ungroup() %>%
  mutate(cat = factor(cat, cat_levels), level = factor(level, c("Sequence type", "K locus")))

p5a1 <- ggplot(pres_long, aes(level, share, fill = cat)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = ifelse(share > 0.03, sprintf("%d (%s%%)", n, pc(share, 0)), "")),
            position = position_stack(vjust = 0.5), size = 3, colour = "white") +
  facet_wrap(~ period, nrow = 1) +
  scale_fill_manual(values = c("#0072B2", "#56B4E9", "#D55E00"), name = NULL) +
  scale_y_continuous(labels = percent_format(), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Neonatal isolates",
       title = "a. Are the neonatal lineages and K loci in the national background?",
       subtitle = "Each neonatal isolate is classified by whether its ST / K locus occurs in background genomes of Period 1, only Period 2, or neither") +
  theme(legend.position = "bottom")

dumbbell <- function(neo_counts, bg_counts, item_col, title, subtitle) {
  d <- neo_counts %>% filter(n_neo >= MIN_N_PRESENCE) %>%
    left_join(bg_counts, by = item_col) %>% mutate(n_bg = replace_na(n_bg, 0)) %>%
    arrange(n_neo, desc(item)) %>% mutate(item = factor(item, levels = unique(item)))
  ggplot(d, aes(y = item)) +
    geom_segment(aes(x = n_bg, xend = n_neo, yend = item), colour = "grey75") +
    geom_point(aes(x = n_bg, colour = "Background genomes"), size = 2.4) +
    geom_point(aes(x = n_neo, colour = "Neonatal isolates"), size = 2.4) +
    geom_text(data = filter(d, n_bg == 0), aes(x = 0, label = "absent"), hjust = 1.6, size = 3.3,
              colour = "black") +
    scale_colour_manual(values = c("Background genomes" = "grey45", "Neonatal isolates" = "#0072B2"), name = NULL) +
    scale_x_continuous(trans = pseudo_log_trans(base = 10), breaks = c(0, 1, 3, 10, 30, 100, 300),
                       expand = expansion(mult = c(0.12, 0.05))) +
    labs(x = "Genomes (pseudo-log scale)", y = NULL, title = title, subtitle = subtitle) +
    theme(legend.position = "bottom", panel.grid.major.y = element_line(colour = "grey93"))
}
st_neo <- neo %>% count(ST, name = "n_neo") %>% rename(item = ST)
st_bg  <- bg  %>% count(ST, name = "n_bg")  %>% rename(item = ST)
kl_neo <- neo %>% count(KL, name = "n_neo") %>% rename(item = KL)
kl_bg  <- bg  %>% count(KL, name = "n_bg")  %>% rename(item = KL)
p5a2 <- dumbbell(st_neo, st_bg, "item",
                 "Sequence types", sprintf("Neonatal STs with >= %d isolates", MIN_N_PRESENCE))
p5a3 <- dumbbell(kl_neo, kl_bg, "item", "K loci", sprintf("Neonatal K loci with >= %d isolates", MIN_N_PRESENCE))
fig5a <- p5a1 / (p5a2 | p5a3) + plot_layout(heights = c(1, 2.2))
n_rows_a <- max(sum(st_neo$n_neo >= MIN_N_PRESENCE), sum(kl_neo$n_neo >= MIN_N_PRESENCE))
save_fig(fig5a, "SuppFig4a_presence_in_background", 12, max(8, 0.22 * n_rows_a + 5))

# ------------------------- 3. FIG 5b: IS THE NEONATAL SET A RANDOM SUBSET? --
stat_fun <- function(st_i, kl_i, cov) {
  ts <- tabulate(st_i); ts <- ts[ts > 0]; tk <- tabulate(kl_i); tk <- tk[tk > 0]
  ps <- ts / sum(ts); pk <- tk / sum(tk)
  c("ST richness" = length(ts), "ST Shannon" = -sum(ps * log(ps)),
    "K-locus richness" = length(tk), "K-locus Shannon" = -sum(pk * log(pk)),
    "Top-8-per-region coverage (%)" = 100 * mean(cov))
}

comparisons <- list(
  "National (all isolates)" = list(neo = neo, pool = pool))
if (!is.null(neo_adj)) comparisons[["National (cluster-adjusted)"]] <- list(neo = neo_adj, pool = pool)
reg_n <- neo %>% count(region, name = "n_neo") %>%
  left_join(pool %>% count(region, name = "n_pool"), by = "region") %>% mutate(n_pool = replace_na(n_pool, 0))
eligible <- reg_n %>% filter(n_neo >= MIN_REGION_N, n_pool >= MIN_BG_RATIO * n_neo) %>% pull(region)
message("Regions with a matched comparison: ", ifelse(length(eligible) == 0, "none", paste(eligible, collapse = ", ")))
for (r in eligible) {
  comparisons[[paste0(r, " (all isolates)")]] <- list(neo = filter(neo, region == r), pool = filter(pool, region == r))
  if (!is.null(neo_adj) && nrow(filter(neo_adj, region == r)) >= 10 &&
      nrow(filter(pool, region == r)) >= nrow(filter(neo_adj, region == r))) {
    comparisons[[paste0(r, " (cluster-adjusted)")]] <- list(neo = filter(neo_adj, region == r), pool = filter(pool, region == r))
  }
}

set.seed(SEED)
null_list <- purrr::imap(comparisons, function(cp, nm) {
  n <- nrow(cp$neo)
  obs <- stat_fun(cp$neo$st_i, cp$neo$kl_i, cp$neo$cov)
  nul <- t(replicate(N_NULL, {
    idx <- sample.int(nrow(cp$pool), n)
    stat_fun(cp$pool$st_i[idx], cp$pool$kl_i[idx], cp$pool$cov[idx])
  }))
  list(n = n, pool_n = nrow(cp$pool), obs = obs, null = nul)
})

test_tab <- purrr::imap_dfr(null_list, function(r, nm) {
  purrr::map_dfr(names(r$obs), function(s) {
    nv <- r$null[, s]; o <- r$obs[[s]]
    tibble(comparison = nm, n_neonatal = r$n, n_pool = r$pool_n, statistic = s, observed = o,
           null_mean = mean(nv), null_lo = as.numeric(quantile(nv, 0.025)), null_hi = as.numeric(quantile(nv, 0.975)),
           z = (o - mean(nv)) / sd(nv),
           p = min(1, 2 * min((1 + sum(nv <= o)) / (1 + N_NULL), (1 + sum(nv >= o)) / (1 + N_NULL))))
  })
}) %>% mutate(comparison = factor(comparison, names(comparisons)),
              statistic = factor(statistic, c("ST richness", "ST Shannon", "K-locus richness",
                                              "K-locus Shannon", "Top-8-per-region coverage (%)")),
              sig = p < 0.05)

p5b1 <- ggplot(test_tab, aes(z, fct_rev(statistic), colour = comparison, shape = sig, group = comparison)) +
  annotate("rect", xmin = -1.96, xmax = 1.96, ymin = -Inf, ymax = Inf, fill = "grey90", alpha = 0.6) +
  geom_vline(xintercept = 0, colour = "grey50") +
  geom_point(position = position_dodge(width = 0.7), size = 2.8) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), labels = c(`TRUE` = "p < 0.05", `FALSE` = "p >= 0.05"), name = NULL) +
  scale_colour_brewer(palette = "Dark2", name = NULL) +
  labs(x = "Observed minus random-draw mean, in SDs of the random draws (grey band = 95% of random draws)",
       y = NULL,
       title = "b. Is the neonatal set a random subset of the background?",
       subtitle = sprintf("%d random draws per comparison from the null pool (%s); negative = neonatal less diverse / lower coverage than random",
                          N_NULL, BG_NULL)) +
  theme(legend.position = "bottom", panel.grid.major.y = element_line(colour = "grey93")) +
  guides(colour = guide_legend(ncol = 2))

null_long <- purrr::imap_dfr(null_list, function(r, nm) {
  as_tibble(r$null) %>% pivot_longer(everything(), names_to = "statistic", values_to = "value") %>%
    mutate(comparison = nm)
}) %>% mutate(comparison = factor(comparison, names(comparisons)),
              statistic = factor(statistic, levels(test_tab$statistic)))
p5b2 <- ggplot(null_long, aes(value)) +
  geom_histogram(bins = 30, fill = "grey70", colour = "white") +
  geom_vline(data = test_tab, aes(xintercept = observed), colour = "#0072B2", linewidth = 0.9) +
  facet_grid(comparison ~ statistic, scales = "free") +
  labs(x = NULL, y = "Random draws", title = "Random-draw distributions (grey) and the observed neonatal value (blue line)") +
  theme(strip.text = element_text(size = 9))

# Table 1 = test_tab (below); the z-score plot is an extra
write_csv(test_tab, file.path(OUTDIR, "Extra_Table1_random_subset_test_raw.csv"))   # unformatted; formatted Table 1 is written below
save_fig(p5b1, "Extra_Table1_random_subset_zscores", 10, 5.5)
save_fig(p5b2, "Extra_Table1_null_distributions", 15, 2 + 1.7 * length(comparisons))

# ------------------------- 4. FIG 5c: OVER- AND UNDER-REPRESENTED LINEAGES --
enrich_one <- function(neo_d, pool_d, col, type, cmp_name) {
  nN <- nrow(neo_d); nP <- nrow(pool_d)
  a_tab <- neo_d %>% count(item = .data[[col]], name = "a") %>% filter(a >= MIN_N_ENRICH)
  if (nrow(a_tab) == 0) return(NULL)
  c_tab <- pool_d %>% count(item = .data[[col]], name = "c")
  a_tab %>% left_join(c_tab, by = "item") %>%
    mutate(c = replace_na(c, 0L), b = nN - a, d = nP - c,
           p = purrr::pmap_dbl(list(a, b, c, d), function(a, b, c, d)
             fisher.test(matrix(c(a, b, c, d), 2, byrow = TRUE))$p.value),
           or = ((a + .5) * (d + .5)) / ((b + .5) * (c + .5)),
           se = sqrt(1 / (a + .5) + 1 / (b + .5) + 1 / (c + .5) + 1 / (d + .5)),
           lo = exp(log(or) - 1.96 * se), hi = exp(log(or) + 1.96 * se),
           q = p.adjust(p, "BH"), type = type, comparison = cmp_name)
}
enrich_tab <- purrr::imap_dfr(comparisons, function(cp, nm) {
  bind_rows(enrich_one(cp$neo, cp$pool, "ST", "Sequence type", nm),
            enrich_one(cp$neo, cp$pool, "KL", "K locus", nm))
}) %>%
  mutate(comparison = factor(comparison, names(comparisons)),
         direction = case_when(q < 0.05 & or > 1 ~ "More frequent in neonatal (q < 0.05)",
                               q < 0.05 & or < 1 ~ "Less frequent in neonatal (q < 0.05)",
                               TRUE ~ "Not significant"),
         label = sprintf("%s (%d vs %d)", item, a, c))

p5c <- enrich_tab %>%
  group_by(comparison, type) %>% arrange(or, .by_group = TRUE) %>% ungroup() %>%
  mutate(label = factor(paste(comparison, type, label), levels = unique(paste(comparison, type, label)))) %>%
  ggplot(aes(or, label, colour = direction)) +
  geom_vline(xintercept = 1, colour = "grey50") +
  geom_linerange(aes(xmin = lo, xmax = hi), orientation = "y", linewidth = 0.5) +
  geom_point(size = 2) +
  facet_grid(type ~ comparison, scales = "free_y", space = "free_y") +
  scale_x_log10() +
  scale_y_discrete(labels = function(x) str_remove(x, "^.*? (Sequence type|K locus) ")) +
  scale_colour_manual(values = c("More frequent in neonatal (q < 0.05)" = "#D55E00",
                                 "Less frequent in neonatal (q < 0.05)" = "#0072B2",
                                 "Not significant" = "grey55"), name = NULL) +
  labs(x = "Odds ratio, neonatal versus null pool (log scale; Haldane-corrected, Wald 95% CI)", y = NULL,
       title = "c. Lineages and K loci over- or under-represented in neonatal isolates",
       subtitle = sprintf("Labels: item (neonatal n vs pool n); items with >= %d neonatal isolates; Fisher exact p, Benjamini-Hochberg q within each panel",
                          MIN_N_ENRICH)) +
  theme(legend.position = "bottom", strip.text = element_text(size = 9.5),
        axis.text.y = element_text(size = 8.5))
write_csv(enrich_tab, file.path(OUTDIR, "Extra_SuppTable4_all_items_raw.csv"))   # every tested item, unformatted; formatted Suppl Table 4 is written below
save_fig(p5c, "SuppFig4b_enrichment_vs_background", 4 + 3.6 * length(comparisons),
         max(7, 0.19 * nrow(enrich_tab) / length(comparisons) * 1.6 + 3))

# ------------------------- 5. FIG 5d: K DIVERSITY WITHIN LINEAGES -----------
rarefied_richness <- function(counts, n) {
  N <- sum(counts)
  if (N < n) return(NA_real_)
  sum(1 - exp(lchoose(N - counts, n) - lchoose(N, n)))
}
all_g <- bind_rows(neo %>% transmute(ST, KL, group = "Neonatal"),
                   bg %>% transmute(ST, KL, group = "Background"))
lin_tab <- all_g %>% group_by(ST) %>%
  summarise(n = n(), n_neo = sum(group == "Neonatal"), n_bg = sum(group == "Background"),
            n_KL = n_distinct(KL), modal_KL = names(sort(table(KL), decreasing = TRUE))[1],
            kl_rare = rarefied_richness(as.numeric(table(KL)), RARE_N),
            .groups = "drop") %>%
  filter(n >= MIN_LINEAGE_N) %>% rename(lineage = ST) %>% arrange(desc(n))

lin_levels <- rev(lin_tab$lineage)
p5d1 <- lin_tab %>% select(lineage, n_neo, n_bg) %>%
  pivot_longer(c(n_neo, n_bg), names_to = "group", values_to = "genomes") %>%
  mutate(group = recode(group, n_neo = "Neonatal", n_bg = "Background"),
         lineage = factor(lineage, lin_levels)) %>%
  ggplot(aes(genomes, lineage, fill = group)) + geom_col(width = 0.75) +
  scale_fill_manual(values = c("Neonatal" = "#0072B2", "Background" = "grey65"), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Genomes", y = NULL, title = "d. K-locus diversity within lineages",
       subtitle = sprintf("Lineages with >= %d genomes in the combined collection", MIN_LINEAGE_N)) +
  theme(legend.position = "bottom", panel.grid.major.y = element_line(colour = "grey93"))
p5d2 <- lin_tab %>% mutate(lineage = factor(lineage, lin_levels)) %>%
  ggplot(aes(kl_rare, lineage)) +
  geom_segment(aes(x = 1, xend = kl_rare, yend = lineage), colour = "grey75") +
  geom_point(aes(size = n_KL), colour = "#009E73") +
  scale_size_area(max_size = 6, breaks = c(1, 3, 6, 9), name = "K loci observed") +
  scale_x_continuous(limits = c(1, NA)) +
  labs(x = sprintf("K-locus richness rarefied to %d genomes", RARE_N), y = NULL, title = " ",
       subtitle = "1 = every genome carries the same locus") +
  theme(axis.text.y = element_blank(), legend.position = "bottom",
        panel.grid.major.y = element_line(colour = "grey93"))
save_fig(p5d1 | p5d2, "Fig5a_K_diversity_by_lineage", 10, max(5, 0.28 * nrow(lin_tab) + 2.5))

# ------------------------- 6. FIG 5e-5j: RECOMBINATION AND SWITCHING (optional) -
rm_result <- NULL; p5e <- NULL; p5f <- NULL; switch_tab <- NULL; class_tab <- NULL
cps_result <- NULL; sw_result <- NULL; mk_result <- NULL; pr_result <- NULL
loo_rng <- NULL; lin_rm_out <- NULL; blocks <- NULL; panels <- list()

p_txt <- function(p) ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p))
sp_test <- function(x, y) {
  ct <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
  list(rho = unname(ct$estimate), p = ct$p.value)
}

if (!is.null(TREE_DIR) && dir.exists(TREE_DIR) &&
    requireNamespace("ape", quietly = TRUE) && requireNamespace("phangorn", quietly = TRUE)) {
  kl_by_id <- c(setNames(neo$KL, neo$tip_id), setNames(bg$KL, bg$id))
  switch_tab <- purrr::map_dfr(lin_tab$lineage, function(l) {
    f <- file.path(TREE_DIR, paste0(l, ".nwk"))
    if (!file.exists(f)) return(NULL)
    tr <- ape::read.tree(f)
    keep <- intersect(tr$tip.label, names(kl_by_id))
    if (length(keep) < 4) return(NULL)
    tr <- ape::multi2di(ape::keep.tip(tr, keep))
    st <- kl_by_id[tr$tip.label]
    lv <- sort(unique(st))
    changes <- if (length(lv) < 2) 0 else {
      pd <- phangorn::phyDat(matrix(st, ncol = 1, dimnames = list(tr$tip.label, NULL)), type = "USER", levels = lv)
      phangorn::parsimony(tr, pd)
    }
    tl <- sum(tr$edge.length)
    tibble(lineage = l, n_tips = length(keep), min_kl_changes = changes,
           tree_length = tl,
           changes_per_tip = changes / length(keep),
           changes_per_1000 = 1000 * changes / tl)    # per 1000 units of tree length (Gubbins trees: point mutations only)
  })
} else if (!is.null(TREE_DIR)) {
  message("TREE_DIR set but missing or ape/phangorn not installed: switch counts skipped.")
}

# label helper: lineages with identical coordinates share one label so nothing overprints
add_labels <- function(d, x, y) {
  lab <- d %>% mutate(.x = .data[[x]], .y = .data[[y]]) %>%
    group_by(.x, .y) %>% summarise(label = str_wrap(paste(lineage, collapse = ", "), 18), .groups = "drop")
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    ggrepel::geom_text_repel(data = lab, aes(x = .x, y = .y, label = label), inherit.aes = FALSE,
                             size = 3.6, lineheight = 0.85, max.overlaps = Inf, box.padding = 0.5,
                             point.padding = 0.3, min.segment.length = 0.2, seed = 1)
  } else {
    geom_text(data = lab, aes(x = .x, y = .y, label = label), inherit.aes = FALSE,
              size = 3.6, vjust = -1, check_overlap = TRUE)
  }
}
scatter <- function(d, x, y, xlab, ylab, title, subtitle, logx = FALSE, logy = FALSE,
                    smooth = TRUE, ymin0 = FALSE, diag_line = FALSE) {
  g <- ggplot(d, aes(.data[[x]], .data[[y]]))
  if (diag_line) g <- g + geom_abline(slope = 1, intercept = 0, colour = "grey60", linetype = 2)
  if (smooth) g <- g + geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = "grey30",
                                   fill = "grey85", linewidth = 0.6)
  g <- g + geom_point(aes(size = n), colour = "#009E73", alpha = 0.8) + add_labels(d, x, y) +
    scale_size_area(max_size = 7, name = "Genomes") +
    labs(x = xlab, y = ylab, title = title, subtitle = str_wrap(subtitle, 62)) +
    theme(plot.subtitle = element_text(size = 8, lineheight = 0.95),
          plot.margin = margin(6, 14, 6, 6))
  if (logx) g <- g + scale_x_log10(expand = expansion(mult = 0.12))
  if (logy) g <- g + scale_y_log10(expand = expansion(mult = 0.12))
  if (ymin0) g <- g + coord_cartesian(ylim = c(0, NA))
  g
}

if (!is.null(LINEAGE_RM_CSV) && file.exists(LINEAGE_RM_CSV)) {
  rm_all <- read_csv(LINEAGE_RM_CSV, show_col_types = FALSE)
  keep_cols <- intersect(c("lineage", "r_m", "cps_blocks_subclade", "cps_start", "cps_end",
                           "snps_inside_recomb", "snps_outside_recomb", "reference_branch_snp_share"), names(rm_all))
  rm_tab <- rm_all %>% select(all_of(keep_cols))
  d <- lin_tab %>% inner_join(rm_tab, by = "lineage") %>% filter(!is.na(kl_rare), r_m > 0)

  # capsule-locus blocks: sub-clade blocks of at least MIN_BLOCK_BP overlapping the cps
  if (!is.null(CPS_BLOCKS_CSV) && file.exists(CPS_BLOCKS_CSV)) {
    blocks <- read_csv(CPS_BLOCKS_CSV, show_col_types = FALSE) %>% mutate(len = end - start + 1)
    cnt <- blocks %>% filter(kind == "subclade", len >= MIN_BLOCK_BP) %>% count(lineage, name = "cps_blocks_used")
    d <- d %>% left_join(cnt, by = "lineage") %>% mutate(cps_blocks_used = replace_na(cps_blocks_used, 0L))
  } else if ("cps_blocks_subclade" %in% names(d)) {
    d <- d %>% mutate(cps_blocks_used = cps_blocks_subclade)
  }
  if (!is.null(switch_tab)) d <- d %>% left_join(switch_tab %>% select(lineage, changes_per_tip, changes_per_1000), by = "lineage")
  if (!is.null(LINEAGE_RM_MASKED_CSV) && file.exists(LINEAGE_RM_MASKED_CSV)) {
    d <- d %>% left_join(read_csv(LINEAGE_RM_MASKED_CSV, show_col_types = FALSE) %>%
                           select(lineage, r_m_masked = r_m), by = "lineage")
  }

  if (nrow(d) >= 5) {
    ct <- sp_test(d$r_m, d$kl_rare)
    fit <- glm(n_KL ~ log(r_m) + offset(log(n)), family = quasipoisson, data = d)
    cf <- summary(fit)$coefficients
    rm_result <- list(n = nrow(d), rho = ct$rho, p = ct$p,
                      beta = cf["log(r_m)", "Estimate"], beta_p = cf["log(r_m)", "Pr(>|t|)"])
    loo_rng <- range(purrr::map_dbl(seq_len(nrow(d)), function(i) sp_test(d$r_m[-i], d$kl_rare[-i])$rho))

    panels[[1]] <- scatter(d, "r_m", "kl_rare",
                           "Gubbins r/m of the lineage (log scale)",
                           sprintf("K-locus richness rarefied to %d genomes", RARE_N),
                           "e. Recombination rate and K diversity",
                           sprintf("%d lineages; Spearman rho = %.2f (%s); quasi-Poisson slope on log(r/m) = %.2f (%s)",
                                   nrow(d), rm_result$rho, p_txt(rm_result$p), rm_result$beta, p_txt(rm_result$beta_p)),
                           logx = TRUE)

    if ("cps_blocks_used" %in% names(d)) {
      d <- d %>% mutate(cps_rate = cps_blocks_used / n)
      ct2 <- sp_test(d$cps_rate, d$kl_rare)
      cps_result <- list(n = nrow(d), rho = ct2$rho, p = ct2$p)
      rr <- function(y, z) resid(lm(rank(y) ~ rank(z)))
      pc1 <- cor.test(rr(d$r_m, d$cps_rate), rr(d$kl_rare, d$cps_rate))
      pc2 <- cor.test(rr(d$cps_rate, d$r_m), rr(d$kl_rare, d$r_m))
      pr_result <- list(rm_given_cps = unname(pc1$estimate), rm_given_cps_p = pc1$p.value,
                        cps_given_rm = unname(pc2$estimate), cps_given_rm_p = pc2$p.value,
                        rm_vs_cps = sp_test(d$r_m, d$cps_rate))
      panels[[length(panels) + 1]] <- scatter(d, "cps_rate", "kl_rare",
        sprintf("Sub-clade recombination blocks (>= %d bp) at the capsule locus per genome", MIN_BLOCK_BP),
        sprintf("K-locus richness rarefied to %d genomes", RARE_N),
        "f. Capsule-locus recombination and K diversity",
        sprintf("Blocks shared by most of the lineage (reference artefacts) and blocks < %d bp excluded; Spearman rho = %.2f (%s)",
                MIN_BLOCK_BP, cps_result$rho, p_txt(cps_result$p)))
    }
    if ("changes_per_tip" %in% names(d) && sum(!is.na(d$changes_per_tip)) >= 5) {
      ds <- d %>% filter(!is.na(changes_per_tip))
      ct3 <- sp_test(ds$r_m, ds$changes_per_tip)
      sw_result <- list(n = nrow(ds), rho = ct3$rho, p = ct3$p)
      panels[[length(panels) + 1]] <- scatter(ds, "r_m", "changes_per_tip",
        "Gubbins r/m of the lineage (log scale)", "Minimum K-locus changes per genome (Fitch parsimony)",
        "g. Recombination rate and inferred K switches",
        sprintf("%d lineages with trees; Spearman rho = %.2f (%s)", nrow(ds), sw_result$rho, p_txt(sw_result$p)),
        logx = TRUE, ymin0 = TRUE)
    }
    if ("r_m_masked" %in% names(d) && sum(!is.na(d$r_m_masked) & d$r_m_masked > 0) >= 5) {
      dm <- d %>% filter(!is.na(r_m_masked), r_m_masked > 0)
      ct4 <- sp_test(dm$r_m_masked, dm$kl_rare)
      ct5 <- sp_test(dm$r_m, dm$r_m_masked)
      mk_result <- list(n = nrow(dm), rho = ct4$rho, p = ct4$p, rho_pair = ct5$rho,
                        median_change = median(dm$r_m_masked / dm$r_m))
      panels[[length(panels) + 1]] <- scatter(dm, "r_m_masked", "kl_rare",
        "Gubbins r/m with the capsule locus masked (log scale)",
        sprintf("K-locus richness rarefied to %d genomes", RARE_N),
        "h. Sensitivity: r/m with the capsule locus masked",
        sprintf("%d lineages; Spearman rho = %.2f (%s)", nrow(dm), mk_result$rho, p_txt(mk_result$p)),
        logx = TRUE)
      panels[[length(panels) + 1]] <- scatter(dm, "r_m", "r_m_masked",
        "r/m, all sites (log scale)", "r/m, capsule locus masked (log scale)",
        "i. Effect of masking the capsule locus on r/m",
        sprintf("Dashed line = no change; Spearman rho between the two estimates = %.2f; median masked / unmasked = %.2f",
                mk_result$rho_pair, mk_result$median_change),
        logx = TRUE, logy = TRUE, smooth = FALSE, diag_line = TRUE)
    }
    ncol_e <- min(3, length(panels)); nrow_e <- ceiling(length(panels) / ncol_e)
    p5e <- patchwork::wrap_plots(panels, ncol = ncol_e, guides = "collect") & theme(legend.position = "bottom")

    lin_rm_out <- d %>% transmute(Lineage = lineage, Genomes = n, `K richness (rarefied)` = sprintf("%.2f", kl_rare),
      `r/m` = sprintf("%.2f", r_m),
      `r/m cps masked` = if ("r_m_masked" %in% names(d)) ifelse(is.na(r_m_masked), "NA", sprintf("%.2f", r_m_masked)) else "NA",
      `cps blocks counted` = if ("cps_blocks_used" %in% names(d)) cps_blocks_used else NA_integer_)
  } else {
    stop("Fewer than 5 lineages with both r/m and enough genomes: Fig 5 recombination panels cannot be drawn.")
  }

  # Fig 5j: where the recombination blocks lie relative to the capsule locus
  if (!is.null(blocks) && all(c("cps_start", "cps_end") %in% names(rm_all))) {
    bm <- blocks %>% inner_join(rm_all %>% select(lineage, cps_start, cps_end), by = "lineage") %>%
      filter(!is.na(cps_start)) %>%
      mutate(x0 = (start - cps_start) / 1000, x1 = (end - cps_start) / 1000, cps_len = (cps_end - cps_start) / 1000,
             grp = case_when(kind == "basal" ~ "Basal (shared by most of the lineage)",
                             len >= MIN_BLOCK_BP ~ "Sub-clade block (counted)",
                             TRUE ~ "Sub-clade block, too short (not counted)")) %>%
      group_by(lineage) %>% arrange(x0, x1, .by_group = TRUE) %>% mutate(row = row_number()) %>% ungroup() %>%
      mutate(x0 = pmax(x0, -FLANK_BP / 1000), x1 = pmin(x1, cps_len + FLANK_BP / 1000))
    ord <- lin_tab %>% filter(lineage %in% bm$lineage) %>% arrange(desc(kl_rare)) %>% pull(lineage)
    if (length(ord) > 0) {
      bm <- bm %>% mutate(lineage = factor(lineage, ord))
      cps_rect <- bm %>% distinct(lineage, cps_len)
      p5f <- ggplot(bm) +
        geom_rect(data = cps_rect, aes(xmin = 0, xmax = cps_len, ymin = -Inf, ymax = Inf), fill = "#F0E442", alpha = 0.35) +
        geom_segment(aes(x = x0, xend = x1, y = row, yend = row, colour = grp), linewidth = 1.1) +
        facet_wrap(~ lineage, scales = "free_y", ncol = 4) +
        scale_colour_manual(values = c("Sub-clade block (counted)" = "#D55E00",
                                       "Sub-clade block, too short (not counted)" = "grey60",
                                       "Basal (shared by most of the lineage)" = "#0072B2"), name = NULL) +
        labs(x = "Position relative to the start of the capsule locus (kb; yellow = capsule locus)",
             y = "Recombination block", title = "j. Recombination blocks around the capsule locus",
             subtitle = sprintf("Lineages ordered by K-locus richness. Replacement of the locus appears as blocks at both edges of the yellow region; blocks < %d bp are not counted", MIN_BLOCK_BP)) +
        theme(legend.position = "bottom", axis.text.y = element_blank(), axis.ticks.y = element_blank(),
              plot.subtitle = element_text(size = 8))
    }
  }
}

if (!is.null(p5e)) {
  # all r/m panels together (extra), then the panels the manuscript uses, one file each
  save_fig(p5e, "Extra_recombination_panels_all", 5.6 * ncol_e, 5.6 * nrow_e + 0.8)
  panel_files <- c(e = "Fig5b_rm_vs_K_richness",            # r/m vs rarefied K richness
                   h = "SuppFig5_masked_rm_vs_K_richness",  # capsule-masked r/m vs richness
                   i = "Fig5c_rm_masked_vs_unmasked",       # r/m with and without capsule masking
                   f = "Extra_cps_block_rate_vs_K_richness",
                   g = "Extra_rm_vs_inferred_K_switches")
  panel_key <- function(pp) {
    ttl <- tryCatch(pp$labels$title, error = function(e) NULL)
    if (is.null(ttl)) ttl <- tryCatch(pp@labels$title, error = function(e) NULL)   # ggplot2 >= 4.0
    substr(ttl, 1, 1)
  }
  for (pp in panels) {
    key <- panel_key(pp)
    if (key %in% names(panel_files)) save_fig(pp, panel_files[[key]], 6, 6)
  }
  need <- c("e", "h", "i")
  got  <- vapply(panels, panel_key, "")
  if (!all(need %in% got)) stop("Expected recombination panels e, h and i were not all produced.")
}
if (!is.null(p5f)) save_fig(p5f, "Fig6_cps_block_map", 11, 2 + 1.7 * ceiling(length(ord) / 4))

# Switch versus import flags from Gubbins GFFs (needs CPS_START / CPS_END)
if ((!is.null(GUBBINS_DIR) && dir.exists(GUBBINS_DIR) && !is.na(CPS_START) && !is.na(CPS_END)) ||
    (!is.null(CPS_TAXA_CSV) && file.exists(CPS_TAXA_CSV))) {
  cps_taxa <- function(gff) {
    lines <- readLines(gff); lines <- lines[!startsWith(lines, "#") & nzchar(lines)]
    if (length(lines) == 0) return(character(0))
    f <- strsplit(lines, "\t", fixed = TRUE)
    hit <- purrr::map_lgl(f, function(x) as.integer(x[4]) <= CPS_END && as.integer(x[5]) >= CPS_START)
    taxa <- str_match(purrr::map_chr(f[hit], ~ .x[9]), 'taxa="([^"]+)"')[, 2]
    unique(unlist(strsplit(na.omit(taxa), "[[:space:]]+")))
  }
  class_tab <- purrr::map_dfr(lin_tab$lineage, function(l) {
    if (!is.null(CPS_TAXA_CSV) && file.exists(CPS_TAXA_CSV)) {
      flagged <- read_csv(CPS_TAXA_CSV, show_col_types = FALSE) %>% filter(lineage == l) %>% pull(taxon)
    } else {
      gff <- Sys.glob(file.path(GUBBINS_DIR, l, "*.recombination_predictions.gff"))[1]
      if (is.na(gff)) return(NULL)
      flagged <- cps_taxa(gff)
    }
    modal <- lin_tab$modal_KL[lin_tab$lineage == l]
    all_g2 <- bind_rows(neo %>% transmute(id = tip_id, ST, KL, group = "Neonatal"),
                        bg %>% transmute(id, ST, KL, group = "Background")) %>%
      filter(ST == l, KL != modal)
    all_g2 %>% mutate(lineage = l, modal_KL = modal,
                      class = if_else(id %in% flagged, "Probable switch (cps recombination block)",
                                      "No cps recombination block (import or other)"))
  })
} else if (!is.null(GUBBINS_DIR) || !is.null(CPS_TAXA_CSV)) {
  message("Switch classification skipped: set GUBBINS_DIR with CPS_START / CPS_END, or CPS_TAXA_CSV.")
}

# ------------------------- 7. SUMMARY DOCUMENT (plain text) -----------------
pres_summary <- function(neo_d, bg_d, col) {
  items <- unique(neo_d[[col]])
  tibble(n_items = length(items), items_in_bg = sum(items %in% bg_d[[col]]),
         iso_in_bg = mean(neo_d[[col]] %in% bg_d[[col]]))
}
ps_st <- pres_summary(neo, bg, "ST"); ps_kl <- pres_summary(neo, bg, "KL")
ps_st_p <- pres_summary(neo, pool, "ST"); ps_kl_p <- pres_summary(neo, pool, "KL")
absent_st <- neo %>% filter(!ST %in% bg$ST) %>% count(ST, sort = TRUE)
absent_kl <- neo %>% filter(!KL %in% bg$KL) %>% count(KL, sort = TRUE)
era2 <- neo %>% filter(period == "Period 2 (2021-2026)")
era2_tab <- tibble(
  `Period 2 neonatal isolates (n)` = nrow(era2),
  `ST in background Period 1` = sprintf("%d (%s%%)", sum(era2$ST %in% bg_p1$ST), pc(mean(era2$ST %in% bg_p1$ST))),
  `ST only in background Period 2` = sprintf("%d (%s%%)", sum(!era2$ST %in% bg_p1$ST & era2$ST %in% bg_p2$ST),
                                             pc(mean(!era2$ST %in% bg_p1$ST & era2$ST %in% bg_p2$ST))),
  `ST not in background` = sprintf("%d (%s%%)", sum(!era2$ST %in% bg$ST), pc(mean(!era2$ST %in% bg$ST))))

test_out <- test_tab %>%
  transmute(Comparison = as.character(comparison), `Neonatal n` = n_neonatal, `Pool n` = n_pool,
            Statistic = as.character(statistic),
            Observed = sprintf("%.2f", observed), `Random mean` = sprintf("%.2f", null_mean),
            `Random 95% interval` = sprintf("%.2f to %.2f", null_lo, null_hi),
            z = sprintf("%+.1f", z), `p (two-sided)` = fmt_p(p))
enr_out <- enrich_tab %>% filter(q < 0.05) %>% arrange(comparison, type, desc(or)) %>%
  transmute(Comparison = as.character(comparison), Type = type, Item = item,
            `Neonatal n` = a, `Pool n` = c, `Odds ratio (95% CI)` = sprintf("%.1f (%.1f to %.1f)", or, lo, hi),
            `BH q` = fmt_p(q))
# Tables exactly as printed in the manuscript (Table 1; Suppl Table 4 = items with q < 0.05)
write_csv(test_out, file.path(OUTDIR, "Table1_random_subset_test.csv"))
write_csv(enr_out,  file.path(OUTDIR, "SuppTable4_enrichment_vs_null_pool.csv"))
lin_out <- lin_tab %>% transmute(Lineage = lineage, Genomes = n, Neonatal = n_neo, Background = n_bg,
                                 `K loci observed` = n_KL, `Modal K locus` = modal_KL,
                                 `Rarefied richness` = sprintf("%.2f", kl_rare))

sm <- c(
  h("FIGURE 5 SUMMARY: NATIONAL LINEAGE CONTEXT OF THE NEONATAL ISOLATES"),
  para(sprintf("Generated %s.", format(Sys.Date()))),
  h("1. DATA AND NULL POPULATION", "-"),
  bullets(
    sprintf("Neonatal isolates: %d (Period 1: %d; Period 2: %d). Background genomes: %d.",
            nrow(neo), sum(neo$period == "Period 1 (2016-2020)"), sum(neo$period == "Period 2 (2021-2026)"), nrow(bg)),
    sprintf("Background composition: %s.", paste(sprintf("%s %d", names(table(bg$source)), as.integer(table(bg$source))), collapse = "; ")),
    sprintf("Null pool for the random-subset tests: '%s' (%d genomes).", BG_NULL, nrow(pool)),
    "The background is a convenience collection and is not a sample of all Nigerian K. pneumoniae. Differences from it describe how the neonatal isolates differ from this collection, not necessarily from the national population."),
  h("2. ARE THE NEONATAL LINEAGES AND K LOCI IN THE BACKGROUND? (FIG 5A)", "-"),
  para(sprintf("Sequence types: %d of %d neonatal STs (%s%% of neonatal isolates) occur in the background; against the null pool alone, %d STs (%s%% of isolates).",
               ps_st$items_in_bg, ps_st$n_items, pc(ps_st$iso_in_bg), ps_st_p$items_in_bg, pc(ps_st_p$iso_in_bg))),
  para(sprintf("K loci: %d of %d neonatal K loci (%s%% of neonatal isolates) occur in the background; against the null pool alone, %d loci (%s%% of isolates).",
               ps_kl$items_in_bg, ps_kl$n_items, pc(ps_kl$iso_in_bg), ps_kl_p$items_in_bg, pc(ps_kl_p$iso_in_bg))),
  para("Neonatal STs not in the background (isolates): ",
       ifelse(nrow(absent_st) == 0, "none", paste(sprintf("%s (%d)", absent_st$ST, absent_st$n), collapse = ", ")), "."),
  para("Neonatal K loci not in the background (isolates): ",
       ifelse(nrow(absent_kl) == 0, "none", paste(sprintf("%s (%d)", absent_kl$KL, absent_kl$n), collapse = ", ")), "."),
  para("Persistence: for Period 2 neonatal isolates, whether the ST was already present in background genomes from Period 1:"),
  txt_table(era2_tab),
  h("3. IS THE NEONATAL SET A RANDOM SUBSET OF THE BACKGROUND? (FIG 5B)", "-"),
  para(sprintf("For each comparison, %d random sets of the same size as the neonatal set were drawn without replacement from the null pool (within the region for regional comparisons). 'Cluster-adjusted' uses one neonatal isolate per genomic cluster. Two-sided empirical p-values include a +1 correction. Regional comparisons are run only where the pool has at least %d times as many genomes as the neonatal set (regions with %d or more neonatal isolates); regions with small background pools cannot be matched without resampling the same genomes repeatedly.",
               N_NULL, MIN_BG_RATIO, MIN_REGION_N)),
  txt_table(test_out),
  h("4. OVER- AND UNDER-REPRESENTED LINEAGES AND K LOCI (FIG 5C)", "-"),
  para(sprintf("Fisher exact test of neonatal versus null pool for each ST and K locus with at least %d neonatal isolates; Benjamini-Hochberg q within each comparison and item type. Only items with q < 0.05 are listed.", MIN_N_ENRICH)),
  if (nrow(enr_out) > 0) txt_table(enr_out) else para("No item reached q < 0.05."),
  h("5. K-LOCUS DIVERSITY WITHIN LINEAGES (FIG 5D)", "-"),
  para(sprintf("Combined neonatal and background genomes; lineages with at least %d genomes. Rarefied richness = expected number of K loci in %d genomes drawn at random from the lineage.", MIN_LINEAGE_N, RARE_N)),
  txt_table(lin_out),
  h("6. RECOMBINATION AND CAPSULE SWITCHING (EXPLORATORY; FIG 5E-5J)", "-"),
  if (!is.null(rm_result)) {
    c(para(sprintf("Across %d lineages with a Gubbins r/m value (reference sequence removed), rarefied K-locus richness was associated with r/m: Spearman rho = %.2f (%s); leave-one-lineage-out rho ranged from %.2f to %.2f. Quasi-Poisson regression of K loci observed on log(r/m) with a log(genomes) offset gave a slope of %.2f (%s).",
                   rm_result$n, rm_result$rho, p_txt(rm_result$p), loo_rng[1], loo_rng[2], rm_result$beta, p_txt(rm_result$beta_p))),
      para(sprintf("With few lineages these estimates are exploratory. Lineages differ in age and sampling, and %d of the %d lineages carry a single K locus in the combined collection, so many richness values are tied.",
                   sum(lin_tab$n_KL == 1), nrow(lin_tab))))
  } else para("Not run: no Gubbins r/m table was supplied (set LINEAGE_RM_CSV). Fig 5d already shows which lineages carry few or many K loci."),
  if (!is.null(cps_result)) c(
    para(sprintf("Capsule-locus recombination (Fig 5f): sub-clade recombination blocks of at least %d bp overlapping the capsule locus, per genome, were associated with rarefied K-locus richness, Spearman rho = %.2f (%s). Blocks shared by most of the lineage were excluded as reference artefacts. This association largely confirms that Gubbins blocks mark capsule replacements; it is not independent evidence about why some lineages switch more.", MIN_BLOCK_BP, cps_result$rho, p_txt(cps_result$p))),
    if (!is.null(pr_result)) para(sprintf("Genome-wide r/m and capsule-locus block rate were themselves correlated (rho = %.2f, %s). After adjusting for the block rate, the partial rank correlation of r/m with K richness was %.2f (%s); after adjusting for r/m, the partial rank correlation of the block rate with K richness was %.2f (%s).",
                   pr_result$rm_vs_cps$rho, p_txt(pr_result$rm_vs_cps$p), pr_result$rm_given_cps, p_txt(pr_result$rm_given_cps_p), pr_result$cps_given_rm, p_txt(pr_result$cps_given_rm_p))) else NULL) else NULL,
  if (!is.null(mk_result)) para(sprintf("Sensitivity with the capsule locus masked (Fig 5h, 5i): across %d lineages, r/m estimated with the capsule locus replaced by N was associated with rarefied K-locus richness, Spearman rho = %.2f (%s). Masked and unmasked r/m agreed with rho = %.2f, and the median ratio of masked to unmasked r/m was %.2f. If masking removes the association, the r/m signal reflects capsule imports; if it persists, genome-wide recombination predicts K diversity independently of the capsule locus.",
                                       mk_result$n, mk_result$rho, p_txt(mk_result$p), mk_result$rho_pair, mk_result$median_change)) else
    para("Masked-capsule r/m was not supplied (set LINEAGE_RM_MASKED_CSV); Fig 5h and 5i were not drawn. The capsule locus is a recombination hotspot, so this sensitivity analysis is needed before interpreting r/m."),
  if (!is.null(sw_result)) para(sprintf("Across %d lineages with trees, minimum K-locus changes per genome were associated with r/m, Spearman rho = %.2f (%s). Minimum changes are close to the number of K loci observed minus one in most lineages, so this panel largely restates K richness.", sw_result$n, sw_result$rho, p_txt(sw_result$p))) else NULL,
  if (!is.null(p5f)) para(sprintf("Fig 6 shows each recombination block relative to the capsule locus. A replacement of the locus by a divergent one typically appears as blocks at both edges of the locus, because the divergent sequence does not map to the reference; very short blocks (< %d bp) inside the locus were not counted as capsule events.", MIN_BLOCK_BP)) else NULL,
  if (!is.null(lin_rm_out)) c(para("Per-lineage values used in Fig 5e-5i:"), txt_table(lin_rm_out)) else NULL,
  if (!is.null(switch_tab)) c(para("Minimum number of K-locus changes per lineage (Fitch parsimony on the supplied trees; tree length in the units of the Gubbins tree, i.e. point mutations only):"),
                              txt_table(switch_tab %>% transmute(Lineage = lineage, Tips = n_tips, `Minimum changes` = min_kl_changes,
                                                                 `Changes per tip` = sprintf("%.3f", changes_per_tip),
                                                                 `Tree length` = sprintf("%.4g", tree_length),
                                                                 `Changes per 1000 tree-length units` = sprintf("%.2f", changes_per_1000)))) else NULL,
  if (!is.null(class_tab)) c(para("Isolates whose K locus differs from the lineage's most common locus, by whether a Gubbins recombination block overlaps the capsule locus in that isolate:"),
                             txt_table(class_tab %>% count(lineage, modal_KL, class, name = "isolates")
                                       %>% rename(`Lineage` = lineage, `Modal K locus` = modal_KL, `Class` = class, `Isolates` = isolates)),
                             para(sprintf("Of %d isolates with a non-modal K locus, %d (%s%%) lie in a clade with a capsule-locus recombination block. Isolates are clonal copies of few events, so these are isolate counts, not numbers of independent switches.",
                                          nrow(class_tab), sum(grepl("^Probable", class_tab$class)), pc(mean(grepl("^Probable", class_tab$class)))))) else NULL,
  h("7. NOTES", "-"),
  bullets(
    "Neonatal clusters (outbreaks) inflate the frequency of single clones and lower neonatal diversity; the cluster-adjusted comparisons show how much of any difference from the background is explained by clonal clusters. The background has its own clusters, which cannot be removed here without genome distances.",
    "The null draws assume the neonatal isolates could have come from anywhere in the pool. If neonatal and background genomes come from different hospitals and periods, a significant difference may reflect where and when they were sampled and not a neonatal-specific selection of lineages.",
    "Regions with small background pools (for example North Central and South South) cannot be tested by matched resampling; the national comparison mixes regions and is dominated by the South West background."))
writeLines(unlist(sm), file.path(OUTDIR, "Fig5_summary.txt"))

message("\nDone. Figures and Fig5_summary.txt written to: ", normalizePath(OUTDIR))
print(sessionInfo())
