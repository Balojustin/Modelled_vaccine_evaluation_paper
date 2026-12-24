###############################################################################
# Figure 2: K-locus coverage of the top-8-per-region 20-locus set
#
#   2a  Dot-and-whisker plot: share of isolates carrying each of the 20 vaccine K loci, by group
#         (all isolates | ESBL-carrying | carbapenemase-producing | cluster-adjusted)
#   2b  Dot-and-whisker plot: K loci NOT in the vaccine set, by group
#   2c  Proportional-symbol plot: STs per K locus (loci with >= 2 isolates)
#   2d  Proportional-symbol plot: K loci per ST (STs with >= 2 isolates)
#   2e  Map of Nigeria: pie chart of vaccine coverage per region (>= 10 isolates)
# Plus Fig2_summary.txt (counts covered/not covered per group, per-locus tables,
# regional coverage with significance tests, diversity indices for 2c/2d) and
# Fig2_isolates_in_clusters.csv.
#
# Group definitions
#   All isolates            every neonatal isolate (raw counts)
#   ESBL-carrying           Kleborate Bla_ESBL_acquired column not "-"
#   Carbapenemase-producing Kleborate Bla_Carb_acquired column not "-"
#                           (an isolate can be in both groups)
#   Isolates in clusters    every isolate in a multi-isolate cluster, counted
#                           in full (each isolate counts once). Clusters: same
#                           site, Pathogenwatch <= 10 SNVs, collection dates
#                           <= 28 days apart; isolates without a full date
#                           stay unclustered.
#
# Inputs: PW matrix (CSV), TE_metadata.csv, isolate spreadsheet (.xlsx)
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
source("scripts/00_config.R")   # seed, paths, VACCINE_KL (shared)
for (f in c(PATH_PW, PATH_META, PATH_XLSX)) require_file(f)
SHEET       <- 1
OUTDIR      <- make_outdir("fig3_vaccine_coverage")

PW_THRESHOLD <- 10
TIME_WINDOW  <- 28          # days

# Confidence intervals for coverage: percentile intervals from a bootstrap that
# respects the sampling structure (see section 2b). Per-locus proportions in 2a/2b
# keep Wilson intervals (descriptive only, they ignore clustering).
N_BOOT       <- 10000       # bootstrap replicates

# VACCINE_KL (top 8 loci per region, Stanton et al.) is defined in scripts/00_config.R

KL_COL     <- "klebsiella_pneumo_complex__kaptive__K_locus"
ESBL_COL   <- "klebsiella_pneumo_complex__amr__Bla_ESBL_acquired"
CARB_COL   <- "klebsiella_pneumo_complex__amr__Bla_Carb_acquired"
REGION_COL <- "Region"

# Fig 2e (map)
MIN_ISOLATES_MAP <- 10                 # regions with fewer isolates get no pie
MAP_GROUP        <- "All isolates"     # group used for the pies
PIE_RADIUS       <- 0.85               # degrees of longitude/latitude
# Pie centres (lon, lat); adjust to taste
REGION_XY <- tibble::tribble(
  ~region,           ~lon, ~lat,
  "North West",       7.6, 11.6,
  "North East",      11.6, 10.6,
  "North Central",    7.2,  8.6,
  "South West",       3.9,  7.5,
  "South South",      6.4,  5.5,
  "South East",       7.9,  6.1
)

N_UNCOVERED_SHOWN <- 12   # panel 2b: uncovered loci shown (rest pooled)
MIN_N_PANEL       <- 2    # panels 2c/2d: minimum isolates per K locus (2c) or ST (2d)
DIV_SET_FIG       <- "all"   # isolates used for 2c/2d: "all" or "cluster_rep"

dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
theme_set(theme_bw(base_size = 11) +
            theme(panel.grid.minor = element_blank(),
                  panel.grid.major.y = element_blank(),
                  plot.title = element_text(face = "bold", size = 11)))

GROUPS <- c("All isolates", "ESBL-carrying", "Carbapenemase-producing", "Isolates in clusters")
GROUP_COLS <- c("All isolates" = "#0072B2", "ESBL-carrying" = "#E69F00",
                "Carbapenemase-producing" = "#D55E00", "Isolates in clusters" = "#009E73")

# Axis text, axis titles, strips and legends: black and large
theme_update(axis.text    = element_text(colour = "black", size = 15),
             axis.title   = element_text(colour = "black", size = 18),
             strip.text   = element_text(colour = "black", size = 14),
             legend.text  = element_text(colour = "black", size = 15),
             legend.title = element_text(colour = "black", size = 16))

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

# Wilson interval, vectorised. Valid for UNWEIGHTED counts only; used here for the
# descriptive per-locus proportions (2a/2b) and the Newcombe differences. It is NOT
# used for weighted (cluster-adjusted) estimates and ignores clustering.
wilson_lo <- function(k, n, z = 1.96) {
  p <- k / n; d <- 1 + z^2 / n
  (p + z^2 / (2 * n)) / d - z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d
}
wilson_hi <- function(k, n, z = 1.96) {
  p <- k / n; d <- 1 + z^2 / n
  (p + z^2 / (2 * n)) / d + z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d
}
fmt_pct_ci <- function(k, n) {
  sprintf("%.1f%% (%.1f\u2013%.1f)", 100 * k / n, 100 * wilson_lo(k, n), 100 * wilson_hi(k, n))
}
fmt_ci <- function(est, lo, hi) sprintf("%.1f%% (%.1f\u2013%.1f)", 100 * est, 100 * lo, 100 * hi)
fmt_k <- function(k) ifelse(abs(k - round(k)) < 1e-9, sprintf("%d", round(k)), sprintf("%.1f", k))

# Diversity of a categorical vector
div_stats <- function(x) {
  x <- x[!is.na(x)]
  tab <- table(x); N <- sum(tab); p <- as.numeric(tab) / N
  H <- -sum(p * log(p)); S <- length(tab)
  tibble(n = N, richness = S,
         shannon = H,
         simpson_unbiased = if (N > 1) 1 - sum(tab * (tab - 1)) / (N * (N - 1)) else NA_real_,
         inv_simpson = 1 / sum(p^2),
         effective_n = exp(H),
         evenness = if (S > 1) H / log(S) else NA_real_)
}

# ------------------------- 1. LOAD DATA -------------------------------------
PW  <- read_dist(PATH_PW)
ids <- sort(rownames(PW)); PW <- PW[ids, ids]

te <- read_csv(PATH_META, show_col_types = FALSE)
names(te) <- tolower(names(te))
te <- te %>% mutate(date = make_date(year, month, day)) %>%
  select(id, date, site, st)

x <- read_excel(PATH_XLSX, sheet = SHEET) %>%
  mutate(id = case_when(
    as.character(Names) %in% ids           ~ as.character(Names),
    as.character(`Run accession`) %in% ids ~ as.character(`Run accession`),
    TRUE                                   ~ NA_character_))
stopifnot(!anyDuplicated(na.omit(x$id)))

# ESBL / carbapenemase flags from the Kleborate acquired-gene columns
# (an isolate carries the gene class unless the entry is "-", empty or NA)
has_gene <- function(v) {
  v <- as.character(v)
  !is.na(v) & !(trimws(v) %in% c("-", ""))
}
stopifnot(ESBL_COL %in% names(x), CARB_COL %in% names(x), REGION_COL %in% names(x))
x$esbl <- has_gene(x[[ESBL_COL]])
x$cp   <- has_gene(x[[CARB_COL]])
x$region <- as.character(x[[REGION_COL]])
res_source <- "the Kleborate Bla_ESBL_acquired and Bla_Carb_acquired columns (gene detected when the entry is not \"-\")"

meta <- te %>%
  left_join(x %>% select(id, KL_raw = all_of(KL_COL), esbl, cp, region), by = "id")
meta <- meta[match(ids, meta$id), ]
stopifnot(identical(meta$id, ids), !anyNA(meta$KL_raw))

meta <- meta %>%
  mutate(KL = if_else(is.na(KL_raw) | str_detect(tolower(KL_raw), "unknown|untypeable|^-$"),
                      "Untypeable", KL_raw),
         in_vaccine = KL %in% VACCINE_KL)

# ------------------------- 2. CLUSTERS --------------------------------------
same_site <- outer(meta$site, meta$site, "==")
day_gap   <- abs(outer(as.numeric(meta$date), as.numeric(meta$date), "-"))  # NA if undated
A <- (PW <= PW_THRESHOLD) & same_site & !is.na(day_gap) & day_gap <= TIME_WINDOW
diag(A) <- FALSE
g <- graph_from_adjacency_matrix(A * 1, mode = "undirected")
meta$cluster <- as.integer(components(g)$membership)
meta <- meta %>% group_by(cluster) %>% mutate(cl_size = n()) %>% ungroup()
message(sum(meta$cl_size > 1), " of ", nrow(meta), " isolates are in a multi-isolate cluster (",
        sum(meta$cl_size > 1 & !duplicated(meta$cluster)), " clusters).")

# ---- CSV list of isolates in clusters (same rule) ---------------------------
cl_rank <- meta %>% filter(cl_size > 1) %>% count(cluster, name = "size") %>%
  arrange(desc(size), cluster) %>%
  mutate(cluster_id = sprintf("C%02d", row_number()))
n_links <- rowSums(A)
min_mate_pw <- map_dbl(seq_len(nrow(meta)), function(i) {
  mates <- which(meta$cluster == meta$cluster[i] & seq_len(nrow(meta)) != i)
  if (length(mates) == 0) NA_real_ else min(PW[i, mates])
})
cluster_list <- meta %>%
  mutate(n_links = n_links, min_pw_to_cluster_mate = min_mate_pw) %>%
  filter(cl_size > 1) %>%
  left_join(cl_rank %>% select(cluster, cluster_id), by = "cluster") %>%
  group_by(cluster_id) %>%
  mutate(cluster_sts = paste(sort(unique(st)), collapse = ";"),
         cluster_kls = paste(sort(unique(KL)), collapse = ";"),
         first_date = suppressWarnings(min(date, na.rm = TRUE)),
         last_date  = suppressWarnings(max(date, na.rm = TRUE)),
         cluster_span_days = as.numeric(last_date - first_date)) %>%
  ungroup() %>%
  transmute(cluster_id, cluster_size = cl_size, isolate_id = id, site, region, ST = st,
            K_locus = KL, in_vaccine_set = in_vaccine, esbl = esbl, carbapenemase = cp,
            collection_date = date, n_links, min_pw_to_cluster_mate,
            cluster_sts, cluster_kls, cluster_span_days,
            cluster_rule = sprintf("same site; PW <= %d; <= %d days; undated unclustered",
                                   PW_THRESHOLD, TIME_WINDOW)) %>%
  arrange(cluster_id, collection_date, isolate_id)
write_csv(cluster_list, file.path(OUTDIR, "SuppTable2_isolates_in_clusters.csv"))

# One representative per cluster (earliest dated, then id; isolates outside clusters
# are their own cluster) for a diversity sensitivity check
meta_rep <- meta %>% arrange(date, id) %>% group_by(cluster) %>% slice(1) %>% ungroup()

# ------------------------- 2b. CLUSTER-AWARE BOOTSTRAP ----------------------
# Estimand: proportion of isolates covered by the vaccine set.
#   Raw coverage              each isolate weight 1
#   Cluster-adjusted coverage each isolate weight 1 / (isolates of its cluster in the
#                             group), so each cluster contributes a total weight of 1.
#                             Isolates outside clusters are singleton clusters.
# Both are ratio estimators, sum(w * covered) / sum(w), so every replicate recomputes
# the numerator and denominator from the resampled units.
# Primary interval: SITE bootstrap. Sites are resampled with replacement and each
#   selected site keeps all its isolates and clusters intact (clusters never span
#   sites), so within-site correlation of every kind is preserved.
# Sensitivity / regional interval: CLUSTER bootstrap stratified by site. Clusters are
#   resampled with replacement within each site (sites fixed). This conditions on the
#   sites sampled, which is what a regional estimate needs (e.g. North West is one
#   site, so a site bootstrap cannot give it a meaningful interval).
# Both give percentile 95% intervals from N_BOOT replicates.
site_levels <- sort(unique(meta$site))
set.seed(BOOT_SEED)
M_SITE <- rmultinom(N_BOOT, length(site_levels), rep(1 / length(site_levels), length(site_levels)))

boot_site <- function(d) {
  s <- tibble(site = site_levels) %>%
    left_join(d %>% group_by(site) %>%
                summarise(num = sum(w * covered), den = sum(w), .groups = "drop"), by = "site") %>%
    mutate(num = replace_na(num, 0), den = replace_na(den, 0))
  num <- drop(crossprod(M_SITE, s$num)); den <- drop(crossprod(M_SITE, s$den))
  ok  <- den > 0
  est <- num[ok] / den[ok]
  list(est = sum(s$num) / sum(s$den),
       lo = unname(quantile(est, 0.025)), hi = unname(quantile(est, 0.975)),
       se = sd(est), n_sites = sum(s$den > 0), n_valid = sum(ok), draws = est)
}

boot_cluster <- function(d) {
  cl <- d %>% group_by(site, cluster) %>%
    summarise(num = sum(w * covered), den = sum(w), .groups = "drop")
  num <- numeric(N_BOOT); den <- numeric(N_BOOT)
  set.seed(BOOT_SEED + 1)
  for (s in unique(cl$site)) {
    x <- cl[cl$site == s, ]; m <- nrow(x)
    cnt <- rmultinom(N_BOOT, m, rep(1 / m, m))
    num <- num + drop(crossprod(cnt, x$num)); den <- den + drop(crossprod(cnt, x$den))
  }
  est <- num / den
  list(est = sum(cl$num) / sum(cl$den),
       lo = unname(quantile(est, 0.025, na.rm = TRUE)), hi = unname(quantile(est, 0.975, na.rm = TRUE)),
       se = sd(est, na.rm = TRUE), n_sites = n_distinct(cl$site), n_clusters = nrow(cl))
}

adj_w <- function(d) d %>% group_by(cluster) %>% mutate(w = 1 / n()) %>% ungroup()

reg_boot <- function(d, regions) {
  map_dfr(regions, function(r) {
    bc <- boot_cluster(d %>% filter(region == r))
    tibble(region = r, est = bc$est, lo = bc$lo, hi = bc$hi,
           n_sites = bc$n_sites, n_clusters = bc$n_clusters)
  })
}

# ------------------------- 3. GROUP TABLES ----------------------------------
grp <- list(
  "All isolates"            = meta %>% transmute(id, KL, ST = st, w = 1),
  "ESBL-carrying"           = meta %>% filter(esbl) %>% transmute(id, KL, ST = st, w = 1),
  "Carbapenemase-producing" = meta %>% filter(cp)   %>% transmute(id, KL, ST = st, w = 1),
  "Isolates in clusters"    = meta %>% filter(cl_size > 1) %>% transmute(id, KL, ST = st, w = 1)
)
grp_n <- map_dbl(grp, ~ sum(.x$w))        # group sizes

grp_cov <- imap_dfr(grp, function(d, nm) {
  n <- sum(d$w); k <- sum(d$w[d$KL %in% VACCINE_KL])
  tibble(group = nm, n_isolates = nrow(d), n_eff = n,
         covered = k, not_covered = n - k,
         p_cov = k / n, cov_lo = wilson_lo(k, n), cov_hi = wilson_hi(k, n),
         p_unc = (n - k) / n, unc_lo = wilson_lo(n - k, n), unc_hi = wilson_hi(n - k, n))
}) %>% mutate(group = factor(group, GROUPS))

group_labels <- grp_cov %>%
  mutate(label = sprintf("%s (n = %s; %.1f%% covered)", group, fmt_k(n_eff), 100 * p_cov)) %>%
  select(group, label) %>% deframe()

# Isolate-level data per group for the bootstrap
grp_full <- imap(grp, function(d, nm)
  d %>% left_join(meta %>% select(id, site, region, cluster), by = "id") %>%
    mutate(covered = KL %in% VACCINE_KL))

boot_store <- list()
cov_boot <- imap_dfr(grp_full, function(d, nm) {
  map_dfr(c("Raw", "Cluster-adjusted"), function(type) {
    dd <- if (type == "Raw") d else adj_w(d)
    bs <- boot_site(dd); bc <- boot_cluster(dd)
    boot_store[[paste(nm, type, sep = " | ")]] <<- bs$draws
    tibble(group = nm, type = type, n_isolates = nrow(dd),
           n_clusters = n_distinct(dd$cluster), n_sites = bs$n_sites,
           est = bs$est, site_lo = bs$lo, site_hi = bs$hi, site_se = bs$se,
           clus_lo = bc$lo, clus_hi = bc$hi,
           wilson_lo = if (type == "Raw") wilson_lo(sum(dd$covered), nrow(dd)) else NA_real_,
           wilson_hi = if (type == "Raw") wilson_hi(sum(dd$covered), nrow(dd)) else NA_real_)
  })
}) %>% mutate(group = factor(group, GROUPS)) %>% arrange(group, desc(type))

# Stability checks: leave-one-site-out coverage for all isolates, and the bootstrap
# distributions (written to Fig2_bootstrap_distributions.png)
loso <- map_dfr(site_levels, function(s0) {
  d <- grp_full[["All isolates"]] %>% filter(site != s0)
  tibble(site = s0, n_removed = sum(grp_full[["All isolates"]]$site == s0), cov = 100 * mean(d$covered))
})
draws_df <- imap_dfr(boot_store, ~ tibble(key = .y, cov = 100 * .x))
p_boot <- ggplot(draws_df, aes(cov)) +
  geom_histogram(bins = 40, fill = "grey60", colour = "white") +
  facet_wrap(~ key, scales = "free_y", ncol = 2) +
  labs(x = "Coverage in bootstrap replicate (%)", y = "Replicates",
       title = "Site-bootstrap distributions of coverage",
       subtitle = sprintf("%d replicates; sites resampled with replacement", N_BOOT))
ggsave(file.path(OUTDIR, "Extra_bootstrap_distributions.png"), p_boot, width = 9, height = 10, dpi = 200)

# Proportion per K locus in each group
loc_counts <- imap_dfr(grp, function(d, nm) {
  n <- sum(d$w)
  d %>% group_by(KL) %>% summarise(k = sum(w), .groups = "drop") %>%
    mutate(group = nm, n = n)
}) %>%
  mutate(group = factor(group, GROUPS),
         p = k / n, lo = wilson_lo(k, n), hi = wilson_hi(k, n))

# ------------------------- 4. FIG 2a: VACCINE LOCI --------------------------
raw_order <- loc_counts %>% filter(group == "All isolates", KL %in% VACCINE_KL) %>%
  arrange(desc(k)) %>% pull(KL)
loci_a_order <- c(raw_order, setdiff(VACCINE_KL, raw_order))   # unseen loci last

dat_a <- tidyr::expand_grid(KL = VACCINE_KL, group = factor(GROUPS, GROUPS)) %>%
  left_join(loc_counts %>% select(KL, group, k, n, p, lo, hi), by = c("KL", "group")) %>%
  mutate(n = grp_n[as.character(group)],
         k = replace_na(k, 0),
         p = k / n, lo = wilson_lo(k, n), hi = wilson_hi(k, n),
         KL = factor(KL, levels = rev(loci_a_order)),
         group_r = factor(group, levels = rev(GROUPS)))   # raw drawn on top

dodge <- position_dodge(width = 0.7)

# --- Per-locus dot-and-whisker plot (previous panel a; now supplementary) -----
p2a_locus <- ggplot(dat_a, aes(100 * p, KL, colour = group_r)) +
  geom_linerange(aes(xmin = 100 * lo, xmax = 100 * hi), orientation = "y",
                 position = dodge, linewidth = 0.55) +
  geom_point(position = dodge, size = 2.1) +
  scale_colour_manual(values = GROUP_COLS, breaks = GROUPS, labels = group_labels[GROUPS], name = NULL) +
  scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0.01, 0.05))) +
  labs(x = "Isolates in group carrying the locus (%)", y = NULL,
       title = "Vaccine K loci: share of isolates carrying each locus",
       subtitle = "Top-8-per-region set; dots = proportion, whiskers = Wilson 95% CI") +
  theme(legend.position = "bottom",
        panel.grid.major.y = element_line(colour = "grey92")) +
  guides(colour = guide_legend(ncol = 1))

# --- Panel a: CUMULATIVE coverage as the 20 vaccine loci are added ------------
# Loci enter in the same order for every group (most to least frequent in all
# isolates, loci_a_order). Each line is the cumulative % of the group's isolates
# carrying any of the loci added so far, so the last point equals the total
# coverage quoted in the legend. Isolates are unweighted (w = 1) in every group.
cum_a <- tidyr::expand_grid(KL = loci_a_order, group = factor(GROUPS, GROUPS)) %>%
  left_join(loc_counts %>% select(KL, group, k), by = c("KL", "group")) %>%
  mutate(k = replace_na(k, 0), n = grp_n[as.character(group)]) %>%
  arrange(group, match(KL, loci_a_order)) %>%
  group_by(group) %>%
  mutate(step = row_number(), cum_k = cumsum(k), cum_p = 100 * cum_k / n) %>%
  ungroup() %>%
  mutate(KL = factor(KL, levels = loci_a_order))

# Site-bootstrap 95% band for the all-isolates curve (same replicates M_SITE as
# the headline coverage interval); other groups are not shaded to avoid clutter.
d_all    <- grp_full[["All isolates"]]
site_idx <- match(d_all$site, site_levels)
den_site <- tabulate(site_idx, nbins = length(site_levels))
num_mat  <- sapply(seq_along(loci_a_order), function(j) {
  tabulate(site_idx[d_all$KL %in% loci_a_order[seq_len(j)]], nbins = length(site_levels))
})
de_b  <- drop(crossprod(M_SITE, den_site))
ok_b  <- de_b > 0
est_b <- (crossprod(M_SITE, num_mat) / de_b)[ok_b, , drop = FALSE]
cum_band <- tibble(KL = factor(loci_a_order, levels = loci_a_order),
                   lo = 100 * apply(est_b, 2, quantile, 0.025),
                   hi = 100 * apply(est_b, 2, quantile, 0.975))

p2a <- ggplot(cum_a, aes(KL, cum_p, colour = group, group = group)) +
  geom_ribbon(data = cum_band, aes(KL, ymin = lo, ymax = hi, group = 1),
              inherit.aes = FALSE, fill = GROUP_COLS[["All isolates"]], alpha = 0.12) +
  geom_line(linewidth = 1) +
  geom_point(size = 2.4) +
  scale_colour_manual(values = GROUP_COLS, breaks = GROUPS, labels = group_labels[GROUPS], name = NULL) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = "K loci added one at a time (ordered by frequency in all isolates)",
       y = "Cumulative isolates covered (%)",
       title = "a. Cumulative vaccine-set coverage",
       subtitle = "Final point of each line = total coverage in the legend; band = site-bootstrap 95% CI (all isolates)") +
  theme(legend.position = "bottom",
        axis.text.x = element_text(angle = 60, hjust = 1),
        panel.grid.major.x = element_line(colour = "grey92"),
        panel.grid.major.y = element_line(colour = "grey92")) +
  guides(colour = guide_legend(ncol = 1))

# ------------------------- 5. FIG 2b: UNCOVERED LOCI ------------------------
unc_top <- loc_counts %>% filter(group == "All isolates", !(KL %in% VACCINE_KL)) %>%
  arrange(desc(k), KL) %>% slice_head(n = N_UNCOVERED_SHOWN) %>% pull(KL)

dat_b <- imap_dfr(grp, function(d, nm) {
  n <- sum(d$w)
  d %>% filter(!(KL %in% VACCINE_KL)) %>%
    mutate(KL_plot = if_else(KL %in% unc_top, KL, "Other uncovered")) %>%
    group_by(KL_plot) %>% summarise(k = sum(w), .groups = "drop") %>%
    tidyr::complete(KL_plot = c(unc_top, "Other uncovered"), fill = list(k = 0)) %>%
    mutate(group = nm, n = n)
}) %>%
  mutate(group = factor(group, GROUPS),
         p = k / n, lo = wilson_lo(k, n), hi = wilson_hi(k, n),
         KL_plot = factor(KL_plot, levels = rev(c(unc_top, "Other uncovered"))),
         group_r = factor(group, levels = rev(GROUPS)))

p2b <- ggplot(dat_b, aes(100 * p, KL_plot, colour = group_r)) +
  geom_linerange(aes(xmin = 100 * lo, xmax = 100 * hi), orientation = "y",
                 position = dodge, linewidth = 0.55) +
  geom_point(position = dodge, size = 2.1) +
  scale_colour_manual(values = GROUP_COLS, breaks = GROUPS, labels = group_labels[GROUPS], name = NULL) +
  scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0.01, 0.05))) +
  labs(x = "Isolates in group carrying the locus (%)", y = NULL,
       title = "b. K loci not covered by the vaccine set",
       subtitle = sprintf("Top %d uncovered loci in all isolates; remainder pooled; dots = proportion, whiskers = Wilson 95%% CI",
                          N_UNCOVERED_SHOWN)) +
  theme(legend.position = "none",
        panel.grid.major.y = element_line(colour = "grey92"))

# ------------------------- 6. FIG 2c / 2d: PROPORTIONAL-SYMBOL PLOTS --------
div_data <- if (DIV_SET_FIG == "cluster_rep") meta_rep else meta
div_data <- div_data %>% transmute(id, KL, ST = st, in_vaccine)

size_breaks <- function(lims) {
  b <- pretty(c(1, lims[2]), n = 4)
  unique(b[b >= 1])
}
vacc_cols <- c("In vaccine set" = "#0072B2", "Not in vaccine set" = "grey40")

# 2c: STs per K locus (loci with >= MIN_N_PANEL isolates)
kl_n <- div_data %>% count(KL, name = "n_kl") %>% arrange(desc(n_kl), KL)
kl_shown <- kl_n %>% filter(n_kl >= MIN_N_PANEL)
dat_c <- div_data %>% semi_join(kl_shown, by = "KL") %>%
  count(KL, ST, in_vaccine, name = "n")
st_order_c <- dat_c %>% group_by(ST) %>% summarise(tot = sum(n), .groups = "drop") %>%
  arrange(desc(tot), ST) %>% pull(ST)
dat_c <- dat_c %>%
  mutate(KL = factor(KL, levels = kl_shown$KL),
         ST = factor(ST, levels = rev(st_order_c)),
         panel = if_else(in_vaccine, "In vaccine set", "Not in vaccine set"))

p2c <- ggplot(dat_c, aes(KL, ST, size = n, colour = panel)) +
  geom_point(alpha = 0.85) +
  facet_grid(. ~ panel, scales = "free_x", space = "free_x") +
  scale_size_area(max_size = 8, breaks = size_breaks, name = "Isolates") +
  scale_colour_manual(values = vacc_cols, guide = "none") +
  labs(x = NULL, y = NULL,
       title = "c. Sequence types within each K locus",
       subtitle = sprintf("K loci with \u2265 %d isolates; symbol area = number of isolates%s",
                          MIN_N_PANEL, if (DIV_SET_FIG == "cluster_rep") " (one per cluster)" else "")) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1),
        panel.grid.major = element_line(colour = "grey92"),
        strip.background = element_rect(fill = "grey95"))

# 2d: K loci per ST (STs with >= MIN_N_PANEL isolates)
st_n <- div_data %>% count(ST, name = "n_st") %>% arrange(desc(n_st), ST)
st_shown <- st_n %>% filter(n_st >= MIN_N_PANEL)
dat_d <- div_data %>% semi_join(st_shown, by = "ST") %>%
  count(ST, KL, in_vaccine, name = "n")
kl_order_d <- dat_d %>% group_by(KL, in_vaccine) %>% summarise(tot = sum(n), .groups = "drop") %>%
  arrange(desc(tot), KL) %>% pull(KL)
dat_d <- dat_d %>%
  mutate(ST = factor(ST, levels = st_shown$ST),
         KL = factor(KL, levels = rev(kl_order_d)),
         panel = if_else(in_vaccine, "In vaccine set", "Not in vaccine set"))

p2d <- ggplot(dat_d, aes(ST, KL, size = n, colour = panel)) +
  geom_point(alpha = 0.85) +
  facet_grid(panel ~ ., scales = "free_y", space = "free_y") +
  scale_size_area(max_size = 8, breaks = size_breaks, name = "Isolates") +
  scale_colour_manual(values = vacc_cols, guide = "none") +
  labs(x = NULL, y = NULL,
       title = "d. K loci within each sequence type",
       subtitle = sprintf("STs with \u2265 %d isolates; symbol area = number of isolates%s",
                          MIN_N_PANEL, if (DIV_SET_FIG == "cluster_rep") " (one per cluster)" else "")) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1),
        panel.grid.major = element_line(colour = "grey92"),
        strip.background = element_rect(fill = "grey95"))

h_c <- max(6, 0.27 * n_distinct(dat_c$ST) + 3)
h_d <- max(6, 0.27 * n_distinct(dat_d$KL) + 4)
w_c <- max(8, 0.36 * n_distinct(dat_c$KL) + 4)
w_d <- max(8, 0.36 * n_distinct(dat_d$ST) + 4)

# ------------------------- 6b. FIG 2e: MAP OF NIGERIA -----------------------
# Pie chart of vaccine-set coverage per geopolitical region (isolates in MAP_GROUP),
# for regions with at least MIN_ISOLATES_MAP isolates. Needs the sf and
# rnaturalearth packages; state boundaries need rnaturalearthhires
# (install.packages("rnaturalearthhires", repos = "https://ropensci.r-universe.dev")).
# Without it, the country outline is drawn and pies are still placed.
region_cov <- grp[[MAP_GROUP]] %>%
  left_join(meta %>% select(id, region), by = "id") %>%
  group_by(region) %>%
  summarise(n = n(), k = sum(KL %in% VACCINE_KL), .groups = "drop") %>%
  mutate(p = k / n, shown = n >= MIN_ISOLATES_MAP) %>%
  arrange(desc(n))
# Regional intervals: cluster bootstrap stratified by site (sites fixed; see 2b)
region_cov <- region_cov %>%
  left_join(reg_boot(grp_full[[MAP_GROUP]], region_cov$region[region_cov$shown]) %>%
              select(region, lo, hi, n_sites), by = "region")
unmatched_regions <- setdiff(region_cov$region, REGION_XY$region)
if (length(unmatched_regions) > 0) {
  message("Regions without pie coordinates in REGION_XY: ", paste(unmatched_regions, collapse = ", "))
}

p2e <- NULL
if (requireNamespace("sf", quietly = TRUE) && requireNamespace("rnaturalearth", quietly = TRUE)) {
  suppressMessages(sf::sf_use_s2(FALSE))
  norm_key <- function(s) str_replace_all(tolower(s), "[^a-z]", "")
  zones <- list(
    "North Central" = c("Benue", "Kogi", "Kwara", "Nasarawa", "Nassarawa", "Niger", "Plateau",
                        "Federal Capital Territory", "FCT", "Abuja"),
    "North East"    = c("Adamawa", "Bauchi", "Borno", "Gombe", "Taraba", "Yobe"),
    "North West"    = c("Jigawa", "Kaduna", "Kano", "Katsina", "Kebbi", "Sokoto", "Zamfara"),
    "South East"    = c("Abia", "Anambra", "Ebonyi", "Enugu", "Imo"),
    "South South"   = c("Akwa Ibom", "Bayelsa", "Cross River", "Delta", "Edo", "Rivers"),
    "South West"    = c("Ekiti", "Lagos", "Ogun", "Ondo", "Osun", "Oyo"))
  zone_lookup <- tibble(zone = rep(names(zones), lengths(zones)), state = unlist(zones)) %>%
    mutate(key = norm_key(state)) %>% distinct(key, .keep_all = TRUE)
  
  states_sf <- tryCatch(rnaturalearth::ne_states(country = "Nigeria", returnclass = "sf"),
                        error = function(e) NULL)
  country_sf <- tryCatch(rnaturalearth::ne_countries(country = "Nigeria", scale = "medium",
                                                     returnclass = "sf"),
                         error = function(e) NULL)
  
  status_cols <- c("Pie shown" = "#EAF2F8", "Too few isolates" = "#D9D9D9", "No isolates" = "#FFFFFF")
  p_base <- ggplot()
  if (!is.null(states_sf)) {
    states_sf$key <- norm_key(states_sf$name)
    states_sf <- states_sf %>% left_join(zone_lookup %>% select(key, zone), by = "key")
    if (any(is.na(states_sf$zone))) {
      message("States not matched to a region: ",
              paste(states_sf$name[is.na(states_sf$zone)], collapse = ", "))
    }
    reg_sf <- states_sf %>% filter(!is.na(zone)) %>%
      group_by(zone) %>% summarise(.groups = "drop") %>%
      left_join(region_cov %>% select(zone = region, n, shown), by = "zone") %>%
      mutate(status = case_when(is.na(n) ~ "No isolates",
                                !shown ~ "Too few isolates",
                                TRUE ~ "Pie shown"))
    p_base <- p_base +
      geom_sf(data = reg_sf, aes(fill = status), colour = NA) +
      geom_sf(data = states_sf, fill = NA, colour = "grey75", linewidth = 0.15) +
      geom_sf(data = reg_sf, fill = NA, colour = "grey25", linewidth = 0.5) +
      scale_fill_manual(values = status_cols, name = NULL,
                        labels = c("Pie shown" = sprintf("\u2265 %d isolates (pie shown)", MIN_ISOLATES_MAP),
                                   "Too few isolates" = sprintf("< %d isolates (no pie)", MIN_ISOLATES_MAP),
                                   "No isolates" = "No isolates"))
  } else if (!is.null(country_sf)) {
    message("State boundaries unavailable (install rnaturalearthhires); drawing the country outline only.")
    p_base <- p_base + geom_sf(data = country_sf, fill = "#EAF2F8", colour = "grey25", linewidth = 0.5)
  } else {
    stop("Could not load Nigeria boundaries from rnaturalearth.")
  }
  
  pie_df <- region_cov %>% filter(shown) %>% inner_join(REGION_XY, by = "region")
  make_pie_layer <- function(lon, lat, k, n) {
    d <- tibble(status = factor(c("Not covered", "Covered"), levels = c("Not covered", "Covered")),
                v = c(n - k, k))
    pie <- ggplot(d, aes(x = 1, y = v, fill = status)) +
      geom_col(width = 1, colour = "white", linewidth = 0.3) +
      coord_polar(theta = "y") +
      scale_fill_manual(values = c("Covered" = "#0072B2", "Not covered" = "grey80")) +
      theme_void() + theme(legend.position = "none")
    annotation_custom(ggplotGrob(pie), xmin = lon - PIE_RADIUS, xmax = lon + PIE_RADIUS,
                      ymin = lat - PIE_RADIUS, ymax = lat + PIE_RADIUS)
  }
  pie_layers <- pmap(list(pie_df$lon, pie_df$lat, pie_df$k, pie_df$n), make_pie_layer)
  
  # Labels sit outside the map (west or east of it) and are joined to their pie by a thin line.
  # Label heights are spread so that labels on the same side never overlap.
  LABEL_X_WEST <- 1.4; LABEL_X_EAST <- 15.4; LABEL_GAP <- 2.3
  spread_y <- function(y, gap, top, bottom) {
    o <- order(y); ys <- y[o]
    for (i in seq_along(ys)[-1]) ys[i] <- max(ys[i], ys[i - 1] + gap)
    if (ys[length(ys)] > top) {
      ys[length(ys)] <- top
      for (i in rev(seq_len(length(ys) - 1))) ys[i] <- min(ys[i], ys[i + 1] - gap)
    }
    out <- numeric(length(y)); out[o] <- ys; out
  }
  pie_labels <- pie_df %>%
    mutate(side = if_else(lon < 7, "west", "east")) %>%
    group_by(side) %>% mutate(ly = spread_y(lat, LABEL_GAP, 13.6, 4.6)) %>% ungroup() %>%
    mutate(label = sprintf("%s\nn = %d\n%.1f%% covered (%.1f\u2013%.1f)",
                           region, n, 100 * p, 100 * lo, 100 * hi),
           lx = if_else(side == "west", LABEL_X_WEST, LABEL_X_EAST),
           line_from_x = if_else(side == "west", lon - PIE_RADIUS, lon + PIE_RADIUS),
           line_to_x   = if_else(side == "west", LABEL_X_WEST + 0.25, LABEL_X_EAST - 0.25))
  
  p2e <- p_base + pie_layers +
    geom_segment(data = pie_labels, aes(x = line_from_x, y = lat, xend = line_to_x, yend = ly),
                 colour = "grey35", linewidth = 0.3, inherit.aes = FALSE) +
    geom_text(data = filter(pie_labels, side == "west"), aes(lx, ly, label = label),
              hjust = 1, size = 5, lineheight = 0.95, colour = "black", inherit.aes = FALSE) +
    geom_text(data = filter(pie_labels, side == "east"), aes(lx, ly, label = label),
              hjust = 0, size = 5, lineheight = 0.95, colour = "black", inherit.aes = FALSE) +
    coord_sf(xlim = c(-5.2, 22.2), ylim = c(3.9, 14.2), expand = FALSE) +
    labs(title = sprintf("e. Vaccine-set coverage by region (%s)", tolower(MAP_GROUP)),
         subtitle = "Blue = covered by the 20-locus set; grey = not covered; labels show cluster-bootstrap 95% CI",
         caption = sprintf("Pies only for regions with at least %d isolates.", MIN_ISOLATES_MAP)) +
    theme_void() +
    theme(plot.title = element_text(face = "bold", size = 11),
          legend.position = "right",
          legend.justification = "center",
          legend.text = element_text(colour = "black", size = 14))
} else {
  stop("Packages sf and rnaturalearth are required for Fig 3d (map). ",
       "Install with install.packages(c(\"sf\", \"rnaturalearth\", \"rnaturalearthdata\")).")
}

# ------------------------- 7. SAVE FIGURES ----------------------------------
save_fig(p2a, "Fig3a_cumulative_coverage", 10, 9)
save_fig(p2a_locus, "SuppFig_vaccine_loci_by_group", 10, 10.5)
save_fig(p2b, "Fig3b_uncovered_loci_by_group", 10, 8)
save_fig(p2c, "SuppFig2_ST_per_Klocus", w_c, h_c)
save_fig(p2d, "Fig3c_Klocus_per_ST", w_d, h_d)
row_h <- c(10.5, max(h_c, h_d))
if (!is.null(p2e)) {
  save_fig(p2e, "Fig3d_map_coverage_by_region", 15, 7.5)
  fig2 <- (p2a | p2b) / (p2c | p2d) / (p2e | plot_spacer()) +
    plot_layout(heights = c(row_h, 7.5))
  save_fig(fig2, "Extra_Fig3_composite", 24, sum(row_h) + 8.5)
} else {
  fig2 <- (p2a | p2b) / (p2c | p2d) + plot_layout(heights = row_h)
  save_fig(fig2, "Extra_Fig3_composite", 24, sum(row_h))
}

# ------------------------- 8. REGIONAL SIGNIFICANCE TESTS -------------------
# Difference in vaccine-set coverage between regions with >= MIN_ISOLATES_MAP
# isolates: overall exact test, then pairwise Fisher tests (Holm-adjusted) with
# Newcombe 95% CIs for the difference in proportions.
newcombe_diff <- function(k1, n1, k2, n2) {
  p1 <- k1 / n1; p2 <- k2 / n2
  l1 <- wilson_lo(k1, n1); u1 <- wilson_hi(k1, n1)
  l2 <- wilson_lo(k2, n2); u2 <- wilson_hi(k2, n2)
  d <- p1 - p2
  c(diff = d,
    lo = d - sqrt((p1 - l1)^2 + (u2 - p2)^2),
    hi = d + sqrt((u1 - p1)^2 + (p2 - l2)^2))
}

test_regions <- function(dat) {
  counts <- dat %>% count(region, name = "n") %>%
    filter(n >= MIN_ISOLATES_MAP) %>% arrange(desc(n))
  regs <- counts$region
  d <- dat %>% filter(region %in% regs)
  tab <- table(factor(d$region, levels = regs), factor(d$covered, levels = c(TRUE, FALSE)))
  fish <- tryCatch(fisher.test(tab),
                   error = function(e) fisher.test(tab, simulate.p.value = TRUE, B = 1e5))
  chi <- suppressWarnings(chisq.test(tab))
  cramer_v <- sqrt(unname(chi$statistic) / (sum(tab) * min(nrow(tab) - 1, ncol(tab) - 1)))
  reg_tab <- tibble(region = regs, k = as.integer(tab[, 1]), n = as.integer(tab[, 1] + tab[, 2]))
  pw <- map_dfr(combn(regs, 2, simplify = FALSE), function(pr) {
    r1 <- reg_tab %>% filter(region == pr[1])
    r2 <- reg_tab %>% filter(region == pr[2])
    nd <- newcombe_diff(r1$k, r1$n, r2$k, r2$n)
    pval <- fisher.test(matrix(c(r1$k, r1$n - r1$k, r2$k, r2$n - r2$k),
                               nrow = 2, byrow = TRUE))$p.value
    tibble(comparison = paste(pr[1], "vs", pr[2]),
           diff = 100 * unname(nd["diff"]), lo = 100 * unname(nd["lo"]),
           hi = 100 * unname(nd["hi"]), p = pval)
  }) %>% mutate(p_holm = p.adjust(p, method = "holm"))
  list(reg_tab = reg_tab, fisher_p = fish$p.value, chi_p = chi$p.value,
       chi_stat = unname(chi$statistic), df = nrow(tab) - 1, v = cramer_v, pairwise = pw)
}

rt_all <- test_regions(meta %>% transmute(region, covered = in_vaccine))
rt_rep <- test_regions(meta_rep %>% transmute(region, covered = in_vaccine))

# ------------------------- 9. SUMMARY DOCUMENT (plain text) -----------------
h    <- function(x, ch = "=") c(x, strrep(ch, nchar(x)), "")
para <- function(...) c(strwrap(paste0(...), width = 100), "")
bullets <- function(...) {
  items <- c(...)
  c(unlist(purrr::map(items, ~ strwrap(.x, width = 100, initial = "- ", prefix = "  "))), "")
}
fmt_p <- function(p) ifelse(p < 0.001, "< 0.001", sprintf("%.3f", p))

txt_table <- function(df) {
  df <- df %>% mutate(across(everything(), as.character))
  w <- purrr::map_int(seq_along(df), function(j) max(nchar(c(names(df)[j], df[[j]]), type = "width")))
  pad <- function(v, wj) str_pad(v, wj, side = "right")
  header <- paste(map_chr(seq_along(df), function(j) pad(names(df)[j], w[j])), collapse = "  ")
  rule   <- paste(map_chr(w, function(wj) strrep("-", wj)), collapse = "  ")
  rows   <- map_chr(seq_len(nrow(df)), function(i)
    paste(map_chr(seq_along(df), function(j) pad(df[[j]][i], w[j])), collapse = "  "))
  c(header, rule, rows, "")
}

# Diversity tables (for 2c and 2d), for all isolates and one-per-cluster
div_by <- function(dat, by, of) {
  dat %>% group_by(across(all_of(by))) %>%
    group_modify(~ div_stats(.x[[of]])) %>% ungroup() %>%
    filter(n >= 2) %>% arrange(desc(n))
}
fmt_div <- function(df, label_col) {
  df %>% transmute(!!label_col := .data[[label_col]],
                   n, richness,
                   Shannon = sprintf("%.2f", shannon),
                   `Simpson (unbiased)` = sprintf("%.2f", simpson_unbiased),
                   `Inverse Simpson` = sprintf("%.2f", inv_simpson),
                   `Effective n (exp H)` = sprintf("%.2f", effective_n),
                   Evenness = ifelse(is.na(evenness), "-", sprintf("%.2f", evenness)))
}
all_df <- meta %>% transmute(KL, ST = st)
rep_df <- meta_rep %>% transmute(KL, ST = st)
div_c_all <- fmt_div(div_by(all_df, "KL", "ST"), "KL")
div_c_rep <- fmt_div(div_by(rep_df, "KL", "ST"), "KL")
div_d_all <- fmt_div(div_by(all_df, "ST", "KL"), "ST")
div_d_rep <- fmt_div(div_by(rep_df, "ST", "KL"), "ST")
overall_div <- bind_rows(
  div_stats(all_df$ST) %>% mutate(what = "ST diversity, all isolates"),
  div_stats(rep_df$ST) %>% mutate(what = "ST diversity, one per cluster"),
  div_stats(all_df$KL) %>% mutate(what = "K-locus diversity, all isolates"),
  div_stats(rep_df$KL) %>% mutate(what = "K-locus diversity, one per cluster")) %>%
  transmute(Measure = what, n, richness,
            Shannon = sprintf("%.2f", shannon),
            `Simpson (unbiased)` = sprintf("%.2f", simpson_unbiased),
            `Inverse Simpson` = sprintf("%.2f", inv_simpson),
            `Effective n (exp H)` = sprintf("%.2f", effective_n),
            Evenness = sprintf("%.2f", evenness))

# Coverage by group: raw and cluster-adjusted, bootstrap intervals
cov_tab <- cov_boot %>%
  transmute(Group = as.character(group), Estimate = type,
            `Isolates (n)` = n_isolates, `Clusters (n)` = n_clusters, `Sites (n)` = n_sites,
            `% covered` = sprintf("%.1f", 100 * est),
            `95% CI, site bootstrap (primary)` = fmt_ci(est, site_lo, site_hi),
            `95% CI, cluster bootstrap within sites` = fmt_ci(est, clus_lo, clus_hi),
            `Wilson 95% CI (raw only; ignores clustering)` =
              ifelse(is.na(wilson_lo), "-", fmt_ci(est, wilson_lo, wilson_hi)))
diag_block <- c(
  h("2b. Bootstrap stability", "."),
  para(sprintf("Percentile intervals use %d replicates (seed %d). Valid replicates (non-zero denominator) for the site bootstrap: %s. The distributions are in Fig2_bootstrap_distributions.png. With %d sites, many of them small, the site bootstrap is unstable: the largest sites hold a large share of the isolates and each replicate can drop or duplicate them.",
               N_BOOT, BOOT_SEED, paste(range(map_int(boot_store, length)), collapse = " to "), length(site_levels))),
  para(sprintf("Leave-one-site-out coverage, all isolates: %.1f%% to %.1f%% (lowest when %s is removed, highest when %s is removed; all-isolate estimate %.1f%%).",
               min(loso$cov), max(loso$cov), loso$site[which.min(loso$cov)], loso$site[which.max(loso$cov)],
               100 * mean(grp_full[["All isolates"]]$covered))))

# Per-locus tables: count; % of group (95% CI)
loc_wide <- function(dat, loci) {
  dat %>% filter(KL %in% loci) %>%
    mutate(cell = sprintf("%s; %s", fmt_k(k), fmt_pct_ci(k, n))) %>%
    select(KL, group, cell) %>%
    pivot_wider(names_from = group, values_from = cell) %>%
    slice(match(loci, KL)) %>% rename(`K locus` = KL)
}
vacc_full <- tidyr::expand_grid(KL = VACCINE_KL, group = factor(GROUPS, GROUPS)) %>%
  left_join(loc_counts %>% select(KL, group, k), by = c("KL", "group")) %>%
  mutate(k = replace_na(k, 0), n = grp_n[as.character(group)])
tab_vacc <- loc_wide(vacc_full, loci_a_order)
unc_full <- dat_b %>% transmute(KL = as.character(KL_plot), group, k, n)
tab_unc  <- loc_wide(unc_full, c(unc_top, "Other uncovered"))
not_seen <- setdiff(VACCINE_KL, loc_counts$KL[loc_counts$group == "All isolates"])

dat_all <- meta %>% transmute(id, region, site, cluster, w = 1, covered = in_vaccine)
dat_rep <- meta_rep %>% transmute(id, region, site, cluster, w = 1, covered = in_vaccine)

region_block <- function(rt, title, dat, adjusted = FALSE) {
  regs <- rt$reg_tab$region
  rb <- reg_boot(dat, regs)
  tab <- rt$reg_tab %>% left_join(rb, by = "region") %>%
    transmute(Region = region, `Isolates (n)` = n, Covered = k, `Not covered` = n - k,
              `Clusters (n)` = n_clusters, `Sites (n)` = n_sites,
              `% covered (95% CI, cluster bootstrap)` = fmt_ci(est, lo, hi))
  if (adjusted) {
    ra <- reg_boot(adj_w(dat), regs)
    tab[["% covered, cluster-adjusted (95% CI)"]] <- fmt_ci(ra$est, ra$lo, ra$hi)
  }
  c(h(title, "-"),
    txt_table(tab),
    para(sprintf("Overall test of equal coverage across the %d regions: Fisher exact test p = %s; chi-square test (df = %d) X2 = %.2f, p = %s; Cramer's V = %.2f.",
                 nrow(rt$reg_tab), fmt_p(rt$fisher_p), rt$df, rt$chi_stat, fmt_p(rt$chi_p), rt$v)),
    "Pairwise comparisons (difference = first region minus second; Newcombe 95% CI; Fisher exact p; Holm adjustment across all pairs):",
    "",
    txt_table(rt$pairwise %>%
                transmute(Comparison = comparison,
                          `Difference, percentage points (95% CI)` = sprintf("%+.1f (%.1f to %.1f)", diff, lo, hi),
                          `Fisher p` = fmt_p(p), `Holm-adjusted p` = fmt_p(p_holm))))
}

sm <- c(
  h("FIGURE 2 SUMMARY: K-LOCUS COVERAGE OF THE TOP-8-PER-REGION SET"),
  para(sprintf("Generated %s.", format(Sys.Date()))),
  h("1. DEFINITIONS", "-"),
  bullets(
    "All isolates: every neonatal isolate (raw counts).",
    sprintf("ESBL-carrying and carbapenemase-producing: from %s. An isolate can be in both groups.", res_source),
    sprintf("Isolates in clusters: every isolate that belongs to a multi-isolate cluster, counted in full. Clusters = same site, Pathogenwatch <= %d SNVs, collection dates <= %d days apart; isolates without a full collection date stay unclustered. The list of these isolates is in Fig2_isolates_in_clusters.csv.",
            PW_THRESHOLD, TIME_WINDOW),
    "Covered: the K locus is one of the 20 loci in the vaccine set. Untypeable isolates are counted as not covered.",
    "Raw coverage: each isolate has weight 1. Cluster-adjusted coverage: each isolate has weight 1 / cluster size within its group, so each cluster contributes a total weight of 1; isolates outside clusters are singleton clusters.",
    sprintf("Intervals for coverage: percentile 95%% intervals from %d bootstrap replicates. Primary: site bootstrap (sites resampled with replacement, clusters kept intact within sites), recalculating the weighted estimate in each replicate. Sensitivity and regional estimates: cluster bootstrap stratified by site (clusters resampled within sites, sites fixed). Per-locus proportions (sections 3 and 4) use Wilson 95%% intervals on unweighted counts; they are descriptive and ignore clustering.", N_BOOT)),
  para("Vaccine set (20 loci): ", paste(VACCINE_KL, collapse = ", "), "."),
  para(if (length(not_seen) > 0) paste0("Vaccine loci not observed in any isolate: ", paste(not_seen, collapse = ", "), ".")
       else "All vaccine loci were observed at least once."),
  para(sprintf("Isolates in multi-isolate clusters: %d of %d (%d clusters).",
               sum(meta$cl_size > 1), nrow(meta), nrow(cl_rank))),
  h("2. COVERAGE BY GROUP (FIG 2A AND 2B)", "-"),
  txt_table(cov_tab),
  diag_block,
  h("3. VACCINE LOCI BY GROUP (FIG 2A): count; % of group (95% CI)", "-"),
  txt_table(tab_vacc),
  h("4. UNCOVERED LOCI BY GROUP (FIG 2B): count; % of group (95% CI)", "-"),
  txt_table(tab_unc),
  h("5. COVERAGE BY REGION (FIG 2E) AND SIGNIFICANCE TESTS", "-"),
  para(sprintf("Regions with at least %d isolates are compared. Coverage = isolates whose K locus is in the vaccine set.",
               MIN_ISOLATES_MAP)),
  region_block(rt_all, "5a. All isolates", dat_all, adjusted = TRUE),
  region_block(rt_rep, "5b. One isolate per cluster (isolates outside clusters kept)", dat_rep),
  para("Interval method: regional intervals use the cluster bootstrap stratified by site (sites fixed), because a site bootstrap cannot be applied to a region with one site (North West) and is unstable with two or three. Interpretation: these tests compare the sequenced isolates, not national prevalence. The Fisher, chi-square and Newcombe calculations treat isolates as independent, so the all-isolate p-values are likely too small; the one-per-cluster analysis reduces but does not remove this. Region is also largely confounded with collection period and with study and site, so a difference between regions cannot be attributed to geography alone. Treat the p-values as descriptive."),
  h("6. DIVERSITY INDICES (FIG 2C AND 2D)", "-"),
  para("Shannon = natural-log Shannon index. Simpson (unbiased) = 1 - sum n(n-1) / [N(N-1)]. Effective n = exp(Shannon). Evenness = Shannon / ln(richness). Strata with fewer than two isolates are omitted. Indices from small strata are imprecise and should be read with the isolate count."),
  h("6a. Overall", "."),
  txt_table(overall_div),
  h("6b. Fig 2c: ST diversity within each K locus, all isolates", "."),
  txt_table(div_c_all),
  h("6c. Fig 2c: ST diversity within each K locus, one isolate per cluster (isolates outside clusters kept)", "."),
  txt_table(div_c_rep),
  h("6d. Fig 2d: K-locus diversity within each ST, all isolates", "."),
  txt_table(div_d_all),
  h("6e. Fig 2d: K-locus diversity within each ST, one isolate per cluster (isolates outside clusters kept)", "."),
  txt_table(div_d_rep)
)
writeLines(unlist(sm), file.path(OUTDIR, "Fig3_summary.txt"))

message("\nDone. Figures, Fig2_summary.txt and the cluster CSV written to: ", normalizePath(OUTDIR))
print(sessionInfo())