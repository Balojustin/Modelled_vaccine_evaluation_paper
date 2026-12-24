###############################################################################
# Cluster-definition calibration and sensitivity analysis (manuscript figures)
#
# Cluster rules (primary)
#   - Isolates link only to isolates from the SAME SITE.
#   - Linked pairs must be within the distance threshold (Pathogenwatch <= 10
#     core-gene SNVs) and within the time window (4 weeks).
#   - Isolates without a full collection date (year, month, day) stay
#     unclustered. Section 3b checks whether that rule hides any close pair.
#
# Figures (PNG + PDF)
#   FigS1  Calibration: snippy distance versus Pathogenwatch distance
#   FigS2  Concordance between PW and snippy cluster links, by window
#   FigS3  Temporal-window sensitivity (4, 8, 12, 52 weeks, none) x cluster rule
#   FigS4  Snippy threshold sweep at 4 weeks, 52 weeks and no window
#   FigS5  Loci most affected by clustering
# Tables (kept to the minimum)
#   discordant_pairs.csv, undated_isolate_check.csv, scenario_results.csv
#   summary_text.txt (sentences with the numbers to quote)
###############################################################################

source("scripts/00_config.R")   # installs any missing R packages, sets seed/paths
suppressPackageStartupMessages({
  library(tidyverse)   # dplyr, tidyr, purrr, ggplot2, readr, tibble, forcats
  library(readxl)
  library(lubridate)
  library(igraph)
  library(patchwork)
  library(scales)
})

# ----------------------------- CONFIG ---------------------------------------
source("scripts/00_config.R")   # seed, paths, VACCINE_KL (shared)
for (f in c(PATH_PW, PATH_SNIPPY, PATH_META, PATH_XLSX)) require_file(f)
SHEET        <- 1
OUTDIR       <- make_outdir("fig2_cluster_sensitivity")

N_BOOT               <- 10000         # site-bootstrap replicates for coverage intervals
PW_THRESHOLD         <- 10            # Stanton et al. primary threshold (PW SNVs)
PRIMARY_WINDOW_WEEKS <- 4             # Stanton et al. primary window
WINDOWS_WEEKS        <- c(4, 8, 12, 52)   # plus "no window" (added below)
TIME_WINDOW          <- PRIMARY_WINDOW_WEEKS * 7   # days
UNDATED_PRIMARY      <- "nolink"      # isolates without a full date stay unclustered

SNIPPY_GRID    <- 0:50                # thresholds for the sweep (FigS4)
SNIPPY_COMPARE <- c(5, 10, 25)        # shown alongside the empirical threshold
MAX_PW_FOR_CALIBRATION <- 100         # within-lineage pairs up to this PW distance

# VACCINE_KL (top 8 loci per region, Stanton et al.) is defined in scripts/00_config.R

KL_COL     <- "klebsiella_pneumo_complex__kaptive__K_locus"
PERIOD_COL <- "Collection period"

dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
theme_set(theme_bw(base_size = 11) +
            theme(panel.grid.minor = element_blank(),
                  plot.title = element_text(face = "bold", size = 11)))
pal <- scale_colour_brewer(palette = "Dark2")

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
  df <- read_csv(path, show_col_types = FALSE)   # readr strips a UTF-8 BOM
  names(df)[1] <- "Name"
  m <- as.matrix(df[, -1])
  rownames(m) <- df$Name
  storage.mode(m) <- "numeric"
  m
}

wilson <- function(k, n, z = 1.96) {
  p <- k / n
  d <- 1 + z^2 / n
  centre <- (p + z^2 / (2 * n)) / d
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d
  c(lower = centre - half, upper = centre + half)
}

kappa2 <- function(a, b) {
  po <- mean(a == b)
  pe <- mean(a) * mean(b) + mean(!a) * mean(!b)
  if (isTRUE(all.equal(pe, 1))) return(NA_real_)
  (po - pe) / (1 - pe)
}

# ------------------------- 1. LOAD AND ALIGN --------------------------------
S  <- read_dist(PATH_SNIPPY)
PW <- read_dist(PATH_PW)

stopifnot(setequal(rownames(S), rownames(PW)),
          setequal(rownames(S), colnames(S)),
          setequal(rownames(PW), colnames(PW)))

ids <- sort(rownames(S))
S   <- S[ids, ids]
PW  <- PW[ids, ids]
stopifnot(isSymmetric(unname(S)), isSymmetric(unname(PW)),
          !anyNA(S), !anyNA(PW))

te <- read_csv(PATH_META, show_col_types = FALSE)
names(te) <- tolower(names(te))
te <- te %>%
  mutate(date = make_date(year, month, day)) %>%        # NA if month/day missing
  select(id, year, month, day, date, site, st)

x <- read_excel(PATH_XLSX, sheet = SHEET) %>%
  mutate(id = case_when(
    as.character(Names) %in% ids           ~ as.character(Names),
    as.character(`Run accession`) %in% ids ~ as.character(`Run accession`),
    TRUE                                   ~ NA_character_
  ))
stopifnot(!anyDuplicated(na.omit(x$id)))

meta <- te %>%
  left_join(x %>% select(id, period = all_of(PERIOD_COL), KL = all_of(KL_COL),
                         ST_xlsx = klebsiella_pneumo_complex__mlst__ST),
            by = "id")
meta <- meta[match(ids, meta$id), ]
stopifnot(identical(meta$id, ids), !anyNA(meta$KL), !anyNA(meta$period))

meta <- meta %>%
  mutate(st_xlsx_clean = ifelse(str_detect(as.character(ST_xlsx), "^ST"),
                                as.character(ST_xlsx),
                                paste0("ST", as.character(ST_xlsx))),
         st_conflict = st != st_xlsx_clean)
if (any(meta$st_conflict)) {
  message("ST differs between TE_metadata and the spreadsheet for: ",
          paste(meta$id[meta$st_conflict], collapse = ", "),
          "  -> check before finalising (TE_metadata ST is used here).")
}
message(sum(is.na(meta$date)), " isolates lack a full collection date.")

# ------------------------- 2. PAIR TABLE ------------------------------------
idx <- which(upper.tri(S), arr.ind = TRUE)
pairs <- tibble(
  i = idx[, 1], j = idx[, 2],
  id1 = ids[i], id2 = ids[j],
  snippy = S[idx], pw = PW[idx],
  site1 = meta$site[i], site2 = meta$site[j],
  st1 = meta$st[i], st2 = meta$st[j],
  year1 = meta$year[i], year2 = meta$year[j],
  date1 = meta$date[i], date2 = meta$date[j]
) %>%
  mutate(same_site  = site1 == site2,
         same_st    = st1 == st2,
         same_year  = year1 == year2,
         both_dated = !is.na(date1) & !is.na(date2),
         date_diff  = abs(as.numeric(date1 - date2)))

# ------------------------- 3. CLUSTER FUNCTIONS -----------------------------
# Edge rule (the site restriction is always applied):
#   distance <= threshold AND same site AND (if window is not NA) collection
#   dates within `window` days. Pairs where either isolate lacks a full date:
#     undated = "nolink"   never linked: undated isolates stay unclustered
#     undated = "sameyear" linked if same site, same year and within threshold
link_flag <- function(d, thr, window = TIME_WINDOW, undated = UNDATED_PRIMARY) {
  undated <- match.arg(undated, c("nolink", "sameyear"))
  f <- d <= thr & pairs$same_site                       # same site only
  if (!is.na(window)) {
    undated_ok <- if (undated == "nolink") FALSE else pairs$same_year
    time_ok <- ifelse(pairs$both_dated, pairs$date_diff <= window, undated_ok)
    f <- f & time_ok
  }
  f
}

make_clusters <- function(flag) {
  stopifnot(all(pairs$same_site[flag]))                 # guard: no cross-site links
  e <- pairs[flag, c("id1", "id2")]
  g <- graph_from_data_frame(e, directed = FALSE,
                             vertices = data.frame(name = ids))
  tibble(id = V(g)$name, cluster = as.integer(components(g)$membership))
}

# Site bootstrap for coverage (replaces the Wilson interval, which is not valid for the
# weighted estimate and ignores clustering). Sites are resampled with replacement and
# keep all their isolates and clusters (clusters never span sites). Each replicate
# recomputes the ratio sum(w * covered) / sum(w); percentile 95% interval.
site_levels <- sort(unique(meta$site))
set.seed(BOOT_SEED)
M_SITE <- rmultinom(N_BOOT, length(site_levels), rep(1 / length(site_levels), length(site_levels)))
boot_ci <- function(site, num, den) {
  s <- tibble(site = site, num = num, den = den) %>%
    group_by(site) %>% summarise(num = sum(num), den = sum(den), .groups = "drop")
  s <- tibble(site = site_levels) %>% left_join(s, by = "site") %>%
    mutate(num = replace_na(num, 0), den = replace_na(den, 0))
  nu <- drop(crossprod(M_SITE, s$num)); de <- drop(crossprod(M_SITE, s$den))
  est <- nu[de > 0] / de[de > 0]
  c(lower = unname(quantile(est, 0.025)), upper = unname(quantile(est, 0.975)))
}

# Cluster-adjusted coverage: each cluster-by-period group counts once
# (weight = 1 / group size), which avoids choosing an arbitrary representative.
summarise_clusters <- function(cl) {
  d <- meta %>%
    left_join(cl, by = "id") %>%
    group_by(cluster) %>% mutate(cl_size = n()) %>%
    group_by(cluster, period) %>% mutate(w = 1 / n()) %>%
    ungroup() %>%
    mutate(covered = KL %in% VACCINE_KL)
  groups <- n_distinct(d$cluster, d$period)
  k_adj  <- sum(d$w * d$covered)
  ci_adj <- boot_ci(d$site, d$w * d$covered, d$w)
  ci_raw <- boot_ci(d$site, as.numeric(d$covered), rep(1, nrow(d)))
  tibble(n_in_cluster     = sum(d$cl_size > 1),
         pct_in_cluster   = 100 * mean(d$cl_size > 1),
         n_multi_clusters = n_distinct(d$cluster[d$cl_size > 1]),
         n_retained       = groups,
         cov_raw = 100 * mean(d$covered),
         raw_lo  = 100 * ci_raw[["lower"]], raw_hi = 100 * ci_raw[["upper"]],
         cov_adj = 100 * k_adj / groups,
         adj_lo  = 100 * ci_adj[["lower"]], adj_hi = 100 * ci_adj[["upper"]])
}

# Time windows explored: 4, 8, 12, 52 weeks, and no window
win_tab <- tibble(window_weeks = c(WINDOWS_WEEKS, NA_real_)) %>%
  mutate(window = window_weeks * 7,
         window_label = case_when(
           is.na(window_weeks)                 ~ "No window",
           window_weeks == PRIMARY_WINDOW_WEEKS ~ paste0(window_weeks, " wk (primary)"),
           TRUE                                ~ paste0(window_weeks, " wk")),
         window_label = factor(window_label, levels = unique(window_label)))

# ---- 3b. Check the rule for undated isolates -------------------------------
undated_check <- meta %>%
  filter(is.na(date)) %>%
  select(id, site, year, st) %>%
  mutate(
    n_same_site_within_pw = map_int(id, function(z) {
      sum((pairs$id1 == z | pairs$id2 == z) & pairs$same_site &
            pairs$pw <= PW_THRESHOLD, na.rm = TRUE)
    }),
    n_same_site_same_year = map_int(id, function(z) {
      sum((pairs$id1 == z | pairs$id2 == z) & pairs$same_site &
            pairs$same_year & pairs$pw <= PW_THRESHOLD, na.rm = TRUE)
    }),
    n_same_site_same_year_same_st = map_int(id, function(z) {
      sum((pairs$id1 == z | pairs$id2 == z) & pairs$same_site &
            pairs$same_year & pairs$same_st & pairs$pw <= PW_THRESHOLD,
          na.rm = TRUE)
    }))
write_csv(undated_check, file.path(OUTDIR, "undated_isolate_check.csv"))
flagged <- undated_check %>% filter(n_same_site_same_year > 0)
if (nrow(flagged) > 0) {
  message("NOTE: ", nrow(flagged), " undated isolate(s) have a same-site, same-year ",
          "isolate within PW <= ", PW_THRESHOLD, " and stay unclustered: ",
          paste(flagged$id, collapse = ", "), " (see undated_isolate_check.csv).")
} else {
  message("Check passed: no undated isolate has a same-site, same-year isolate ",
          "within PW <= ", PW_THRESHOLD, ".")
}

# ------------------------- 4. CALIBRATION (FigS1) ---------------------------
cal <- pairs %>% filter(same_st, pw <= MAX_PW_FOR_CALIBRATION)

slope_origin <- sum(cal$pw * cal$snippy) / sum(cal$pw^2)
rho <- cor(cal$pw, cal$snippy, method = "spearman")
q_pw10 <- cal %>% filter(pw <= PW_THRESHOLD) %>%
  summarise(n_pairs = n(), p95 = quantile(snippy, .95), max = max(snippy))

roc <- map_dfr(SNIPPY_GRID, function(t) {
  pred  <- cal$snippy <= t
  truth <- cal$pw <= PW_THRESHOLD
  tibble(t = t,
         sensitivity = sum(pred & truth) / sum(truth),
         ppv         = sum(pred & truth) / max(sum(pred), 1),
         specificity = sum(!pred & !truth) / sum(!truth))
})
t_emp95 <- roc %>% filter(sensitivity >= 0.95) %>% slice_min(t, n = 1) %>% pull(t)
t_emp99 <- roc %>% filter(sensitivity >= 0.99) %>% slice_min(t, n = 1) %>% pull(t)
T_EMP   <- t_emp95      # empirical snippy threshold used below

pA <- ggplot(cal, aes(pw, snippy)) +
  geom_jitter(width = 0.3, height = 0.3, alpha = 0.45, size = 1.2) +
  geom_abline(slope = slope_origin, intercept = 0, colour = "firebrick") +
  geom_vline(xintercept = PW_THRESHOLD, linetype = 2) +
  geom_hline(yintercept = c(T_EMP, 25), linetype = 3,
             colour = c("firebrick", "grey30")) +
  annotate("text", x = MAX_PW_FOR_CALIBRATION * 0.98, y = 25 + 2,
           label = "borrowed equivalent (25)", hjust = 1, size = 3.8, colour = "black") +
  annotate("text", x = MAX_PW_FOR_CALIBRATION * 0.98, y = T_EMP + 2,
           label = paste0("empirical (", T_EMP, ")"), hjust = 1, size = 3.8,
           colour = "black") +
  labs(x = "Pathogenwatch distance (core-gene SNVs)", y = "snippy core SNP distance",
       title = "A. Within-lineage pairs (same ST)",
       subtitle = sprintf("Slope through origin %.2f; Spearman rho %.2f", slope_origin, rho))

pB <- cal %>% filter(pw <= 30) %>%
  ggplot(aes(pw, snippy)) +
  geom_jitter(width = 0.25, height = 0.25, alpha = 0.5, size = 1.2) +
  geom_abline(slope = slope_origin, intercept = 0, colour = "firebrick") +
  geom_vline(xintercept = PW_THRESHOLD, linetype = 2) +
  labs(x = "Pathogenwatch distance", y = "snippy core SNP distance",
       title = "B. Zoom on PW \u2264 30")

pC <- roc %>% filter(t <= 30) %>%
  pivot_longer(c(sensitivity, ppv, specificity), names_to = "metric") %>%
  mutate(metric = recode(metric, sensitivity = "Sensitivity",
                         ppv = "Positive predictive value",
                         specificity = "Specificity")) %>%
  ggplot(aes(t, value, colour = metric)) +
  geom_line(linewidth = 0.9) +
  geom_vline(xintercept = c(T_EMP, 25), linetype = c(1, 3)) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1)) +
  pal +
  labs(x = "snippy threshold", y = "Agreement with PW \u2264 10", colour = NULL,
       title = "C. Which snippy threshold reproduces PW \u2264 10?",
       subtitle = sprintf("Smallest threshold with sensitivity \u2265 95%%: %d (\u2265 99%%: %d)",
                          t_emp95, t_emp99))

save_fig((pA | pB) / pC + plot_layout(heights = c(1.1, 1)), "SuppFig1a_1c_calibration", 11, 9)

# ------------------------- 5. CONCORDANCE (FigS2) ---------------------------
ref_flag <- link_flag(pairs$pw, PW_THRESHOLD, TIME_WINDOW, UNDATED_PRIMARY)
elig     <- pairs$same_site
thr_set  <- sort(unique(c(T_EMP, t_emp99, SNIPPY_COMPARE)))

conc_tab <- map_dfr(thr_set, function(t) {
  b <- link_flag(pairs$snippy, t, TIME_WINDOW, UNDATED_PRIMARY)
  tibble(snippy_threshold = t,
         both        = sum(ref_flag & b & elig),
         pw_only     = sum(ref_flag & !b & elig),
         snippy_only = sum(!ref_flag & b & elig),
         pairwise_kappa = kappa2(ref_flag[elig], b[elig]))
})

conc_long <- conc_tab %>%
  select(snippy_threshold, both, pw_only, snippy_only) %>%
  pivot_longer(-snippy_threshold, names_to = "category", values_to = "pairs") %>%
  mutate(category = factor(category, c("both", "pw_only", "snippy_only"),
                           c("Linked by both", "PW only", "snippy only")),
         snippy_threshold = factor(snippy_threshold))

pD <- ggplot(conc_long, aes(snippy_threshold, pairs, fill = category)) +
  geom_col() +
  geom_text(aes(label = ifelse(pairs > 0, pairs, "")),
            position = position_stack(vjust = 0.5), size = 3.6, colour = "black") +
  scale_fill_manual(values = c("grey60", "#E69F00", "#56B4E9")) +
  labs(x = "snippy threshold (compared with PW \u2264 10)", y = "Same-site pairs linked",
       fill = NULL, title = paste0("A. Pair links at ", PRIMARY_WINDOW_WEEKS, " weeks"))

kappa_win <- tidyr::crossing(win_tab, t = thr_set) %>%
  mutate(kappa = pmap_dbl(list(window, t), function(window, t) {
    a <- link_flag(pairs$pw, PW_THRESHOLD, window, UNDATED_PRIMARY)
    b <- link_flag(pairs$snippy, t, window, UNDATED_PRIMARY)
    kappa2(a[elig], b[elig])
  }))
pE <- ggplot(kappa_win, aes(window_label, kappa, colour = factor(t), group = t)) +
  geom_line(linewidth = 0.9) + geom_point() +
  scale_y_continuous(limits = c(0, 1)) +
  pal +
  labs(x = "Time window", y = "Pairwise kappa vs PW \u2264 10", colour = "snippy \u2264",
       title = "B. Agreement across time windows")

save_fig(pD | pE, "SuppFig1b_concordance", 11, 4.8)

# Discordant pairs for the empirical and the borrowed thresholds (primary window)
discordant <- map_dfr(unique(c(T_EMP, 25)), function(t) {
  b <- link_flag(pairs$snippy, t, TIME_WINDOW, UNDATED_PRIMARY)
  pairs %>%
    mutate(snippy_threshold = t,
           status = case_when(ref_flag & !b ~ "PW-only",
                              !ref_flag & b ~ "snippy-only",
                              TRUE ~ NA_character_)) %>%
    filter(!is.na(status), same_site) %>%
    select(snippy_threshold, status, id1, id2, site = site1, st1, st2,
           date1, date2, date_diff, pw, snippy)
}) %>% arrange(snippy_threshold, status, site, pw)
write_csv(discordant, file.path(OUTDIR, "discordant_pairs.csv"))

# ------------------------- 6. TEMPORAL-WINDOW SENSITIVITY (FigS3) -----------
rules <- tribble(
  ~rule,                                            ~dist,    ~thr,         ~undated,
  "PW \u2264 10 (primary)",                         "pw",     PW_THRESHOLD, "nolink",
  "PW \u2264 10, undated linked if same year",      "pw",     PW_THRESHOLD, "sameyear",
  paste0("snippy \u2264 ", T_EMP, " (empirical)"),  "snippy", T_EMP,        "nolink",
  "snippy \u2264 10",                               "snippy", 10,           "nolink",
  "snippy \u2264 25 (borrowed)",                    "snippy", 25,           "nolink"
) %>% mutate(rule = factor(rule, levels = rule))

res <- tidyr::crossing(rules, win_tab) %>%
  mutate(res = pmap(list(dist, thr, window, undated), function(dist, thr, window, undated) {
    d <- if (dist == "pw") pairs$pw else pairs$snippy
    summarise_clusters(make_clusters(link_flag(d, thr, window, undated)))
  })) %>%
  unnest(res)
write_csv(res %>% select(-dist, -window), file.path(OUTDIR, "scenario_results.csv"))

raw <- res %>% slice(1)     # raw coverage is the same under every rule

heat_theme <- theme(panel.grid  = element_blank(),
                    axis.title  = element_blank(),
                    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))

pH1 <- ggplot(res, aes(window_label, fct_rev(rule), fill = pct_in_cluster)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = n_in_cluster), size = 3.8, colour = "black") +
  scale_fill_gradient(low = "white", high = "#2B83BA", name = "% of isolates") +
  heat_theme +
  labs(title = "A. Isolates in a multi-isolate cluster (n)")

pH2 <- ggplot(res, aes(window_label, fct_rev(rule), fill = cov_adj - raw$cov_raw)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.1f", cov_adj)), size = 3.8, colour = "black") +
  scale_fill_gradient2(low = "#D7191C", mid = "white", high = "#1A9641", midpoint = 0,
                       name = "Difference\nfrom raw (pts)") +
  heat_theme + theme(axis.text.y = element_blank()) +
  labs(title = sprintf("B. Cluster-adjusted coverage (%%); raw = %.1f%%", raw$cov_raw))

pH3 <- ggplot(res, aes(window_label, cov_adj, colour = rule)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = raw$raw_lo, ymax = raw$raw_hi,
           alpha = 0.12, fill = "grey40") +
  geom_hline(yintercept = raw$cov_raw, colour = "grey30") +
  geom_pointrange(aes(ymin = adj_lo, ymax = adj_hi),
                  position = position_dodge(width = 0.7), size = 0.35) +
  pal +
  labs(x = "Time window", y = "Cluster-adjusted coverage (%)", colour = NULL,
       title = "C. Coverage with site-bootstrap 95% CI",
       subtitle = "Grey line and band = raw coverage with site-bootstrap 95% CI") +
  theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 2))

# Manuscript Fig 2a and 2b = panels A and B (clusters per rule x window; cluster-adjusted coverage)
save_fig(pH1 | pH2, "Fig2ab_window_sensitivity", 11, 5.3)
# Panel C (coverage with site-bootstrap CI) is not in the manuscript figure; kept as an extra
save_fig(pH3, "Extra_window_sensitivity_coverage_CI", 8, 5.5)

# ------------------------- 7. SNIPPY THRESHOLD SWEEP (FigS4) ----------------
sweep_win <- win_tab %>% filter(is.na(window_weeks) | window_weeks %in% c(PRIMARY_WINDOW_WEEKS, 52))

grid_tab <- tidyr::crossing(t = SNIPPY_GRID, sweep_win) %>%
  mutate(res = pmap(list(t, window), function(t, window) {
    summarise_clusters(make_clusters(link_flag(pairs$snippy, t, window, UNDATED_PRIMARY)))
  })) %>% unnest(res)

pw_ref <- sweep_win %>%
  mutate(res = purrr::map(window, function(window) {
    summarise_clusters(make_clusters(link_flag(pairs$pw, PW_THRESHOLD, window, UNDATED_PRIMARY)))
  })) %>% unnest(res)

pS1 <- ggplot(grid_tab, aes(t, n_in_cluster, colour = window_label)) +
  geom_line(linewidth = 0.9) +
  geom_hline(data = pw_ref, aes(yintercept = n_in_cluster, colour = window_label),
             linetype = 2) +
  geom_vline(xintercept = c(T_EMP, 25), linetype = c(1, 3)) +
  pal +
  labs(x = "snippy threshold", y = "Isolates in a multi-isolate cluster", colour = NULL,
       title = "A. Cluster membership versus snippy threshold",
       subtitle = "Dashed lines = PW \u2264 10 with the same time window")

pS2 <- ggplot(grid_tab, aes(t, cov_adj, colour = window_label)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = raw$raw_lo, ymax = raw$raw_hi,
           alpha = 0.12, fill = "grey40") +
  geom_hline(yintercept = raw$cov_raw, colour = "grey30") +
  geom_line(linewidth = 0.9) +
  geom_vline(xintercept = c(T_EMP, 25), linetype = c(1, 3)) +
  pal +
  labs(x = "snippy threshold", y = "Cluster-adjusted coverage (%)", colour = NULL,
       title = "B. Cluster-adjusted coverage versus snippy threshold",
       subtitle = "Grey line and band = raw coverage with site-bootstrap 95% CI")

save_fig((pS1 / pS2) + plot_layout(guides = "collect") & theme(legend.position = "bottom"),
         "Extra_snippy_threshold_sweep", 9, 9)

# ------------------------- 8. LOCI AFFECTED BY CLUSTERING (FigS5) -----------
primary_cl <- make_clusters(ref_flag)
locus_effect <- meta %>%
  left_join(primary_cl, by = "id") %>%
  group_by(cluster, period) %>% mutate(w = 1 / n()) %>% ungroup() %>%
  group_by(KL) %>%
  summarise(isolates_raw = n(), isolates_adjusted = sum(w),
            removed = isolates_raw - isolates_adjusted,
            in_vaccine_set = first(KL %in% VACCINE_KL), .groups = "drop") %>%
  filter(removed > 0) %>%
  slice_max(removed, n = 12)

pL <- ggplot(locus_effect, aes(fct_reorder(KL, removed), removed, fill = in_vaccine_set)) +
  geom_col() +
  geom_text(aes(label = sprintf("%.0f \u2192 %.0f", isolates_raw, isolates_adjusted)),
            hjust = -0.1, size = 3.6, colour = "black") +
  coord_flip(clip = "off") +
  scale_fill_manual(values = c(`TRUE` = "#2B83BA", `FALSE` = "grey65"),
                    labels = c(`TRUE` = "In vaccine set", `FALSE` = "Not in set")) +
  scale_y_continuous(breaks = function(lim) seq(0, floor(lim[2]), by = 2),
                     labels = function(v) sprintf("%.0f", v),
                     expand = expansion(mult = c(0, 0.25))) +
  labs(x = NULL, y = "Isolates removed by cluster adjustment", fill = NULL,
       title = "Loci most affected by clustering",
       subtitle = sprintf("PW \u2264 %d, same site, %d weeks; labels show raw \u2192 adjusted counts",
                          PW_THRESHOLD, PRIMARY_WINDOW_WEEKS))
save_fig(pL, "Fig2c_loci_affected_by_clustering", 7, 5)

# ------------------------- 9. TEXT FOR METHODS / RESULTS --------------------
pw_rows <- res %>% filter(rule == rules$rule[1])
w_primary <- pw_rows %>% filter(window_weeks == PRIMARY_WINDOW_WEEKS)
w_52      <- pw_rows %>% filter(window_weeks == 52)
w_none    <- pw_rows %>% filter(is.na(window_weeks))
emp_p     <- res %>% filter(str_detect(as.character(rule), "empirical"),
                            window_weeks == PRIMARY_WINDOW_WEEKS)
bor_p     <- res %>% filter(str_detect(as.character(rule), "borrowed"),
                            window_weeks == PRIMARY_WINDOW_WEEKS)
kap_emp <- conc_tab$pairwise_kappa[conc_tab$snippy_threshold == T_EMP]
kap_25  <- conc_tab$pairwise_kappa[conc_tab$snippy_threshold == 25]

txt <- c(
  "=== TEXT TO ADAPT (numbers are generated by this script) ===",
  "",
  sprintf("Calibration. Among %d within-lineage pairs with PW <= %d, the 95th percentile of the snippy distance was %s SNPs (maximum %s). A snippy threshold of <= %d reproduced PW <= %d with %.1f%% sensitivity (positive predictive value %.1f%%); the smallest threshold reaching 99%% sensitivity was %d. The slope of snippy on PW distance was %.2f, so a borrowed equivalence of 25 mapped SNPs to 10 PW SNVs did not hold for this alignment.",
          q_pw10$n_pairs, PW_THRESHOLD, q_pw10$p95, q_pw10$max, T_EMP, PW_THRESHOLD,
          100 * roc$sensitivity[roc$t == T_EMP], 100 * roc$ppv[roc$t == T_EMP],
          t_emp99, slope_origin),
  "",
  sprintf("Primary definition. Isolates were clustered only within the same site, using PW <= %d and a %d-week window; %d isolates without a full collection date were left unclustered, and %s. Under this definition %d of %d isolates (%.0f%%) were in %d multi-isolate clusters.",
          PW_THRESHOLD, PRIMARY_WINDOW_WEEKS, nrow(undated_check),
          ifelse(nrow(flagged) == 0,
                 "none had a same-site, same-year isolate within the threshold",
                 paste0(nrow(flagged), " had a same-site, same-year isolate within the threshold (",
                        paste(flagged$id, collapse = ", "), ")")),
          w_primary$n_in_cluster, nrow(meta), w_primary$pct_in_cluster,
          w_primary$n_multi_clusters),
  "",
  sprintf("Concordance. Using snippy <= %d, pairwise kappa with PW <= %d was %.2f and the number of clustered isolates was %d; using snippy <= 25 these were %.2f and %d.",
          T_EMP, PW_THRESHOLD, kap_emp, emp_p$n_in_cluster, kap_25, bor_p$n_in_cluster),
  "",
  sprintf("Temporal sensitivity. Extending the window from %d to 52 weeks changed the number of clustered isolates (PW <= %d) from %d to %d, and with no window it was %d. Cluster-adjusted coverage was %.1f%% at %d weeks, %.1f%% at 52 weeks and %.1f%% with no window, against %.1f%% (95%% CI %.1f to %.1f) raw.",
          PRIMARY_WINDOW_WEEKS, PW_THRESHOLD, w_primary$n_in_cluster, w_52$n_in_cluster,
          w_none$n_in_cluster, w_primary$cov_adj, PRIMARY_WINDOW_WEEKS, w_52$cov_adj,
          w_none$cov_adj, raw$cov_raw, raw$raw_lo, raw$raw_hi),
  "",
  sprintf("Overall sensitivity. Across all %d combinations of cluster rule and time window, between %d and %d isolates (%.0f%% to %.0f%%) fell in multi-isolate clusters and cluster-adjusted coverage ranged from %.1f%% to %.1f%%. The cluster definition changed the number of clustered isolates; whether it changed the coverage conclusion is judged from FigS3C.",
          nrow(res), min(res$n_in_cluster), max(res$n_in_cluster),
          min(res$pct_in_cluster), max(res$pct_in_cluster),
          min(res$cov_adj), max(res$cov_adj)),
  "",
  "Notes:",
  "- If your own counts (e.g. 61 for PW <= 10) differ from the numbers above, compare the time-window rule and the handling of isolates with missing month/day.",
  "- The direction in which clustering moves coverage depends on which loci sit in the collapsed clusters (FigS5), not only on how many isolates are collapsed.",
  "- Check calibration panel C of FigS1 before editing the wording about the borrowed conversion."
)
writeLines(txt, file.path(OUTDIR, "summary_text.txt"))
cat(paste(txt, collapse = "\n"), "\n")

message("\nDone. Outputs written to: ", normalizePath(OUTDIR))
print(sessionInfo())