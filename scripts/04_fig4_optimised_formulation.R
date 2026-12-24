###############################################################################
# Figure 4: Nigerian-optimised 20-locus K-locus set
#
# Questions answered
#   1. What 20-locus set would be best for Nigeria?
#        = the 20 most frequent typed K loci in the Nigerian neonatal data
#   2. How much does it overlap with the Stanton et al. top-8-per-region set?
#   3. How much of its apparent advantage remains after cross-validation?
#        Site-blocked (leave one site out) and region-blocked (leave one region
#        out) cross-validation, plus a naive isolate-level 10-fold CV for
#        comparison. Site-level bootstrap intervals throughout.
#
# Fig 4a  raw isolates (every isolate counts 1)
# Fig 4b  cluster-adjusted (each isolate weighted 1 / cluster size, so each
#         cluster counts once; clusters = same site, Pathogenwatch <= 10 SNVs,
#         dates <= 28 days apart, undated isolates unclustered)
#
# Each panel row: (i) coverage against set size, with the estimates at 20 loci
# (points, 95% intervals and numbers) in the same panel, (ii) overlap of the sets.
# Plus Fig4_summary.txt.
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
OUTDIR      <- make_outdir("fig4_optimised_formulation")

PW_THRESHOLD <- 10
TIME_WINDOW  <- 28
N_SET        <- 20      # loci in a formulation
R_MAX        <- 30      # largest set size on the coverage curves
N_BOOT       <- 1000    # site-level bootstrap resamples
N_FOLDS      <- 10      # naive isolate-level CV
N_REPS       <- 20

# Font sizes (pt) for axes: change these to resize all panels
AXIS_TITLE_SIZE <- 16   # x- and y-axis titles
AXIS_TEXT_SIZE  <- 14   # x- and y-axis tick labels
CAT_LABEL_SIZE  <- 12.5 # long category labels (K loci, estimate names, set names)
LEGEND_SIZE     <- 14   # legend text and title

# Sensitivity analysis: the top-8-per-region set (Stanton et al.) was partly built from
# Nigerian BARNARDS genomes from these two sites. The whole comparison is repeated
# without them, so the comparator is not scored on its own training isolates. The
# North West site NW (< 10 isolates) was not part of Stanton et al.'s Nigerian data
# and is kept.
SENS_EXCLUDE_SITES <- c("NK", "NN")

# TOP8_KL (= VACCINE_KL, Stanton et al.) is defined in scripts/00_config.R

KL_COL     <- "klebsiella_pneumo_complex__kaptive__K_locus"
REGION_COL <- "Region"

dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
theme_set(theme_bw(base_size = 11) +
            theme(panel.grid.minor = element_blank(),
                  plot.title = element_text(face = "bold", size = 10.5),
                  plot.subtitle = element_text(size = 8.5)))

SERIES_COLS <- c("Apparent (training data)" = "#0072B2",
                 "Site-blocked CV"          = "#E69F00",
                 "Region-blocked CV"        = "#009E73",
                 "Naive 10-fold CV"         = "#56B4E9",
                 "Top 8 per region"         = "#CC79A7")

# Axis text and labels: black and larger
theme_update(axis.text    = element_text(colour = "black", size = AXIS_TEXT_SIZE),
             axis.title   = element_text(colour = "black", size = AXIS_TITLE_SIZE),
             strip.text   = element_text(colour = "black", size = 10),
             legend.text  = element_text(colour = "black", size = LEGEND_SIZE),
             legend.title = element_text(colour = "black", size = LEGEND_SIZE),
             legend.key.width = grid::unit(1.8, "lines"))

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
pc    <- function(x) sprintf("%.1f", 100 * x)
fmt_k <- function(k) ifelse(abs(k - round(k)) < 1e-9, sprintf("%d", round(k)), sprintf("%.1f", k))
q_ci  <- function(x) as.numeric(quantile(x, c(0.025, 0.975), na.rm = TRUE))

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

# ------------------------- 1. LOAD DATA AND CLUSTERS ------------------------
PW  <- read_dist(PATH_PW)
ids <- sort(rownames(PW)); PW <- PW[ids, ids]

te <- read_csv(PATH_META, show_col_types = FALSE)
names(te) <- tolower(names(te))
te <- te %>% mutate(date = make_date(year, month, day)) %>% select(id, date, site, st)

x <- read_excel(PATH_XLSX, sheet = SHEET) %>%
  mutate(id = case_when(
    as.character(Names) %in% ids           ~ as.character(Names),
    as.character(`Run accession`) %in% ids ~ as.character(`Run accession`),
    TRUE                                   ~ NA_character_))
stopifnot(!anyDuplicated(na.omit(x$id)), REGION_COL %in% names(x))
x$region   <- trimws(as.character(x[[REGION_COL]]))
x$citation <- if ("Citation" %in% names(x)) as.character(x$Citation) else NA_character_
x$study    <- if ("Study" %in% names(x)) as.character(x$Study) else NA_character_

meta <- te %>%
  left_join(x %>% select(id, KL_raw = all_of(KL_COL), region, citation, study), by = "id")
meta <- meta[match(ids, meta$id), ]
stopifnot(identical(meta$id, ids), !anyNA(meta$KL_raw))
meta <- meta %>%
  mutate(KL = if_else(is.na(KL_raw) | str_detect(tolower(KL_raw), "unknown|untypeable|^-$"),
                      "Untypeable", KL_raw))

# Clusters: same site, PW <= threshold, dates within window, undated unclustered
same_site <- outer(meta$site, meta$site, "==")
day_gap   <- abs(outer(as.numeric(meta$date), as.numeric(meta$date), "-"))
A <- (PW <= PW_THRESHOLD) & same_site & !is.na(day_gap) & day_gap <= TIME_WINDOW
diag(A) <- FALSE
meta$cluster <- as.integer(components(graph_from_adjacency_matrix(A * 1, mode = "undirected"))$membership)

# Clusters never span sites, so weights are unchanged when whole sites are removed
meta <- meta %>% group_by(cluster) %>% mutate(cl_size = n()) %>% ungroup() %>%
  mutate(w_raw = 1, w_adj = 1 / cl_size)
meta_sens <- meta %>% filter(!(site %in% SENS_EXCLUDE_SITES))
stopifnot(nrow(meta_sens) < nrow(meta))
message("Sensitivity dataset: excluded ", nrow(meta) - nrow(meta_sens), " of ", nrow(meta),
        " isolates (sites ", paste(SENS_EXCLUDE_SITES, collapse = ", "), "); ",
        nrow(meta_sens), " remain at ", n_distinct(meta_sens$site), " sites.")

# Each site belongs to one region (the most common region recorded for the site)
site_region <- meta %>% count(site, region) %>% group_by(site) %>%
  slice_max(n, n = 1, with_ties = FALSE) %>% ungroup() %>% select(site, region)
multi <- meta %>% distinct(site, region) %>% count(site) %>% filter(n > 1)
if (nrow(multi) > 0) {
  message("Sites with more than one region value (most common used): ",
          paste(multi$site, collapse = ", "))
}

# ------------------------- 2. CV MACHINERY ----------------------------------
# C: sites x loci matrix of (weighted) counts of typed loci; N: weighted isolates
# per site including untypeable. mult: site multiplicities (1 = original sample;
# bootstrap draws use counts of how often each site was resampled). Held-out
# groups are removed with all of their copies, so resampled sites never leak.
build_mats <- function(d) {
  sites <- sort(unique(d$site)); loci <- sort(setdiff(unique(d$KL), "Untypeable"))
  C <- matrix(0, length(sites), length(loci), dimnames = list(sites, loci))
  N <- setNames(numeric(length(sites)), sites)
  for (i in seq_len(nrow(d))) {
    N[d$site[i]] <- N[d$site[i]] + d$w[i]
    if (d$KL[i] != "Untypeable") C[d$site[i], d$KL[i]] <- C[d$site[i], d$KL[i]] + d$w[i]
  }
  list(C = C, N = N, sites = sites, loci = loci)
}

# Coverage of the top-r loci chosen on the same data (apparent), r = 1..rmax.
# Ties are broken alphabetically (loci are stored in alphabetical order).
apparent_curve <- function(C, N, mult, rmax) {
  v <- colSums(C * mult)
  cumsum(v[order(-v)[seq_len(rmax)]]) / sum(mult * N)
}
# Cross-validated coverage: for each held-out group, rank loci on the remaining
# groups and score the top-r on the held-out group; pooled over groups.
cv_curve <- function(C, N, mult, groups, rmax) {
  Ctot <- colSums(C * mult)
  cumk <- numeric(rmax); ntest <- 0
  for (g in groups) {
    mg <- mult[g]
    if (sum(mg) == 0) next
    Cg <- colSums(C[g, , drop = FALSE] * mg)
    v  <- Ctot - Cg
    if (sum(v) == 0) next
    cumk  <- cumk + cumsum(Cg[order(-v)[seq_len(rmax)]])
    ntest <- ntest + sum(mg * N[g])
  }
  cumk / ntest
}
set_cov <- function(C, N, mult, idx) sum(colSums(C * mult)[idx]) / sum(mult * N)

naive_cv <- function(d, loci, n_set, folds, reps) {
  typed <- d$KL != "Untypeable"
  mean(purrr::map_dbl(seq_len(reps), function(r) {
    fold <- sample(rep_len(seq_len(folds), nrow(d)))
    k <- 0; n <- 0
    for (f in seq_len(folds)) {
      tr <- d[fold != f & typed, ]
      v  <- tapply(tr$w, tr$KL, sum)[loci]; v[is.na(v)] <- 0
      top <- loci[order(-v)[seq_len(n_set)]]
      te_f <- d[fold == f, ]
      k <- k + sum(te_f$w[te_f$KL %in% top]); n <- n + sum(te_f$w)
    }
    k / n
  }))
}

# ------------------------- 3. ANALYSIS FOR ONE WEIGHTING --------------------
analyse <- function(d, wcol) {
  d <- d %>% mutate(w = .data[[wcol]])
  M <- build_mats(d); C <- M$C; N <- M$N; sites <- M$sites; loci <- M$loci
  S <- length(sites); rmax <- min(R_MAX, length(loci)); stopifnot(N_SET <= rmax)
  reg_of_site <- site_region$region[match(sites, site_region$site)]
  site_groups   <- as.list(seq_len(S))
  region_groups <- unname(split(seq_len(S), factor(reg_of_site)))
  idx8 <- which(loci %in% TOP8_KL)
  one <- rep(1, S); Ntot <- sum(N)
  
  # Point estimates
  app <- apparent_curve(C, N, one, rmax)
  cvs <- cv_curve(C, N, one, site_groups, rmax)
  cvr <- cv_curve(C, N, one, region_groups, rmax)
  cov8 <- set_cov(C, N, one, idx8)
  set.seed(SEED)
  cvn <- naive_cv(d, loci, N_SET, N_FOLDS, N_REPS)
  
  # The Nigerian-optimised set and its ties at the cut-off
  v_all <- colSums(C); ord <- order(-v_all)
  opt <- loci[ord[seq_len(N_SET)]]
  cutv <- v_all[ord[N_SET]]
  tied <- loci[v_all == cutv]; n_above <- sum(v_all > cutv)
  
  # Site-level bootstrap of the whole procedure
  set.seed(SEED)
  bl <- vector("list", N_BOOT)
  for (b in seq_len(N_BOOT)) {
    mult <- tabulate(sample.int(S, S, replace = TRUE), nbins = S)
    if (sum(mult * N) == 0) next
    bl[[b]] <- list(app = apparent_curve(C, N, mult, rmax),
                    cvs = cv_curve(C, N, mult, site_groups, rmax),
                    cvr = cv_curve(C, N, mult, region_groups, rmax),
                    s8 = set_cov(C, N, mult, idx8))
  }
  bl <- purrr::compact(bl)
  mat <- function(nm) do.call(rbind, purrr::map(bl, nm))
  app_m <- mat("app"); cvs_m <- mat("cvs"); cvr_m <- mat("cvr")
  s8_b <- purrr::map_dbl(bl, "s8")
  qm <- function(m) t(apply(m, 2, quantile, probs = c(0.025, 0.975), na.rm = TRUE))
  
  curve_df <- bind_rows(
    tibble(r = seq_len(rmax), series = "Apparent (training data)", est = app,
           lo = qm(app_m)[, 1], hi = qm(app_m)[, 2]),
    tibble(r = seq_len(rmax), series = "Site-blocked CV", est = cvs,
           lo = qm(cvs_m)[, 1], hi = qm(cvs_m)[, 2]),
    tibble(r = seq_len(rmax), series = "Region-blocked CV", est = cvr,
           lo = qm(cvr_m)[, 1], hi = qm(cvr_m)[, 2]))
  
  a20 <- app[N_SET]; s20 <- cvs[N_SET]; r20 <- cvr[N_SET]
  est <- tibble(
    label = c("Nigerian-optimised: apparent",
              "Nigerian-optimised: site-blocked CV",
              "Nigerian-optimised: region-blocked CV",
              "Nigerian-optimised: naive 10-fold CV (leaks clones)",
              "Top 8 per region (Stanton et al.)"),
    series = c("Apparent (training data)", "Site-blocked CV", "Region-blocked CV",
               "Naive 10-fold CV", "Top 8 per region"),
    est = c(a20, s20, r20, cvn, cov8),
    lo = c(q_ci(app_m[, N_SET])[1], q_ci(cvs_m[, N_SET])[1], q_ci(cvr_m[, N_SET])[1],
           NA, q_ci(s8_b)[1]),
    hi = c(q_ci(app_m[, N_SET])[2], q_ci(cvs_m[, N_SET])[2], q_ci(cvr_m[, N_SET])[2],
           NA, q_ci(s8_b)[2]),
    hollow = c(FALSE, FALSE, FALSE, TRUE, FALSE))
  
  # Optimism and advantage over the top-8-per-region set
  optimism_b <- app_m[, N_SET] - cvs_m[, N_SET]
  adv_app_b  <- app_m[, N_SET] - s8_b
  adv_cv_b   <- cvs_m[, N_SET] - s8_b
  retained_b <- ifelse(adv_app_b > 0.005, adv_cv_b / adv_app_b, NA_real_)
  stat <- tibble(
    measure = c("Optimism (apparent minus site-blocked CV)",
                "Advantage over the top 8 per region set, apparent",
                "Advantage over the top 8 per region set, after site-blocked CV",
                "Share of apparent advantage retained after CV"),
    est = c(a20 - s20, a20 - cov8, s20 - cov8,
            ifelse(a20 - cov8 > 0.005, (s20 - cov8) / (a20 - cov8), NA_real_)),
    lo = c(q_ci(optimism_b)[1], q_ci(adv_app_b)[1], q_ci(adv_cv_b)[1], q_ci(retained_b)[1]),
    hi = c(q_ci(optimism_b)[2], q_ci(adv_app_b)[2], q_ci(adv_cv_b)[2], q_ci(retained_b)[2]),
    is_ratio = c(FALSE, FALSE, FALSE, TRUE))
  
  # Overlap with the top-8-per-region set
  freq <- tibble(KL = loci, k = v_all, p = v_all / Ntot)
  union_loci <- union(opt, TOP8_KL)
  overlap <- tibble(KL = union_loci) %>%
    left_join(freq, by = "KL") %>% mutate(k = replace_na(k, 0), p = replace_na(p, 0)) %>%
    mutate(`Nigerian-optimised` = KL %in% opt,
           `Top 8 per region` = KL %in% TOP8_KL) %>%
    arrange(desc(p), KL)
  jac <- function(a, b) length(intersect(a, b)) / length(union(a, b))
  
  # Held-out performance by site (site-blocked CV, set size N_SET)
  Ctot <- colSums(C)
  site_tab <- purrr::map_dfr(seq_len(S), function(i) {
    v <- Ctot - C[i, ]; top <- order(-v)[seq_len(N_SET)]
    tibble(site = sites[i], region = reg_of_site[i], n = N[i],
           optimised_covered = sum(C[i, top]), top8_covered = sum(C[i, idx8]))
  }) %>% arrange(desc(n))
  
  list(opt = opt, tied = tied, cutv = cutv, n_above = n_above, curve = curve_df,
       est = est, stat = stat, overlap = overlap,
       overlap_sum = tibble(shared = length(intersect(opt, TOP8_KL)),
                            jaccard = jac(opt, TOP8_KL)),
       freq = freq, site_tab = site_tab, Ntot = Ntot, n_iso = nrow(d), S = S,
       n_boot = length(bl), cov8 = cov8,
       opt_in8 = intersect(opt, TOP8_KL), opt_not8 = setdiff(opt, TOP8_KL),
       t8_not_opt = setdiff(TOP8_KL, opt), t8_absent = setdiff(TOP8_KL, loci))
}

res_raw <- analyse(meta, "w_raw")
res_adj <- analyse(meta, "w_adj")
res_raw_s <- analyse(meta_sens, "w_raw")      # sensitivity: without NK and NN
res_adj_s <- analyse(meta_sens, "w_adj")

# ------------------------- 4. PLOTS ----------------------------------------
# Spread label heights so that labels in one column do not overlap
spread_y <- function(y, gap, top, bottom) {
  o <- order(y); ys <- y[o]
  ys[1] <- max(ys[1], bottom)
  for (i in seq_along(ys)[-1]) ys[i] <- max(ys[i], ys[i - 1] + gap)
  if (ys[length(ys)] > top) {
    ys[length(ys)] <- top
    for (i in rev(seq_len(length(ys) - 1))) ys[i] <- min(ys[i], ys[i + 1] - gap)
  }
  out <- numeric(length(y)); out[o] <- ys; out
}

make_row <- function(res, res_s, id, label) {
  # (i) coverage against set size
  st_pts <- res$est %>% filter(series == "Top 8 per region") %>% mutate(r = N_SET)
  p_curve <- ggplot(res$curve, aes(r, 100 * est, colour = series, fill = series)) +
    geom_ribbon(aes(ymin = 100 * lo, ymax = 100 * hi), alpha = 0.12, colour = NA) +
    geom_line(linewidth = 0.9) +
    geom_vline(xintercept = N_SET, linetype = 2, colour = "grey40") +
    geom_pointrange(data = st_pts, aes(x = r, y = 100 * est, ymin = 100 * lo, ymax = 100 * hi),
                    shape = 18, size = 0.55, inherit.aes = FALSE,
                    colour = unname(SERIES_COLS[st_pts$series])) +
    scale_colour_manual(values = SERIES_COLS, name = NULL,
                        breaks = c("Apparent (training data)", "Site-blocked CV", "Region-blocked CV")) +
    scale_fill_manual(values = SERIES_COLS, guide = "none") +
    scale_y_continuous(limits = c(0, 100)) +
    labs(x = "Number of loci in the set\n(ranked by frequency)", y = "Coverage (%)",
         title = sprintf("%s. %s: coverage by set size", id, label),
         subtitle = "Lines: Nigerian-ranked sets; ribbons: site-bootstrap 95% CI;\npink diamond: top 8 per region set") +
    theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 3))
  
  # (ii) overlap of the sets
  ov_long <- res$overlap %>%
    mutate(label = sprintf("%s  %s%% (n=%s)", KL, pc(p), fmt_k(k))) %>%
    pivot_longer(c(`Nigerian-optimised`, `Top 8 per region`),
                 names_to = "set", values_to = "member") %>%
    mutate(set = factor(set, c("Nigerian-optimised", "Top 8 per region")),
           label = factor(label, levels = rev(unique(label))))
  set_cols <- c("Nigerian-optimised" = "#0072B2", "Top 8 per region" = "#CC79A7")
  p_overlap <- ggplot(ov_long, aes(set, label)) +
    geom_point(data = filter(ov_long, member), aes(colour = set), size = 3.3) +
    scale_colour_manual(values = set_cols, guide = "none") +
    scale_x_discrete(position = "top") +
    labs(x = NULL, y = NULL, title = "Overlap of the sets",
         subtitle = sprintf("Rows: loci in either set, by Nigerian frequency (%% of group);\nshared: %d of %d",
                            res$overlap_sum$shared, N_SET)) +
    # .top is needed because the x axis is drawn at the top
    theme(axis.text.x.top = element_text(angle = 30, hjust = 0, size = CAT_LABEL_SIZE),
          axis.text.y = element_text(size = CAT_LABEL_SIZE),
          panel.grid.major = element_line(colour = "grey92"),
          plot.margin = margin(5.5, 45, 5.5, 5.5))
  
  # (iii) coverage at N_SET loci, all isolates and the sensitivity analysis
  ds_all  <- "All isolates"
  ds_sens <- sprintf("Excluding %s (n = %s)", paste(SENS_EXCLUDE_SITES, collapse = " and "), fmt_k(res_s$Ntot))
  nm_lev  <- c("Apparent", "Site-blocked CV", "Region-blocked CV", "Naive 10-fold CV (leaks clones)",
               "Top 8 per region")
  est <- bind_rows(res$est %>% mutate(dataset = ds_all),
                   res_s$est %>% mutate(dataset = ds_sens)) %>%
    mutate(name = recode(series, "Apparent (training data)" = "Apparent",
                         "Naive 10-fold CV" = "Naive 10-fold CV (leaks clones)"),
           name = factor(name, levels = rev(nm_lev)),
           dataset = factor(dataset, levels = c(ds_all, ds_sens)),
           x_txt = 100 * coalesce(hi, est) + 1.5)
  adv_txt <- function(r, lab) {
    a <- r$stat
    sprintf("%s: optimism %s pts; advantage over top 8 per region: apparent %+.1f, after CV %+.1f pts (%s to %s)",
            lab, pc(a$est[1]), 100 * a$est[2], 100 * a$est[3], pc(a$lo[3]), pc(a$hi[3]))
  }
  cap_txt <- paste(c(strwrap(adv_txt(res, "All isolates"), 80),
                     strwrap(adv_txt(res_s, "Excluding overlap"), 80)), collapse = "\n")
  p_est <- ggplot(est, aes(100 * est, name, colour = series)) +
    geom_linerange(aes(xmin = 100 * lo, xmax = 100 * hi), orientation = "y",
                   linewidth = 0.8, na.rm = TRUE) +
    geom_point(aes(shape = hollow), size = 3, stroke = 0.9) +
    geom_text(aes(x = x_txt, label = sprintf("%.1f", 100 * est)), hjust = 0, size = 3.4,
              colour = "black") +
    scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 1), guide = "none") +
    scale_colour_manual(values = SERIES_COLS, guide = "none") +
    scale_x_continuous(limits = c(0, 112), breaks = seq(0, 100, 20)) +
    facet_grid(dataset ~ ., scales = "free_y", space = "free_y") +
    labs(x = sprintf("Coverage with %d loci (%%)", N_SET), y = NULL,
         title = "Apparent versus cross-validated coverage",
         subtitle = "Points with site-bootstrap 95% CI. Lower panel: NK and NN removed, where\nStanton et al. used Nigerian genomes",
         caption = cap_txt) +
    theme(panel.grid.major.y = element_line(colour = "grey92"),
          axis.text.y = element_text(size = CAT_LABEL_SIZE),
          strip.text = element_text(size = 9.5),
          plot.caption = element_text(hjust = 0, size = 9, colour = "black"))
  
  p_curve | p_overlap | p_est
}

row_a <- make_row(res_raw, res_raw_s, "4a", "Raw isolates") + plot_layout(widths = c(1.05, 0.85, 1.2))
row_b <- make_row(res_adj, res_adj_s, "4b", "Cluster-adjusted") + plot_layout(widths = c(1.05, 0.85, 1.2))
n_rows <- max(nrow(res_raw$overlap), nrow(res_adj$overlap))
h_row  <- max(8, 0.26 * n_rows + 2.5)   # taller, so larger K-locus labels do not collide

# Manuscript Fig 4 = raw isolates (row a); Suppl Fig 3 = cluster-adjusted (row b)
save_fig(row_a, "Fig4_optimised_formulation_raw", 21, h_row)
save_fig(row_b, "SuppFig3_optimised_formulation_cluster_adjusted", 21, h_row)

# ------------------------- 5. SUMMARY DOCUMENT (plain text) -----------------
analysis_block <- function(res, title, wdesc) {
  set_tab <- res$freq %>% arrange(desc(p), KL) %>% slice_head(n = N_SET) %>%
    transmute(Rank = row_number(), `K locus` = KL, `Isolates (weighted)` = fmt_k(k),
              `% of group` = pc(p),
              `In top 8 per region set` = ifelse(KL %in% TOP8_KL, "yes", "no"))
  est_tab <- res$est %>%
    transmute(Estimate = label, `Coverage (%)` = pc(est),
              `95% CI (site bootstrap)` = ifelse(is.na(lo), "not estimated",
                                                 sprintf("%s to %s", pc(lo), pc(hi))))
  stat_tab <- res$stat %>%
    transmute(Measure = measure,
              Estimate = ifelse(is.na(est), "not defined",
                                ifelse(is_ratio, sprintf("%.0f%%", 100 * est), sprintf("%+.1f pts", 100 * est))),
              `95% CI (site bootstrap)` = ifelse(is.na(lo), "not estimated",
                                                 ifelse(is_ratio, sprintf("%.0f%% to %.0f%%", 100 * lo, 100 * hi),
                                                        sprintf("%+.1f to %+.1f", 100 * lo, 100 * hi))))
  site_out <- res$site_tab %>%
    transmute(Site = site, Region = region, `Held-out n` = fmt_k(n),
              `Covered by optimised set` = fmt_k(optimised_covered),
              `Covered by top 8 per region set` = fmt_k(top8_covered))
  c(h(title, "-"),
    para(sprintf("Group: %s. Group size %s (from %d isolates at %d sites).", wdesc, fmt_k(res$Ntot), res$n_iso, res$S)),
    h("Nigerian-optimised 20-locus set", "."),
    txt_table(set_tab),
    para(sprintf("Cut-off: %d loci rank strictly above the 20th place; %d loci are tied at the cut-off count (%s), so the set is not unique. Ties are broken alphabetically here. The tied loci are: %s.",
                 res$n_above, length(res$tied), fmt_k(res$cutv), paste(res$tied, collapse = ", "))),
    h("Overlap with the top-8-per-region set", "."),
    para(sprintf("Shared with the top-8-per-region set: %d of %d loci (Jaccard %.2f).",
                 res$overlap_sum$shared, N_SET, res$overlap_sum$jaccard)),
    para("In the optimised set and the top-8-per-region set: ", paste(res$opt_in8, collapse = ", "), "."),
    para("In the optimised set but not the top-8-per-region set: ", paste(res$opt_not8, collapse = ", "), "."),
    para("In the top-8-per-region set but not the optimised set: ", paste(res$t8_not_opt, collapse = ", "),
         if (length(res$t8_absent) > 0) paste0(" (not observed at all in these isolates: ", paste(res$t8_absent, collapse = ", "), ")") else "", "."),
    h(sprintf("Coverage with %d loci", N_SET), "."),
    txt_table(est_tab),
    h("Optimism and advantage", "."),
    txt_table(stat_tab),
    h("Held-out performance by site (site-blocked CV)", "."),
    txt_table(site_out))
}

# Side-by-side comparison with and without the overlapping sites
cmp_row <- function(res, lab, ds) {
  e <- function(s) res$est %>% filter(series == s)
  ci <- function(x) ifelse(is.na(x$lo), pc(x$est), sprintf("%s (%s to %s)", pc(x$est), pc(x$lo), pc(x$hi)))
  tibble(Weighting = lab, Data = ds, `Isolates (n)` = fmt_k(res$Ntot), `Sites (n)` = res$S,
         `Top 8 per region` = ci(e("Top 8 per region")),
         `Optimised, apparent` = ci(e("Apparent (training data)")),
         `Optimised, site-blocked CV` = ci(e("Site-blocked CV")),
         `Advantage after CV, pts (95% CI)` = sprintf("%+.1f (%+.1f to %+.1f)", 100 * res$stat$est[3],
                                                      100 * res$stat$lo[3], 100 * res$stat$hi[3]))
}
ds_s <- paste("without", paste(SENS_EXCLUDE_SITES, collapse = " and "))
sens_block <- c(
  h("4. SENSITIVITY TO OVERLAP WITH THE STANTON ET AL. DATA: SUMMARY", "-"),
  para(sprintf("Coverage (%%) with %d loci, all isolates and without sites %s (their Nigerian BARNARDS genomes overlap the data used to build the top-8-per-region set). Intervals are site-bootstrap 95%% intervals. Fewer sites make the intervals wider.",
               N_SET, paste(SENS_EXCLUDE_SITES, collapse = " and "))),
  txt_table(bind_rows(cmp_row(res_raw, "Raw", "all isolates"), cmp_row(res_raw_s, "Raw", ds_s),
                      cmp_row(res_adj, "Cluster-adjusted", "all isolates"), cmp_row(res_adj_s, "Cluster-adjusted", ds_s))))

sm <- c(
  h("FIGURE 4 SUMMARY: NIGERIAN-OPTIMISED 20-LOCUS FORMULATION"),
  para(sprintf("Generated %s.", format(Sys.Date()))),
  h("1. METHOD", "-"),
  bullets(
    sprintf("Nigerian-optimised set: the %d most frequent typed K loci in the data (untypeable isolates cannot be included but stay in the denominator).", N_SET),
    "Top 8 per region (Stanton et al.): the 20 loci that rank in the top 8 of any region. It is a fixed set, so its coverage needs no cross-validation, although it was built partly from Nigerian BARNARDS genomes that are in this dataset.",
    "Apparent coverage: the optimised set scored on the same isolates used to choose it, which is optimistic.",
    "Site-blocked CV (primary): for each site, loci are ranked on all other sites and the top 20 are scored on the held-out site; results are pooled across sites. Region-blocked CV does the same leaving out whole geopolitical regions. Naive 10-fold CV (isolate-level, repeated) is shown for comparison only: clones in training and test folds make it too optimistic.",
    sprintf("Intervals: percentile intervals from %d resamples of sites with replacement, repeating the whole selection and cross-validation procedure in each resample (resampled copies of a site are held out together).", N_BOOT),
    "Fig 4a counts every isolate once. Fig 4b weights each isolate 1 / cluster size, so each genomic cluster counts once (clusters: same site, Pathogenwatch <= 10 SNVs, dates <= 28 days apart, undated isolates unclustered).",
    sprintf("The main analysis uses all Nigerian neonatal isolates, including the BARNARDS genomes. Sensitivity analysis: the whole comparison (set selection, cross-validation, bootstrap) is repeated without sites %s, whose Nigerian BARNARDS genomes overlap the data that Stanton et al. used. Site NW (fewer than 10 isolates) was not tested by Stanton et al. and is kept.",
            paste(SENS_EXCLUDE_SITES, collapse = " and "))),
  analysis_block(res_raw, "2. FIG 4A: RAW ISOLATES", "raw counts, each isolate weighted 1"),
  analysis_block(res_adj, "3. FIG 4B: CLUSTER-ADJUSTED", "each isolate weighted 1 / cluster size"),
  sens_block,
  analysis_block(res_raw_s, sprintf("5. SENSITIVITY, FIG 4A WITHOUT %s: RAW ISOLATES", paste(SENS_EXCLUDE_SITES, collapse = " AND ")),
                 "raw counts, each isolate weighted 1"),
  analysis_block(res_adj_s, sprintf("6. SENSITIVITY, FIG 4B WITHOUT %s: CLUSTER-ADJUSTED", paste(SENS_EXCLUDE_SITES, collapse = " AND ")),
                 "each isolate weighted 1 / cluster size"),
  h("7. INTERPRETATION NOTES", "-"),
  bullets(
    "The apparent advantage of a set chosen on the same data is largely an artefact of fitting: rare loci seen once or twice are picked up in training data but do not recur at other sites.",
    "With about 15 sites, many with very few isolates, the cross-validated estimates and the intervals are wide. A negative or zero cross-validated advantage means the data cannot show that a Nigeria-specific set would beat the top-8-per-region set, not that it would be worse.",
    "The top-8-per-region set contains loci contributed by Nigerian BARNARDS clones (for example KL28, KL53 and KL116). Its coverage at those sites is therefore itself optimistic; the sensitivity analysis (sections 4 to 6) repeats the comparison without sites NK and NN.",
    "Cross-reactivity between K types is not modelled; coverage here assumes exact locus matches."))
writeLines(unlist(sm), file.path(OUTDIR, "Fig4_summary.txt"))

# Suppl Table 3: held-out performance by site (site-blocked CV), raw and cluster-adjusted,
# with and without the sites that overlap the Stanton et al. data
suppt3 <- bind_rows(
  res_raw$site_tab   %>% mutate(weighting = "Raw isolates",     data = "With all sites"),
  res_raw_s$site_tab %>% mutate(weighting = "Raw isolates",     data = paste("Without", paste(SENS_EXCLUDE_SITES, collapse = " and "))),
  res_adj$site_tab   %>% mutate(weighting = "Cluster-adjusted", data = "With all sites"),
  res_adj_s$site_tab %>% mutate(weighting = "Cluster-adjusted", data = paste("Without", paste(SENS_EXCLUDE_SITES, collapse = " and "))))
write_csv(suppt3, file.path(OUTDIR, "SuppTable3_site_blocked_cv_by_site.csv"))

message("\nDone. Figures and Fig4_summary.txt written to: ", normalizePath(OUTDIR))
print(sessionInfo())