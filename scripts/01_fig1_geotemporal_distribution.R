###############################################################################
# Figure 1. Geographic and temporal distribution of Nigerian neonatal
#           K. pneumoniae bloodstream isolates
#
#   1a  Map of Nigeria: heat map of isolates per geopolitical zone, with a
#       bubble for each sampling site (bubble area = isolates per site)
#   1b  Heat map of isolate counts: x = site + study, y = collection year,
#       faceted by geopolitical zone
#
# Input : neo_isolates_vaccine_paper.xlsx  (Sheet1, one row per isolate)
#         columns used: Neonatal/Non-neonatal, Human/Animal/Environment,
#                       Collection year, Site, State, Region, latitude,
#                       longitude, Study, Names
# Output: results/fig1/Fig1.pdf, Fig1.png (a + b stacked), Fig1a.*, Fig1b.*,
#         results/fig1/Fig1_source_data.csv
#
# Packages: readxl, dplyr, ggplot2, sf, patchwork, scales
#           optional: ggrepel (site labels), geodata or rnaturalearth (map)
###############################################################################

source("scripts/00_config.R")   # installs any missing R packages, sets seed/paths
suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(ggplot2)
  library(sf)
  library(patchwork)
})

# ---- 0. Settings ------------------------------------------------------------
source("scripts/00_config.R")
xlsx_path   <- PATH_XLSX; require_file(xlsx_path, "isolate spreadsheet")
sheet_name  <- "Sheet1"
out_dir     <- make_outdir("fig1")
boundary_shp <- NULL   # optional: path to your own Nigeria admin-1 shapefile/geojson
# (needs a column of state names, e.g. NAME_1, name, shapeName)

# Order of the geopolitical zones in 1b facets
zone_order <- c("North West", "North Central", "North East",
                "South West", "South South", "South East")

# Colours (same pink-to-raspberry ramp in 1a and 1b)
col_low  <- "#FDE7EC"
col_high <- "#A8204E"

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
sf_use_s2(FALSE)   # avoids s2 geometry errors when dissolving states into zones

# ---- 1. Load and tidy isolate data -----------------------------------------
raw <- read_excel(xlsx_path, sheet = sheet_name)

iso <- raw %>%
  filter(`Neonatal/Non-neonatal` == "Neonatal",
         `Human/Animal/Environment` == "Human") %>%
  transmute(
    Names,
    year   = as.integer(`Collection year`),
    Site, State, Region, latitude, longitude,
    Study  = ifelse(is.na(Study), "Unknown study", Study)
  )

if (anyDuplicated(iso$Names)) warning("Duplicate isolate names found in 'Names'.")
if (any(iso$Study == "Unknown study"))
  warning(sum(iso$Study == "Unknown study"),
          " isolate(s) have no Study value; shown as 'Unknown study'. ",
          "Fix in the spreadsheet if the source study is known.")
stopifnot(all(iso$Region %in% zone_order))

message("Isolates in figure: ", nrow(iso),
        " | sites: ", n_distinct(iso$Site),
        " | states: ", n_distinct(iso$State),
        " | zones: ", n_distinct(iso$Region))

# ---- 2. Summary tables ------------------------------------------------------
# per zone
zone_n <- iso %>% count(Region, name = "n_zone")

# per site (one coordinate pair per site)
sites <- iso %>%
  group_by(Region, State, Site, latitude, longitude) %>%
  summarise(n_site = n(), .groups = "drop") %>%
  arrange(desc(n_site))               # draw big bubbles first, small on top
stopifnot(!anyDuplicated(sites$Site)) # a site must have exactly one coordinate

# per site x study x year (Fig 1b)
cells <- iso %>%
  count(Region, Site, Study, year, name = "n") %>%
  mutate(
    Region = factor(Region, levels = zone_order),
    x_lab  = paste0(Site, " (", Study, ")")
  ) %>%
  arrange(Region, Site, Study)
cells$x_lab <- factor(cells$x_lab, levels = unique(cells$x_lab))

write.csv(cells, file.path(out_dir, "Fig1_source_data.csv"), row.names = FALSE)

# ---- 3. Nigeria boundaries and geopolitical zones --------------------------
# State -> zone lookup (36 states + FCT). Names are normalised (lower case,
# letters only) so spelling variants (Nasarawa/Nassarawa, FCT) still match.
norm <- function(x) gsub("[^a-z]", "", tolower(x))

zone_lookup <- c(
  "North Central" = "Benue, Kogi, Kwara, Nasarawa, Nassarawa, Niger, Plateau, Federal Capital Territory, FCT, Abuja",
  "North East"    = "Adamawa, Bauchi, Borno, Gombe, Taraba, Yobe",
  "North West"    = "Jigawa, Kaduna, Kano, Katsina, Kebbi, Sokoto, Zamfara",
  "South East"    = "Abia, Anambra, Ebonyi, Enugu, Imo",
  "South South"   = "Akwa Ibom, Bayelsa, Cross River, Delta, Edo, Rivers",
  "South West"    = "Ekiti, Lagos, Ogun, Ondo, Osun, Oyo"
)
state2zone <- unlist(lapply(names(zone_lookup), function(z) {
  s <- trimws(strsplit(zone_lookup[[z]], ",")[[1]])
  setNames(rep(z, length(s)), norm(s))
}))

get_states <- function(shp = NULL) {
  if (!is.null(shp)) return(st_read(shp, quiet = TRUE))
  # 1st choice: GADM via geodata; 2nd: Natural Earth via rnaturalearth
  out <- tryCatch({
    st_as_sf(geodata::gadm("NGA", level = 1, path = tempdir()))
  }, error = function(e) NULL)
  if (is.null(out))
    out <- tryCatch(rnaturalearth::ne_states(country = "Nigeria", returnclass = "sf"),
                    error = function(e) NULL)
  if (is.null(out))
    stop("Could not download Nigeria boundaries. Install 'geodata' or ",
         "'rnaturalearth' (and check internet), or set boundary_shp.")
  out
}

states <- get_states(boundary_shp) %>% st_transform(4326) %>% st_make_valid()
name_col <- intersect(c("NAME_1", "name", "shapeName", "admin1Name", "ADM1_EN"),
                      names(states))[1]
if (is.na(name_col)) stop("No state-name column found. Columns: ",
                          paste(names(states), collapse = ", "))

states$zone <- unname(state2zone[norm(states[[name_col]])])
if (anyNA(states$zone))
  stop("States without a zone: ",
       paste(states[[name_col]][is.na(states$zone)], collapse = ", "),
       " -> add the spelling to zone_lookup.")

zones <- states %>%
  group_by(zone) %>%
  summarise(.groups = "drop") %>%        # sf: dissolves states into 6 zones
  left_join(zone_n, by = c("zone" = "Region")) %>%
  mutate(n_zone = ifelse(is.na(n_zone), 0L, n_zone),
         lab    = paste0(zone, "\n(n = ", n_zone, ")"))

sites_sf <- st_as_sf(sites, coords = c("longitude", "latitude"),
                     crs = 4326, remove = FALSE)

# Zone label positions (outside the map) and abbreviations for the 1b facet strips
zone_abbr <- c("North West" = "N. West", "North Central" = "N. Central", "North East" = "N. East",
               "South West" = "S. West", "South South" = "S. South", "South East" = "S. East")
zone_xy <- suppressWarnings(sf::st_coordinates(sf::st_point_on_surface(zones)))
lab_df <- zones %>% sf::st_drop_geometry() %>%
  mutate(cx = zone_xy[, 1], cy = zone_xy[, 2]) %>%
  left_join(tibble::tribble(
    ~zone,           ~side,    ~lx,  ~ly,
    "North West",    "west",    1.2, 13.0,
    "North Central", "west",    1.2, 10.0,
    "South West",    "west",    1.2,  7.0,
    "North East",    "east",   16.0, 12.6,
    "South South",   "south",   4.6,  2.9,
    "South East",    "south",   9.8,  2.9), by = "zone") %>%
  mutate(sx = case_when(side == "west" ~ lx + 0.25, side == "east" ~ lx - 0.25, TRUE ~ lx),
         sy = if_else(side == "south", ly + 1.0, ly))

# ---- 4. Fig 1a : map -------------------------------------------------------
p1a <- ggplot() +
  geom_sf(data = zones, aes(fill = n_zone), colour = NA) +
  geom_sf(data = states, fill = NA, colour = "white", linewidth = 0.15) +      # state lines
  geom_sf(data = zones,  fill = NA, colour = "grey35", linewidth = 0.5) +      # zone lines
  geom_segment(data = lab_df, aes(x = sx, y = sy, xend = cx, yend = cy),
               colour = "grey25", linewidth = 0.3, inherit.aes = FALSE) +
  geom_point(data = lab_df, aes(cx, cy), size = 0.9, colour = "black", inherit.aes = FALSE) +
  geom_text(data = filter(lab_df, side == "west"), aes(lx, ly, label = lab), hjust = 1,
            size = 3.8, colour = "black", lineheight = 0.95, inherit.aes = FALSE) +
  geom_text(data = filter(lab_df, side == "east"), aes(lx, ly, label = lab), hjust = 0,
            size = 3.8, colour = "black", lineheight = 0.95, inherit.aes = FALSE) +
  geom_text(data = filter(lab_df, side == "south"), aes(lx, ly, label = lab), hjust = 0.5,
            size = 3.8, colour = "black", lineheight = 0.95, inherit.aes = FALSE) +
  geom_sf(data = sites_sf, aes(size = n_site), shape = 21,
          fill = alpha("#1B3A57", 0.60), colour = "white", stroke = 0.6) +
  scale_fill_gradient(low = col_low, high = col_high, name = "Isolates\nper zone",
                      limits = c(0, NA)) +
  scale_size_area(max_size = 13, breaks = c(1, 5, 10, 20, 30),
                  name = "Isolates\nper site") +
  guides(fill = guide_colourbar(order = 1, barheight = 6),
         size = guide_legend(order = 2, override.aes = list(alpha = 0.8))) +
  coord_sf(xlim = c(-3.6, 19.4), ylim = c(1.6, 14.4), expand = FALSE) +
  theme_void(base_size = 11) +
  theme(legend.position = "right",
        legend.title    = element_text(size = 10.5, colour = "black"),
        legend.text     = element_text(size = 10, colour = "black"),
        plot.margin     = margin(5, 5, 5, 5))

if (requireNamespace("ggrepel", quietly = TRUE)) {
  p1a <- p1a +
    ggrepel::geom_text_repel(
      data = sites_sf, aes(label = Site, geometry = geometry),
      stat = "sf_coordinates", size = 3.1, fontface = "bold",
      colour = "grey10", min.segment.length = 0, segment.size = 0.25,
      box.padding = 0.4, point.padding = 0.3, max.overlaps = Inf, seed = 1)
} else {
  p1a <- p1a + geom_sf_text(data = sites_sf, aes(label = Site), size = 3.1,
                            nudge_y = 0.2, fontface = "bold")
}

# ---- 5. Fig 1b : site+study x year heat map, faceted by zone ---------------
yr_rng <- range(cells$year)
n_cut  <- 0.6 * max(cells$n)             # switch label to white on dark tiles

p1b <- ggplot(cells, aes(x = x_lab, y = year, fill = n)) +
  geom_tile(width = 0.9, height = 0.9) +
  geom_text(aes(label = n, colour = n > n_cut), size = 3.1, show.legend = FALSE) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) +
  scale_fill_gradient(low = "white", high = col_high, name = "n") +
  scale_y_continuous(breaks = seq(yr_rng[1], yr_rng[2], by = 2),
                     limits = c(yr_rng[1] - 0.6, yr_rng[2] + 0.6),
                     expand = c(0, 0)) +
  facet_grid(. ~ Region, scales = "free_x", space = "free_x",
             labeller = labeller(Region = zone_abbr)) +
  labs(x = "Site (study)", y = "Collection year") +
  theme_grey(base_size = 11) +
  theme(
    axis.text.x        = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 9, colour = "black"),
    axis.text.y        = element_text(size = 10.5, colour = "black"),
    axis.title         = element_text(size = 12.5, colour = "black"),
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.spacing.x    = unit(0.25, "lines"),
    strip.text         = element_text(size = 9.5, colour = "black"),
    legend.text        = element_text(size = 10, colour = "black"),
    legend.title       = element_text(size = 10.5, colour = "black"),
    legend.position    = "right"
  )

# ---- 6. Combine and save ----------------------------------------------------
fig1 <- (p1a / p1b) +
  plot_layout(heights = c(1.15, 1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 14))

ggsave(file.path(out_dir, "Fig1.pdf"), fig1, width = 11, height = 12, bg = "white")
ggsave(file.path(out_dir, "Fig1.png"), fig1, width = 11, height = 12, dpi = 300, bg = "white")

# individual panels (handy for journal portals / slides)
ggsave(file.path(out_dir, "Fig1a.pdf"), p1a, width = 7,  height = 6, bg = "white")
ggsave(file.path(out_dir, "Fig1a.png"), p1a, width = 7,  height = 6, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "Fig1b.pdf"), p1b, width = 11, height = 5, bg = "white")
ggsave(file.path(out_dir, "Fig1b.png"), p1b, width = 11, height = 5, dpi = 300, bg = "white")

message("Saved Fig 1 to ", normalizePath(out_dir))