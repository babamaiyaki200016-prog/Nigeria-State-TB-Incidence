# =============================================================================
# Sub-national TB, Nigeria — DELIVERABLE MAPS (choropleths)
# The state-level TB incidence surface that does not exist anywhere else,
# on the Kenya-report template model: a burden map + a detection-gap map +
# a policy typology map.
#
# Design (dataviz): magnitude -> sequential single-hue light->dark (viridis,
# perceptually uniform + CVD-safe); typology -> Okabe-Ito CVD-safe categorical;
# identity never colour-alone (state labels); recessive borders; source/caveat.
# Input: tb_state_incidence_2023_refined.csv (+ population for rates).
# =============================================================================

suppressMessages({library(sf); library(ggplot2); library(rnaturalearth)
                  library(viridis); library(patchwork); library(ggspatial)})
out_dir <- file.path("data", "tb_ntblcp")
fig_dir <- file.path("analysis", "tb_subnational", "figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# --- data (Monte Carlo estimates with 95% intervals) ------------------------
d   <- read.csv(file.path(out_dir, "tb_state_incidence_2023_montecarlo.csv"),
                stringsAsFactors = FALSE)
d$inc_rate      <- d$rate_med
d$detection     <- d$det_med
d$missing_final <- d$inc_med - d$tb_cases_2023

# policy typology (relabelled; MC output) -> 4 CVD-safe display categories
d$typology <- ifelse(grepl("Under-detected", d$typology),
                     "Under-detected burden (invest in case-finding)",
              ifelse(grepl("well-detected", d$typology),
                     "High burden, well-detected (sustain)",
              ifelse(grepl("Uncertain", d$typology),
                     "Uncertain - requires data audit", "Intermediate")))

# --- boundaries + safe join --------------------------------------------------
nga <- ne_states(country = "Nigeria", returnclass = "sf")["name"]
nga$state <- nga$name
nga$state[nga$state == "Federal Capital Territory"] <- "FCT"
nga$state[nga$state == "Nassarawa"] <- "Nasarawa"
g <- merge(nga, d, by = "state")
stopifnot(nrow(g) == 37)                        # no silent drops
lab <- suppressWarnings(sf::st_point_on_surface(g))
lab <- cbind(sf::st_drop_geometry(lab)[, c("state")],
             as.data.frame(sf::st_coordinates(lab)))
names(lab) <- c("state", "X", "Y")

base_theme <- theme_void(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(size = 9, colour = "grey30"),
        legend.position = "right", legend.key.height = unit(11, "pt"))
labs_layer <- geom_text(data = lab, aes(X, Y, label = state),
                        size = 1.9, colour = "grey15", check_overlap = TRUE)

# scale bar + north arrow (added to every map canvas)
carto <- list(
  annotation_scale(location = "bl", width_hint = 0.28, height = unit(1.6, "mm"),
                   text_cex = 0.55, pad_y = unit(2, "mm")),
  annotation_north_arrow(location = "tr", which_north = "true",
                         height = unit(8, "mm"), width = unit(7, "mm"),
                         style = north_arrow_fancy_orienteering(text_size = 6)),
  coord_sf(expand = FALSE))

# --- Map A: estimated incidence RATE (sequential magma) ----------------------
mapA <- ggplot(g) +
  geom_sf(aes(fill = inc_rate), colour = "white", linewidth = 0.2) +
  labs_layer +
  scale_fill_viridis_c(option = "magma", direction = -1, name = "per 100k") +
  labs(title = "A. Estimated TB incidence, 2023",
       subtitle = "Modelled true burden per 100,000") +
  carto + base_theme

# --- Map B: undetected (missing) cases (sequential) --------------------------
mapB <- ggplot(g) +
  geom_sf(aes(fill = missing_final), colour = "white", linewidth = 0.2) +
  labs_layer +
  scale_fill_viridis_c(option = "viridis", direction = -1, name = "cases",
                       labels = scales::comma) +
  labs(title = "B. Estimated undetected TB cases, 2023",
       subtitle = "Where cases are being missed") +
  carto + base_theme

# --- Map C: policy typology (Okabe-Ito CVD-safe categorical) ------------------
oi <- c("Under-detected burden (invest in case-finding)" = "#D55E00",
        "High burden, well-detected (sustain)"           = "#0072B2",
        "Uncertain - requires data audit"                = "#E69F00",
        "Intermediate"                                    = "#CCCCCC")
g$typology <- factor(g$typology, levels = names(oi))
mapC <- ggplot(g) +
  geom_sf(aes(fill = typology), colour = "white", linewidth = 0.2) +
  labs_layer +
  scale_fill_manual(values = oi, name = NULL, drop = FALSE) +
  labs(title = "C. Policy typology: what each state needs",
       subtitle = "Same high notifications mean opposite things - detection vs burden") +
  carto + base_theme + theme(legend.position = "bottom",
                             legend.text = element_text(size = 7.5))

cap <- paste0("Source: NTBLCP 2023 notifications + WHO national estimate 499,000 (326,000-709,000); ",
  "incidence modelled (deprivation~burden, GeneXpert~detection), benchmarked to national,\n",
  "Monte Carlo 95% intervals, 2018 nine-state ranking validation (r=0.95). ",
  "Estimates, not measurements: no sub-national TB prevalence survey exists.")

combined <- (mapA | mapB) / mapC +
  plot_layout(heights = c(1, 1.35)) +
  plot_annotation(
    title = "Sub-national tuberculosis burden in Nigeria, 2023",
    subtitle = "State-level incidence and the detection gap - not published by WHO or NTBLCP",
    caption = cap,
    theme = theme(plot.title = element_text(face="bold", size=15),
                  plot.subtitle = element_text(size=10, colour="grey30"),
                  plot.caption = element_text(size=7, colour="grey40", hjust=0),
                  plot.margin = margin(6, 6, 6, 6)))

ggsave(file.path(fig_dir, "tb_nigeria_deliverable_maps.png"), combined,
       width = 11, height = 9.5, dpi = 300, bg = "white")
ggsave(file.path(fig_dir, "tb_map_A_incidence.png"), mapA, width=6.5, height=6, dpi=300, bg="white")
ggsave(file.path(fig_dir, "tb_map_B_missing.png"),   mapB, width=6.5, height=6, dpi=300, bg="white")
ggsave(file.path(fig_dir, "tb_map_C_typology.png"),  mapC, width=7,   height=6.5, dpi=300, bg="white")
cat("Wrote 4 PNGs to", fig_dir, "\n")
cat(sprintf("Incidence rate range: %.0f (%s) to %.0f (%s) per 100k\n",
    min(d$inc_rate), d$state[which.min(d$inc_rate)],
    max(d$inc_rate), d$state[which.max(d$inc_rate)]))
print(table(d$typology))
# =============================================================================
