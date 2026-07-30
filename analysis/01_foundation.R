# =============================================================================
# Sub-national TB incidence for Nigeria — FOUNDATION (Layer 1 + benchmark)
# Source: NTBLCP 2023 Annual TB Report. Every number cites its figure/page.
# See data/tb_ntblcp/README.md for provenance and data-quality flags.
#
# This is deliberately the DESCRIPTIVE first deliverable:
#   Layer 1  = state notification RATE (given by the report; detected TB, not incidence)
#   + a first diagnostic that visualises the incidence-vs-detection confounding
#     that the later Bayesian small-area model (Layer 2) must resolve.
#
# Analysis in R (project convention). Requires: ggplot2 (optional for the plot).
# =============================================================================

suppressWarnings(suppressMessages({
  have_ggplot <- requireNamespace("ggplot2", quietly = TRUE)
}))

out_dir <- file.path("data", "tb_ntblcp")
fig_dir <- file.path("analysis", "tb_subnational", "figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# -----------------------------------------------------------------------------
# 1. STATE CROSS-SECTION, 2023
# -----------------------------------------------------------------------------

# Figure 13 (p.28): Case Notification Rate /100,000, all forms of TB, 2023.
cnr <- c(
  Sokoto = 537, Osun = 463, Kaduna = 332, Rivers = 303, Kano = 244,
  Nasarawa = 242, Kebbi = 240, Katsina = 214, Anambra = 195, `Akwa Ibom` = 170,
  Taraba = 165, Kogi = 160, FCT = 153, Zamfara = 148, Oyo = 141,
  `Cross River` = 129, Lagos = 128, Niger = 128, Bauchi = 124, Jigawa = 124,
  Benue = 113, Adamawa = 111, Ogun = 103, Plateau = 92, Imo = 90,
  Delta = 89, Borno = 89, Yobe = 80, Gombe = 78, Ebonyi = 78,
  Abia = 77, Ondo = 74, Enugu = 69, Kwara = 48, Bayelsa = 39,
  Edo = 38, Ekiti = 13
)

# Figure 14 (p.28): proportional increase in TB case NUMBERS, 2022 -> 2023 (%).
pct_increase <- c(
  Jigawa = 71, `Akwa Ibom` = 66, Kebbi = 61, Anambra = 54, Kaduna = 50,
  Ebonyi = 48, Enugu = 45, Zamfara = 44, Sokoto = 43, Kogi = 42,
  Borno = 40, Kano = 39, Kwara = 35, Nasarawa = 33, FCT = 33,
  Imo = 30, Delta = 30, Plateau = 28, Benue = 28, Rivers = 26,
  Niger = 25, Bayelsa = 22, Adamawa = 20, `Cross River` = 19, Bauchi = 19,
  Taraba = 17, Ondo = 17, Ekiti = 15, Katsina = 14, Abia = 14,
  Yobe = 14, Osun = 12, Oyo = 8, Gombe = 7, Lagos = 7,
  Ogun = 3, Edo = 3
)

# Figure 3 (p.18): GeneXpert MTB/RIF coverage = % of LGAs with GeneXpert, by state.
# DATA-QUALITY FLAG: the figure prints "Katsina" twice (57% and 38%) and omits
# Kaduna. We keep Katsina = 57% (1st) and assign the 38% value to Kaduna, FLAGGED.
xpert_cov <- c(
  FCT = 100, Lagos = 100, Nasarawa = 77, Enugu = 76, Benue = 73,
  Ogun = 70, Bauchi = 65, Gombe = 64, Bayelsa = 63, Plateau = 59,
  Anambra = 57, Katsina = 57, `Cross River` = 56, Ondo = 56, Niger = 52,
  Rivers = 52, Kwara = 50, Delta = 48, Abia = 47, Ebonyi = 46,
  Edo = 44, Imo = 44, Taraba = 44, Zamfara = 43, `Akwa Ibom` = 39,
  Oyo = 39, Sokoto = 39, Kaduna = 38, Kebbi = 38, Osun = 37,   # Kaduna = FLAGGED
  Kano = 36, Adamawa = 33, Jigawa = 33, Kogi = 33, Ekiti = 31,
  Yobe = 29, Borno = 19
)
xpert_flag <- c(Kaduna = "Fig3 label ambiguous: printed 'Katsina', assigned to Kaduna")

# Community-based case-finding contribution (p.49), for the 12 "strategic" states only.
community_contrib <- c(
  Nasarawa = 48, FCT = 19, Kogi = 74, Kaduna = 49, Kano = 43, Katsina = 71,
  Sokoto = 22, Anambra = 63, Delta = 33, Rivers = 66, Osun = 70, Oyo = 51
)

states <- sort(unique(c(names(cnr), names(pct_increase), names(xpert_cov))))
state <- data.frame(
  state              = states,
  cnr_2023           = cnr[states],
  pct_increase_22_23 = pct_increase[states],
  xpert_lga_cov_2023 = xpert_cov[states],
  community_contrib  = community_contrib[states],
  flag               = xpert_flag[states],
  row.names = NULL, stringsAsFactors = FALSE
)

stopifnot(nrow(state) == 37)  # 36 states + FCT

# -----------------------------------------------------------------------------
# 2. LAYER 1 OUTPUT — ranked notification rate (this is DETECTED TB, not incidence)
# -----------------------------------------------------------------------------
ranked <- state[order(-state$cnr_2023), c("state", "cnr_2023", "xpert_lga_cov_2023")]
cat("\n== Layer 1: state TB notification rate /100k, 2023 (detected, NOT incidence) ==\n")
cat("Top 5 :", paste(head(ranked$state, 5), collapse = ", "), "\n")
cat("Bottom 5:", paste(tail(ranked$state, 5), collapse = ", "), "\n")
cat(sprintf("National CNR 2023 = 165/100k (Fig 38). Range %d (%s) to %d (%s).\n",
            max(state$cnr_2023), ranked$state[1],
            min(state$cnr_2023), ranked$state[nrow(ranked)]))

# -----------------------------------------------------------------------------
# 3. FIRST DIAGNOSTIC — the incidence-vs-detection confounding, made visible
#    High CNR + high Xpert coverage  -> notification likely driven by DETECTION
#    High CNR + low  Xpert coverage  -> notification likely driven by true BURDEN
#    This is exactly what Layer 2 (Bayesian small-area model) must disentangle.
# -----------------------------------------------------------------------------
med_cnr  <- median(state$cnr_2023)
med_xcov <- median(state$xpert_lga_cov_2023, na.rm = TRUE)
state$quadrant <- with(state, ifelse(
  cnr_2023 >= med_cnr & xpert_lga_cov_2023 <  med_xcov, "high CNR / low coverage (burden?)",
  ifelse(cnr_2023 >= med_cnr & xpert_lga_cov_2023 >= med_xcov, "high CNR / high coverage (detection?)",
  ifelse(cnr_2023 <  med_cnr & xpert_lga_cov_2023 <  med_xcov, "low CNR / low coverage (under-detecting?)",
         "low CNR / high coverage (genuinely lower burden?)"))))
cat("\n== Diagnostic quadrants (median split CNR/xpert-coverage) ==\n")
print(table(state$quadrant))
cat("\nStates high-burden-rate BUT low diagnostic coverage (priority to watch):\n  ",
    paste(state$state[state$quadrant == "high CNR / low coverage (burden?)"], collapse = ", "), "\n")

if (have_ggplot) {
  library(ggplot2)
  p <- ggplot(state, aes(xpert_lga_cov_2023, cnr_2023, label = state)) +
    geom_hline(yintercept = med_cnr, linetype = 3, colour = "grey60") +
    geom_vline(xintercept = med_xcov, linetype = 3, colour = "grey60") +
    geom_point(colour = "#2b6cb0") +
    geom_text(size = 2.6, vjust = -0.6, check_overlap = TRUE) +
    labs(title = "Detected TB vs diagnostic access, Nigerian states, 2023",
         subtitle = "Notification rate is incidence x detection: quadrants hint which dominates",
         x = "GeneXpert coverage (% of LGAs) — a detection proxy (Fig 3)",
         y = "TB case notification rate /100k (Fig 13)",
         caption = "NTBLCP 2023 Annual Report. Descriptive only; not incidence.") +
    theme_minimal(base_size = 11)
  ggsave(file.path(fig_dir, "layer1_cnr_vs_xpert_2023.png"),
         p, width = 9, height = 6.5, dpi = 300)
  cat("\nWrote", file.path(fig_dir, "layer1_cnr_vs_xpert_2023.png"), "\n")
}

# -----------------------------------------------------------------------------
# 4. NATIONAL BENCHMARK SERIES (what the state model must sum to)
# -----------------------------------------------------------------------------
# NOTIFIED counts are actual counts, consistent across reports -> reliable.
#   2015 (90584) added from an NTBLCP 2015-2022 national compilation.
#   2016-2023 from the 2023 report (Fig 10, p.25).
# EST_BURDEN: use ONE vintage only. Values below are the 2023-report back-series
#   (Fig 10). DATA-QUALITY FLAG: a separate NTBLCP annual-report compilation gives
#   DIFFERENT burden for early years (2016=418965, 2017=428569, 2019=440698) -
#   the signature of mixed WHO estimate vintages (burden is re-estimated yearly).
#   Do NOT stitch vintages. Before using gaps/coverage, reconcile burden to a single
#   source (recommended: WHO Global TB Report downloadable CSV). 2015 burden left NA
#   because the 2023-report back-series (this vintage) does not report it.
national <- data.frame(
  year          = 2015:2023,
  est_burden    = c(NA, 405305, 418965, 430821, 443014, 453170, 465994, 479182, 492743),
  notified      = c(90584, 100433, 104904, 106533, 120266, 138591, 207785, 285561, 371019),
  # 2015-2021 CNR: WHO Nigeria NSP for TB 2021-2026, Table 7 (Programme
  #   performance indicators 2015-2022) - includes 2015=50.3 (was NA).
  # 2022-2023: 2023 report Fig 38. Series joins consistently at 2021 = 98.
  cnr_per_100k  = c(50.3, 55.8, 57.0, 54.0, 60.0, 67.0, 98.0, 131, 165)
)
national$detection_ratio <- round(national$notified / national$est_burden, 3)
cat("\n== National benchmark (state estimates must sum to est_burden) ==\n")
cat(sprintf("2023 national case-detection ratio = %.1f%% (%d notified / %d estimated)\n",
            100 * national$detection_ratio[national$year == 2023],
            national$notified[national$year == 2023],
            national$est_burden[national$year == 2023]))

# Table 2 (p.16): scale-up of diagnostic infrastructure — the IDENTIFICATION LEVER.
# The notification surge tracks GeneXpert growth, not a real doubling of incidence.
infrastructure <- data.frame(
  year        = 2011:2023,
  dots        = c(4387, 5057, 5383, 5727, 5861, 6619, 7389, 9625, 12606, 17699, 19000, 20148, 22004),
  microscopy  = c(1229, 1366, 1473, 1687, 1835, 2371, 2856, 2786, 3220, 3400, 3503, 3503, 3503),
  genexpert   = c(7, 32, 50, 96, 201, 318, 390, 398, 398, 403, 493, 503, 513)
)

# -----------------------------------------------------------------------------
# 5. WRITE TIDY OUTPUTS
# -----------------------------------------------------------------------------
write.csv(state,          file.path(out_dir, "ntblcp_2023_state.csv"),        row.names = FALSE)
write.csv(national,       file.path(out_dir, "ntblcp_national_timeseries.csv"), row.names = FALSE)
write.csv(infrastructure, file.path(out_dir, "ntblcp_infrastructure.csv"),    row.names = FALSE)
cat("\nWrote 3 tidy CSVs to", out_dir, "\n")

# -----------------------------------------------------------------------------
# NEXT (Layer 2 needs):
#   (a) earlier NTBLCP annual reports (2015-2022) -> full state x year panel
#   (b) NBS/WorldPop 2023 state populations       -> denominators & abs. notifications
#   (c) covariate join: HIV (NAIIS), poverty (NBS), facilities/workforce, roads, lights
#   (d) GeneXpert rollout TIMING by state          -> separate detection from incidence
# =============================================================================
