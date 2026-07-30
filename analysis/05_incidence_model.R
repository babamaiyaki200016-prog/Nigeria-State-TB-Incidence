# =============================================================================
# Sub-national TB, Nigeria — 2023 state INCIDENCE model (detection-adjusted)
#
# LOGIC: notifications = incidence x detection. We observe state notifications
# (N_s) and the national estimated incidence (492,743, 2023 report). We do NOT
# observe state detection. We model it from diagnostic access (GeneXpert LGA
# coverage) and BENCHMARK so state incidences sum to the national estimate.
#
#   detection d_s = plogis(a + b * z_s)      z_s = standardised GeneXpert coverage
#   a calibrated per scenario so  sum(N_s / d_s) = I_nat  (national benchmark)
#   incidence  I_s = N_s / d_s ;  missing cases M_s = I_s - N_s
#
# HONESTY: b (how strongly detection tracks access) is NOT identified without
# state-level ground truth on detection. So we run 3 scenarios and report only
# what is ROBUST across all of them. This scenario spread is the real uncertainty.
#
# Detection covariate: 2021 GeneXpert LGA coverage from the REAL distribution
# table (clean numerator/denominator), not the ambiguous 2023 Fig-3 chart.
# Infrastructure is broadly stable 2021->2023.
# =============================================================================

out_dir <- file.path("data", "tb_ntblcp")
I_NAT_2023   <- 492743   # national estimated incidence (2023 report, Fig 10)
N_NAT_2023   <- 371019   # national notifications
D_NAT        <- N_NAT_2023 / I_NAT_2023            # 0.753 national detection

cnt <- read.csv(file.path(out_dir, "ntblcp_2023_state_counts.csv"),
                stringsAsFactors = FALSE)
xp  <- read.csv(file.path(out_dir, "ntblcp_2021_genexpert_distribution.csv"),
                stringsAsFactors = FALSE)
d <- merge(cnt[, c("state", "cnr_2023", "tb_cases_2023", "pop_interpolated")],
           xp[, c("state", "xpert_lga_cov_2021")], by = "state")
stopifnot(nrow(d) == 37)

N <- d$tb_cases_2023
z <- as.numeric(scale(d$xpert_lga_cov_2021))       # standardised access

# calibrate intercept a so national benchmark holds, given gradient b
calib_a <- function(b) {
  uniroot(function(a) sum(N / plogis(a + b * z)) - I_NAT_2023,
          interval = c(-10, 10))$root
}
scenarios <- list(S0_uniform = 0, S1_moderate = 0.6, S2_strong = 1.2)

for (nm in names(scenarios)) {
  b <- scenarios[[nm]]
  a <- calib_a(b)
  det <- plogis(a + b * z)
  d[[paste0("inc_", nm)]]     <- N / det
  d[[paste0("miss_", nm)]]    <- N / det - N
  d[[paste0("det_", nm)]]     <- det
}

# implied detection spread per scenario (interpretability)
cat("Scenario detection spread (min-max state detection ratio):\n")
for (nm in names(scenarios)) {
  det <- d[[paste0("det_", nm)]]
  cat(sprintf("  %-12s b=%.1f  detection %.0f%%-%.0f%% (national %.1f%%), sum(I)=%s\n",
      nm, scenarios[[nm]], 100*min(det), 100*max(det), 100*D_NAT,
      format(round(sum(d[[paste0("inc_", nm)]])), big.mark=",")))
}

# ---- ROBUST conclusions: hold across ALL scenarios --------------------------
inc_cols  <- paste0("inc_",  names(scenarios))
miss_cols <- paste0("miss_", names(scenarios))
d$inc_min  <- apply(d[, inc_cols],  1, min)
d$inc_max  <- apply(d[, inc_cols],  1, max)
d$miss_min <- apply(d[, miss_cols], 1, min)
d$miss_max <- apply(d[, miss_cols], 1, max)

# robustly high burden: top-10 incidence in EVERY scenario
rank_top10 <- sapply(inc_cols, function(c) rank(-d[[c]]) <= 10)
d$robust_high_burden <- rowSums(rank_top10) == length(inc_cols)

cat("\n== Robustly HIGH-BURDEN states (top-10 incidence in ALL scenarios) ==\n")
rb <- d[d$robust_high_burden, ]
rb <- rb[order(-rb$inc_min), ]
for (i in seq_len(nrow(rb))) cat(sprintf("  %-12s incidence %s-%s | notified %s | access %.0f%%\n",
    rb$state[i], format(round(rb$inc_min[i]),big.mark=","),
    format(round(rb$inc_max[i]),big.mark=","),
    format(rb$tb_cases_2023[i],big.mark=","), rb$xpert_lga_cov_2021[i]))

cat("\n== Where are the MOST cases being missed? (top 6 by missing-case midpoint) ==\n")
d$miss_mid <- (d$miss_min + d$miss_max)/2
mo <- d[order(-d$miss_mid), ][1:6, ]
for (i in seq_len(nrow(mo))) cat(sprintf("  %-12s missed %s-%s | access %.0f%%\n",
    mo$state[i], format(round(mo$miss_min[i]),big.mark=","),
    format(round(mo$miss_max[i]),big.mark=","), mo$xpert_lga_cov_2021[i]))

keep <- c("state","cnr_2023","tb_cases_2023","xpert_lga_cov_2021","pop_interpolated",
          inc_cols, miss_cols, "inc_min","inc_max","miss_min","miss_max",
          "robust_high_burden")
write.csv(d[order(-d$inc_max), keep],
          file.path(out_dir, "tb_state_incidence_2023_scenarios.csv"), row.names = FALSE)
cat("\nWrote tb_state_incidence_2023_scenarios.csv (state incidence + missing cases, 3 scenarios).\n")
cat("CAVEAT: detection gradient b is unidentified without state ground truth; use\n",
    "the scenario RANGE, not a point estimate. 2018 9-state anchor cannot directly\n",
    "validate 2023 incidence (no 2018 state CNR) - it is a face-validity check only.\n")
# =============================================================================
