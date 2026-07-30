# =============================================================================
# Sub-national TB, Nigeria — REFINED anchored incidence model
# Fixes three issues in 08_anchored_model.R:
#   (1) FLOOR incidence >= notifications. Reframed cleanly: the national missing-
#       case total is FIXED = I_NAT - sum(notified) = 121,724. Distribute it over
#       states with NON-NEGATIVE shares -> guarantees detection <= 100% and the
#       state incidences still sum to 492,743.
#   (2) SPLIT the old "hidden index" into two distinct signals:
#         - genuine structural (deprivation-driven) hidden burden, vs
#         - reporting ANOMALY (notifications far below structural expectation in
#           LOW-deprivation states -> likely a data/reporting artifact, not a
#           hidden epidemic e.g. Ekiti).
#   (3) SENSITIVITY over the two set assumptions: beta (deprivation strength) and
#       gamma (detection gradient). Report states that are ROBUST across the grid.
# =============================================================================

out_dir <- file.path("data", "tb_ntblcp")
I_NAT <- 492743
z <- function(x) as.numeric(scale(x))
rescale_to <- function(v, target) v * target / sum(v)

m   <- read.csv(file.path(out_dir, "tb_state_master.csv"), stringsAsFactors = FALSE)
pop <- read.csv(file.path(out_dir, "ntblcp_2023_state_counts.csv"),
                stringsAsFactors = FALSE)[, c("state", "proj_2022")]
anc <- read.csv(file.path(out_dir, "ntblcp_2018_actual_9states.csv"),
                stringsAsFactors = FALSE)
m <- merge(m, pop, by = "state"); stopifnot(nrow(m) == 37)

N     <- m$tb_cases_2023
dep_z <- z(m$deprivation_index)
acc_z <- z(m$xpert_lga_cov_2021)
GAP_NAT <- I_NAT - sum(N)                    # 121,724 national missing cases

# ---- model with floor + max-detection cap (refinement 1) -------------------
# No state detects everything: impose detection <= CAP_DET, i.e. a per-state
# MINIMUM undetected fraction. National missing total stays fixed at GAP_NAT;
# the residual gap above the per-state minimums is distributed by the structural
# signal. Feasible while sum(min_missing) <= GAP_NAT.
CAP_DET <- 0.90
run_model <- function(beta, gamma, cap = CAP_DET) {
  E_struct <- rescale_to(m$proj_2022 * exp(beta * dep_z), I_NAT)
  a   <- uniroot(function(a) sum(N / plogis(a + gamma * acc_z)) - I_NAT, c(-12, 12))$root
  E_det <- N / plogis(a + gamma * acc_z)
  raw_missing <- rescale_to(sqrt(E_struct * E_det), I_NAT) - N
  min_missing <- N * (1/cap - 1)                        # detection <= cap
  remaining   <- GAP_NAT - sum(min_missing)
  stopifnot(remaining >= 0)                             # feasibility
  signal <- pmax(raw_missing - min_missing, 0)
  extra  <- if (sum(signal) > 0) rescale_to(signal, remaining) else remaining/length(N)
  missing <- min_missing + extra
  list(inc = N + missing, missing = missing, E_struct = E_struct)
}

BETA0 <- 0.5; GAMMA0 <- 0.6
base <- run_model(BETA0, GAMMA0)
m$inc_final <- base$inc
m$missing_final <- base$missing
stopifnot(all(m$inc_final >= N - 1e-6))       # floor holds
cat(sprintf("Floor + %.0f%% max-detection cap applied. Sum = %s. Detection now %.0f%%-%.0f%%.\n",
    100*CAP_DET, format(round(sum(m$inc_final)), big.mark=","),
    100*min(N/m$inc_final), 100*max(N/m$inc_final)))

# ---- refinement 2: split structural hidden burden vs reporting anomaly ------
m$struct_excess <- base$E_struct / N          # structural expectation / notified
cnr_pctile <- rank(m$cnr_2023) / nrow(m)
m$signal <- with(m, ifelse(
  dep_z > 0 & missing_final > quantile(missing_final, 0.66),
    "genuine hidden burden (deprived)",
  ifelse(dep_z < 0 & cnr_pctile < 0.30 & struct_excess > 1.5,
    "reporting anomaly? (low-deprivation, low CNR)", "—")))

cat("\n== (A) GENUINE structural hidden burden — deprived, high missing ==\n")
a1 <- m[m$signal == "genuine hidden burden (deprived)", ]
a1 <- a1[order(-a1$missing_final), ]
print(data.frame(state=a1$state, notified=a1$tb_cases_2023, incidence=round(a1$inc_final),
      missing=round(a1$missing_final), stunting=a1$stunting, access=a1$xpert_lga_cov_2021),
      row.names=FALSE)

cat("\n== (B) REPORTING ANOMALY flags — investigate data, NOT hidden epidemics ==\n")
a2 <- m[m$signal == "reporting anomaly? (low-deprivation, low CNR)", ]
a2 <- a2[order(a2$cnr_2023), ]
print(data.frame(state=a2$state, cnr=a2$cnr_2023, notified=a2$tb_cases_2023,
      deprivation=round(a2$deprivation_index,2), struct_excess=round(a2$struct_excess,1)),
      row.names=FALSE)

# ---- refinement 3: sensitivity grid over beta x gamma ----------------------
grid <- expand.grid(beta = c(0.3,0.5,0.7), gamma = c(0.3,0.6,1.2))
inc_mat <- sapply(seq_len(nrow(grid)), function(i) run_model(grid$beta[i], grid$gamma[i])$inc)
rownames(inc_mat) <- m$state
top10_each <- apply(inc_mat, 2, function(col) rank(-col) <= 10)
robust_top <- rowSums(top10_each) == ncol(inc_mat)
m$inc_lo <- apply(inc_mat, 1, min); m$inc_hi <- apply(inc_mat, 1, max)

cat("\n== Robustly HIGH-BURDEN states (top-10 across ALL 9 assumption settings) ==\n")
rb <- m[robust_top, ]; rb <- rb[order(-rb$inc_final), ]
print(data.frame(state=rb$state, incidence_base=round(rb$inc_final),
      incidence_range=paste0(round(rb$inc_lo/1000,1),"-",round(rb$inc_hi/1000,1),"k"),
      notified=rb$tb_cases_2023), row.names=FALSE)

# ---- validation across grid (2018 nine-state notification shares) -----------
val_r <- sapply(seq_len(nrow(grid)), function(i){
  inc <- run_model(grid$beta[i], grid$gamma[i])$inc
  v <- merge(data.frame(state=m$state, inc=inc), anc, by="state")
  cor(v$inc/sum(v$inc), v$ds_tb_2018/sum(v$ds_tb_2018))
})
cat(sprintf("\n2018 validation corr across grid: %.2f to %.2f (base %.2f)\n",
    min(val_r), max(val_r), val_r[grid$beta==BETA0 & grid$gamma==GAMMA0]))

write.csv(m[order(-m$inc_final),
    c("state","zone","tb_cases_2023","inc_final","inc_lo","inc_hi","missing_final",
      "signal","struct_excess","deprivation_index","stunting","xpert_lga_cov_2021")],
    file.path(out_dir, "tb_state_incidence_2023_refined.csv"), row.names = FALSE)
cat("\nWrote tb_state_incidence_2023_refined.csv.\n")
# =============================================================================
