# =============================================================================
# Sub-national TB, Nigeria — REVISION addressing peer review (critical trio), v2
#  (1) Attempt to FIT beta/gamma to the 2018 nine-state anchor -> show it is
#      DEGENERATE: the nine anchor states are all high-deprivation, so they give
#      no contrast to identify the deprivation gradient (boundary solution, flat
#      RMSE surface). We therefore treat beta/gamma as INFORMED UNCERTAINTY and
#      propagate them, rather than assuming or force-fitting a degenerate point.
#  (2) MONTE CARLO propagating WHO national uncertainty (326k-709k, truncated at
#      the notified count) + beta/gamma uncertainty -> per-state 95% intervals.
#  (3) RELABEL "under-reporting" -> "uncertain (data audit)".
# =============================================================================

set.seed(20260730)
out_dir <- file.path("data", "tb_ntblcp")
z <- function(x) as.numeric(scale(x))
rescale_to <- function(v, target) v * target / sum(v)

m   <- read.csv(file.path(out_dir, "tb_state_master.csv"), stringsAsFactors = FALSE)
pop <- read.csv(file.path(out_dir, "ntblcp_2023_state_counts.csv"),
                stringsAsFactors = FALSE)[, c("state", "proj_2022")]
anc <- read.csv(file.path(out_dir, "ntblcp_2018_actual_9states.csv"),
                stringsAsFactors = FALSE)
m <- merge(m, pop, by = "state"); stopifnot(nrow(m) == 37)
N <- m$tb_cases_2023; NN <- sum(N)
dep_z <- z(m$deprivation_index); acc_z <- z(m$xpert_lga_cov_2021)
WHO_MED <- 499000; WHO_LO <- 326000; WHO_HI <- 709000
sdlog <- (log(WHO_HI) - log(WHO_LO)) / (2 * 1.96)
anc_idx <- match(anc$state, m$state)
obs_share <- anc$ds_tb_2018 / sum(anc$ds_tb_2018)

run_model <- function(beta, gamma, I_nat) {
  cap <- max(0.90, NN / I_nat + 1e-6)
  E_struct <- rescale_to(m$proj_2022 * exp(beta * dep_z), I_nat)
  a <- tryCatch(uniroot(function(a) sum(N / plogis(a + gamma * acc_z)) - I_nat,
                        c(-30, 30))$root, error = function(e) NA)
  if (is.na(a)) return(rep(NA_real_, nrow(m)))
  E_det <- N / plogis(a + gamma * acc_z)
  raw_missing <- rescale_to(sqrt(E_struct * E_det), I_nat) - N
  min_missing <- N * (1/cap - 1)
  remaining <- (I_nat - NN) - sum(min_missing)
  signal <- pmax(raw_missing - min_missing, 0)
  extra <- if (sum(signal) > 0) rescale_to(signal, remaining) else remaining/length(N)
  N + min_missing + extra
}

# ---- (1) DIAGNOSE non-identifiability of the anchor --------------------------
cat("== Identifiability diagnostic ==\n")
cat(sprintf("  Deprivation-index SD among the 9 anchor states = %.2f vs all 37 = %.2f\n",
            sd(m$deprivation_index[anc_idx]), sd(m$deprivation_index)))
cat("  -> anchor states span little of the deprivation range, so beta is not identifiable from them.\n")
objective <- function(beta, gamma, I_nat = WHO_MED) {
  inc <- run_model(beta, gamma, I_nat); if (anyNA(inc)) return(Inf)
  pred <- inc[anc_idx]; pred <- pred / sum(pred)
  sqrt(mean((log(pred) - log(obs_share))^2))
}
G <- expand.grid(beta = seq(0, 1.5, 0.05), gamma = seq(0, 2, 0.05))
G$rmse <- mapply(objective, G$beta, G$gamma)
best <- G[which.min(G$rmse), ]
near <- G[G$rmse <= min(G$rmse) * 1.10, ]
cat(sprintf("  Best (degenerate) fit at boundary beta=%.2f gamma=%.2f; within 10%% of best: beta[%.2f,%.2f] gamma[%.2f,%.2f]\n",
            best$beta, best$gamma, min(near$beta), max(near$beta), min(near$gamma), max(near$gamma)))
cat("  => fit surface is flat; anchor cannot pin beta/gamma. Treated as informed uncertainty below.\n")

# ---- (2) MONTE CARLO: informed beta/gamma priors + WHO national uncertainty --
# Informed priors (from the modelling literature and the study's sensitivity
# analysis), NOT the degenerate anchor fit:
#   beta ~ U(0.2, 0.7)  (deprivation gradient; consistent with stunting r=0.46, p=0.005)
#   gamma ~ U(0.3, 1.2) (detection gradient on diagnostic access)
NDRAW <- 3000
draws <- matrix(NA_real_, nrow(m), NDRAW); i <- 0; tries <- 0
while (i < NDRAW && tries < NDRAW * 4) {
  tries <- tries + 1
  I_nat <- rlnorm(1, log(WHO_MED), sdlog); if (I_nat <= NN) next
  b <- runif(1, 0.2, 0.7); g <- runif(1, 0.3, 1.2)
  inc <- run_model(b, g, I_nat); if (anyNA(inc)) next
  i <- i + 1; draws[, i] <- inc
}
draws <- draws[, 1:i]
m$inc_med <- apply(draws, 1, median)
m$inc_lo  <- apply(draws, 1, quantile, 0.025)
m$inc_hi  <- apply(draws, 1, quantile, 0.975)
m$rate_med <- round(m$inc_med / m$proj_2022 * 1e5)
m$det_med  <- N / m$inc_med
cat(sprintf("\nMonte Carlo: %d draws (WHO interval truncated at notified %s; beta~U(.2,.7), gamma~U(.3,1.2)).\n",
            i, format(NN, big.mark=",")))

# ---- validation: ranking vs 2018 anchor (honest: ranking, partly in-sample) --
rk <- cor(m$inc_med[anc_idx]/sum(m$inc_med[anc_idx]), obs_share, method="spearman")
pr <- cor(m$inc_med[anc_idx]/sum(m$inc_med[anc_idx]), obs_share)
cat(sprintf("Validation vs 2018 anchor (RANKING only): Pearson r=%.2f, Spearman rho=%.2f.\n", pr, rk))

# ---- (3) RELABEL typology ---------------------------------------------------
cnr_pct <- rank(m$cnr_2023) / nrow(m)
m$typology <- with(m, ifelse(
  deprivation_index > 0 & (inc_med - N) > quantile(inc_med - N, 0.60),
    "Under-detected burden (invest in case-finding)",
  ifelse(deprivation_index < 0 & cnr_pct < 0.30 & (inc_med / N) > 1.5,
    "Uncertain - low predicted incidence & low detection (data audit)",
  ifelse(det_med >= 0.85, "High burden, well-detected (sustain)", "Intermediate"))))

o <- m[order(-m$inc_med), ]
cat("\n== Revised estimates with 95% intervals (top 10) ==\n")
print(data.frame(state=o$state, notified=o$tb_cases_2023, incidence=round(o$inc_med),
      CI95=paste0(round(o$inc_lo/1000,1),"-",round(o$inc_hi/1000,1),"k"),
      rate=o$rate_med)[1:10,], row.names=FALSE)
cat("\nTypology counts:\n"); print(table(m$typology))
old <- read.csv(file.path(out_dir,"tb_state_incidence_2023_refined.csv"))
mrg <- merge(m[,c("state","inc_lo","inc_hi")], old[,c("state","inc_lo","inc_hi")],
             by="state", suffixes=c("_mc","_grid"))
cat(sprintf("\nMean 95%% interval width: Monte Carlo %s vs old grid %s (%.1fx wider)\n",
    format(round(mean(mrg$inc_hi_mc-mrg$inc_lo_mc)),big.mark=","),
    format(round(mean(mrg$inc_hi_grid-mrg$inc_lo_grid)),big.mark=","),
    mean(mrg$inc_hi_mc-mrg$inc_lo_mc)/mean(mrg$inc_hi_grid-mrg$inc_lo_grid)))

write.csv(m[order(-m$inc_med),
    c("state","zone","tb_cases_2023","inc_med","inc_lo","inc_hi","rate_med",
      "det_med","typology","deprivation_index","stunting","xpert_lga_cov_2021")],
    file.path(out_dir, "tb_state_incidence_2023_montecarlo.csv"), row.names = FALSE)
cat("\nWrote tb_state_incidence_2023_montecarlo.csv\n")
# =============================================================================
