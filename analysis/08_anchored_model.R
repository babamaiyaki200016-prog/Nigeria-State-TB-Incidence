# =============================================================================
# Sub-national TB, Nigeria — ANCHORED / triangulated 2023 incidence model
#
# The identification problem: N_s = incidence_s x detection_s (one equation, two
# unknowns). The diagnostics showed notifications + covariates CANNOT separate
# them (incidence x detection cancel). So we identify with a substantive, tested
# epidemiological assumption and TRIANGULATE two independent estimates:
#
#   E_struct : incidence follows STRUCTURAL RISK (deprivation/undernutrition),
#              distributed over population, calibrated to national 492,743.
#              (deprivation validated: stunting r=+0.40 with burden; HIV -0.16.)
#   E_det    : incidence = notifications / detection(access), calibrated to national.
#
#   final    : geometric blend of the two, re-scaled to 492,743.
#   HIDDEN-BEYOND-ACCESS index = E_struct / E_det. >1 => structural risk exceeds
#              what notifications+access explain => probable extra hidden burden.
#
# EXTERNAL VALIDATION: the 2018 nine-state ACTUAL notification counts. Under
# stable incidence, predicted 2018 notification SHARES (from final incidence)
# should match the observed shares among those 9 states.
#
# HONESTY: there is NO sub-national prevalence survey, so no true ground truth.
# Results depend on the incidence~deprivation / detection~access assumption and
# its strength parameters. This is triangulation, not proof. The real fix is a
# state-level TB prevalence survey.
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
m <- merge(m, pop, by = "state")
stopifnot(nrow(m) == 37)

N <- m$tb_cases_2023

# ---- E_struct: structural-risk incidence -----------------------------------
# incidence rate multiplier = exp(beta * deprivation_z); beta = base gradient.
BETA_DEP <- 0.5                                   # ~1.65x incidence per SD deprivation
RR <- exp(BETA_DEP * z(m$deprivation_index))
E_struct <- rescale_to(m$proj_2022 * RR, I_NAT)

# ---- E_det: detection-adjusted incidence -----------------------------------
GAMMA <- 0.6                                      # detection gradient on access
za <- z(m$xpert_lga_cov_2021)
a  <- uniroot(function(a) sum(N / plogis(a + GAMMA * za)) - I_NAT, c(-10, 10))$root
det <- plogis(a + GAMMA * za)
E_det <- N / det

# ---- blend + hidden-beyond-access ------------------------------------------
m$inc_final <- rescale_to(sqrt(E_struct * E_det), I_NAT)
m$missing_final <- m$inc_final - N
m$hidden_beyond_access <- E_struct / E_det        # >1 => burden hidden beyond access

cat(sprintf("Blended state incidence sums to %s (national %s).\n",
            format(round(sum(m$inc_final)), big.mark=","), format(I_NAT, big.mark=",")))

# ---- EXTERNAL VALIDATION against 2018 nine-state actual notifications -------
v <- merge(m[, c("state","inc_final")], anc, by = "state")
v$pred_share <- v$inc_final / sum(v$inc_final)     # predicted share (stable-incidence)
v$obs_share  <- v$ds_tb_2018 / sum(v$ds_tb_2018)
val_r <- cor(v$pred_share, v$obs_share)
cat(sprintf("\nVALIDATION (9 states): corr(predicted 2018 share, actual 2018 share) = %+.2f\n", val_r))
cat("  (high positive = 2023 incidence pattern is consistent with 2018 notifications)\n")

# ---- outputs ----------------------------------------------------------------
o <- m[order(-m$inc_final), ]
cat("\n== Final blended incidence — top 8 ==\n")
print(data.frame(state=o$state, notified=o$tb_cases_2023,
      incidence=round(o$inc_final), missing=round(o$missing_final),
      hidden_idx=round(o$hidden_beyond_access,2))[1:8, ], row.names=FALSE)

cat("\n== Burden HIDDEN BEYOND ACCESS (structural risk >> detection-adjusted) — top 6 ==\n")
h <- m[order(-m$hidden_beyond_access), ]
print(data.frame(state=h$state, hidden_idx=round(h$hidden_beyond_access,2),
      deprivation=round(h$deprivation_index,2), access=h$xpert_lga_cov_2021,
      stunting=h$stunting)[1:6, ], row.names=FALSE)

write.csv(m[order(-m$inc_final),
    c("state","zone","tb_cases_2023","inc_final","missing_final",
      "hidden_beyond_access","deprivation_index","stunting","xpert_lga_cov_2021")],
    file.path(out_dir, "tb_state_incidence_2023_anchored.csv"), row.names = FALSE)
cat("\nWrote tb_state_incidence_2023_anchored.csv.\n")
cat("CAVEAT: no sub-national prevalence survey exists; identification rests on the\n",
    "incidence~deprivation / detection~access assumption. Triangulation, not proof.\n")
# =============================================================================
