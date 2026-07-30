# =============================================================================
# Sub-national TB, Nigeria — EXTEND the panel with 2021 + 2022 report data
# Sources (all transcribed from named figures/tables):
#   NTBLCP 2022 Draft Annual Report: Fig 7 (p.18) state CNR 2022;
#     Fig 10 (p.15) national burden vs notified 2015-2022.
#   NTBLCP 2021 Annual Report: GeneXpert distribution TABLE (p.3-4) -
#     LGAs, LGAs-with-Xpert, machines by state (REAL tabulated counts, not a chart).
# This resolves the earlier Fig-3 "Katsina printed twice / Kaduna missing" ambiguity:
#   the 2021 table lists all 37 with actual LGA numerator/denominator.
# =============================================================================

out_dir <- file.path("data", "tb_ntblcp")

# --- 2022 state CNR (2022 report, Fig 7, p.18) -------------------------------
cnr_2022 <- c(
  Osun = 302, Sokoto = 281, Rivers = 169, Kaduna = 154, Katsina = 139,
  Kano = 133, Nasarawa = 133, Kebbi = 110, Taraba = 108, Oyo = 101,
  Anambra = 92, Lagos = 91, FCT = 86, Kogi = 86, `Cross River` = 84,
  Niger = 79, Bauchi = 77, Ogun = 76, Zamfara = 75, `Akwa Ibom` = 74,
  Adamawa = 69, Benue = 68, Gombe = 56, Plateau = 56, Jigawa = 53,
  Delta = 53, Imo = 52, Yobe = 52, Abia = 51, Borno = 48,
  Ondo = 48, Ebonyi = 39, Enugu = 35, Edo = 28, Kwara = 27,
  Bayelsa = 24, Ekiti = 9
)
stopifnot(length(cnr_2022) == 37)

# --- 2021 GeneXpert distribution (2021 report table, p.3-4) ------------------
# state, total LGAs, LGAs with Xpert, number of machines
xp <- read.csv(text = "state,lgas_total,lgas_with_xpert,xpert_machines
Akwa Ibom,31,12,13
Bayelsa,9,5,7
Cross River,18,10,13
Delta,25,10,10
Edo,19,7,8
Rivers,23,9,13
Abia,17,3,5
Anambra,21,8,10
Ebonyi,13,6,7
Enugu,17,10,13
Imo,27,9,10
Ekiti,16,5,6
Lagos,20,20,38
Ogun,19,11,13
Ondo,18,6,8
Osun,30,12,12
Oyo,33,7,12
Benue,23,16,28
FCT,6,6,17
Kogi,20,7,7
Kwara,16,6,6
Nasarawa,13,10,20
Niger,24,11,12
Plateau,17,8,13
Jigawa,27,7,7
Kaduna,23,9,14
Kano,44,15,24
Katsina,34,9,10
Kebbi,22,5,5
Sokoto,22,5,7
Zamfara,14,5,7
Adamawa,22,6,7
Bauchi,20,10,12
Borno,27,3,5
Gombe,11,6,7
Taraba,16,7,8
Yobe,17,5,5
", stringsAsFactors = FALSE, strip.white = TRUE)
stopifnot(nrow(xp) == 37, sum(xp$lgas_total) == 774,
          sum(xp$xpert_machines) == 419)
xp$xpert_lga_cov_2021 <- round(100 * xp$lgas_with_xpert / xp$lgas_total, 1)

# --- build 2022+2023 state CNR panel -----------------------------------------
s23 <- read.csv(file.path(out_dir, "ntblcp_2023_state.csv"),
                stringsAsFactors = FALSE)
panel <- merge(
  data.frame(state = names(cnr_2022), cnr_2022 = as.numeric(cnr_2022)),
  s23[, c("state", "cnr_2023", "xpert_lga_cov_2023")], by = "state", all = TRUE)
panel <- merge(panel, xp[, c("state", "xpert_lga_cov_2021", "xpert_machines")],
               by = "state", all = TRUE)
stopifnot(nrow(panel) == 37)

# CNR growth 2022->2023 and Xpert-coverage scale-up 2021->2023 (detection lever)
panel$cnr_growth_22_23 <- round(panel$cnr_2023 / panel$cnr_2022 - 1, 3)
panel$xpert_cov_change  <- panel$xpert_lga_cov_2023 - panel$xpert_lga_cov_2021

cat("== State CNR panel now spans 2022 + 2023 ==\n")
cat(sprintf("National CNR: 2022 = 132, 2023 = 165 (report Figs). Median state CNR %d -> %d\n",
            median(panel$cnr_2022), median(panel$cnr_2023)))
cat("\nGeneXpert LGA-coverage 2021 (from real table) - top / bottom:\n")
o <- xp[order(-xp$xpert_lga_cov_2021), ]
cat("  top: ", paste0(head(o$state,4), " (", head(o$xpert_lga_cov_2021,4), "%)", collapse=", "), "\n")
cat("  bot: ", paste0(tail(o$state,4), " (", tail(o$xpert_lga_cov_2021,4), "%)", collapse=", "), "\n")

# key identification signal: did notification grow where detection scaled up?
ok <- complete.cases(panel[, c("cnr_growth_22_23","xpert_cov_change")])
cat(sprintf("\nCor(CNR growth 22->23, Xpert-coverage change 21->23) = %.2f  (n=%d)\n",
            cor(panel$cnr_growth_22_23[ok], panel$xpert_cov_change[ok]), sum(ok)))

write.csv(panel, file.path(out_dir, "ntblcp_state_cnr_panel.csv"), row.names = FALSE)
write.csv(xp,    file.path(out_dir, "ntblcp_2021_genexpert_distribution.csv"),
          row.names = FALSE)
cat("\nWrote state CNR panel (2022+2023) and 2021 GeneXpert distribution table.\n")
# =============================================================================
