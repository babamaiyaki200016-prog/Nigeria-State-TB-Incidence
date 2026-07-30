# =============================================================================
# Sub-national TB, Nigeria — consolidate COVARIATES + diagnostic
# Assembles the master state analysis table and tests whether the incidence
# drivers (HIV, poverty) and detection driver (GeneXpert access) behave as the
# incidence = burden x detection framework predicts.
#
# Sources:
#   HIV prevalence: NAIIS 2018 survey estimates, all 37 states (Table 3 of
#     Anígilájé et al., eClinicalMedicine 2023, PMC10393599). Peer-reviewed;
#     tracks the partial user figures closely (age-band/rounding differences).
#   Poverty: World Bank $2.15/day (2017 PPP), 2018/19 NLSS, all states except
#     BORNO (insecurity -> no data). Level differs from NBS national line but
#     correlates highly; used as a standardised covariate. Borno imputed = NE mean.
#   GeneXpert LGA coverage: 2021 real distribution table.
#   Notifications/CNR + reconstructed counts + incidence: earlier scripts.
# =============================================================================

out_dir <- file.path("data", "tb_ntblcp")

zone <- c(
  Jigawa="NW",Kaduna="NW",Kano="NW",Katsina="NW",Kebbi="NW",Sokoto="NW",Zamfara="NW",
  Adamawa="NE",Bauchi="NE",Borno="NE",Gombe="NE",Taraba="NE",Yobe="NE",
  Benue="NC",FCT="NC",Kogi="NC",Kwara="NC",Nasarawa="NC",Niger="NC",Plateau="NC",
  Ekiti="SW",Lagos="SW",Ogun="SW",Ondo="SW",Osun="SW",Oyo="SW",
  Abia="SE",Anambra="SE",Ebonyi="SE",Enugu="SE",Imo="SE",
  `Akwa Ibom`="SS",Bayelsa="SS",`Cross River`="SS",Delta="SS",Edo="SS",Rivers="SS")

hiv <- c(  # NAIIS 2018, %
  Abia=2.0,Adamawa=1.1,`Akwa Ibom`=4.8,Anambra=2.2,Bauchi=0.5,Bayelsa=1.7,Benue=4.8,
  Borno=1.1,`Cross River`=1.8,Delta=1.7,Ebonyi=0.8,Edo=1.8,Ekiti=0.7,Enugu=1.8,FCT=1.4,
  Gombe=1.2,Imo=1.7,Jigawa=0.3,Kaduna=1.0,Kano=0.6,Katsina=0.3,Kebbi=0.6,Kogi=0.8,
  Kwara=0.8,Lagos=1.3,Nasarawa=1.8,Niger=0.6,Ogun=1.4,Ondo=1.0,Osun=0.9,Oyo=0.9,
  Plateau=1.5,Rivers=3.6,Sokoto=0.4,Taraba=2.6,Yobe=0.4,Zamfara=0.4)

pov <- c(  # World Bank $2.15/day, 2018/19; Borno = NA
  Taraba=80.4,Sokoto=79.9,Jigawa=78.8,Niger=72.8,Adamawa=63.7,Zamfara=62.0,Yobe=59.0,
  Katsina=55.3,Bauchi=49.7,Gombe=47.3,Nasarawa=44.2,Plateau=43.3,Benue=41.6,Kano=40.9,
  Kogi=39.9,Kebbi=38.9,Kaduna=37.3,Ekiti=26.1,`Cross River`=25.4,Ondo=21.5,Kwara=19.6,
  Ebonyi=19.3,`Akwa Ibom`=18.4,Ogun=17.7,Osun=16.2,Rivers=15.7,Bayelsa=13.3,FCT=11.7,
  Anambra=8.8,Edo=8.8,Enugu=6.7,Oyo=5.5,Abia=5.0,Lagos=3.8,Delta=2.9,Imo=1.3)

# --- assemble master ----------------------------------------------------------
inc <- read.csv(file.path(out_dir, "tb_state_incidence_2023_scenarios.csv"),
                stringsAsFactors = FALSE)
m <- inc[, c("state","cnr_2023","tb_cases_2023","xpert_lga_cov_2021",
             "inc_min","inc_max")]
m$zone       <- zone[m$state]
m$hiv_naiis  <- hiv[m$state]
m$poverty_wb <- pov[m$state]

# impute Borno poverty = North-East mean (flagged)
m$poverty_imputed <- is.na(m$poverty_wb)
ne_mean <- mean(m$poverty_wb[m$zone == "NE"], na.rm = TRUE)
m$poverty_wb[m$poverty_imputed] <- round(ne_mean, 1)
stopifnot(nrow(m) == 37, !anyNA(m[, c("hiv_naiis","poverty_wb","xpert_lga_cov_2021")]))
cat(sprintf("Borno poverty imputed = %.1f%% (NE mean).\n", ne_mean))

# --- diagnostic: does notification rate follow the framework? -----------------
# log(CNR) ~ incidence drivers (HIV, poverty) + detection driver (access)
z <- function(x) as.numeric(scale(x))
fit <- lm(log(cnr_2023) ~ z(hiv_naiis) + z(poverty_wb) + z(xpert_lga_cov_2021),
          data = m)
co <- summary(fit)$coefficients
cat("\n== Diagnostic: log(2023 notification rate) ~ standardised covariates ==\n")
cat(sprintf("  HIV (NAIIS)        beta = %+.3f  p = %.3f\n", co[2,1], co[2,4]))
cat(sprintf("  Poverty (WB)       beta = %+.3f  p = %.3f\n", co[3,1], co[3,4]))
cat(sprintf("  GeneXpert access   beta = %+.3f  p = %.3f\n", co[4,1], co[4,4]))
cat(sprintf("  adj R-squared = %.2f\n", summary(fit)$adj.r.squared))

cat("\nCorrelation of modelled incidence (midpoint) with drivers:\n")
m$inc_mid <- (m$inc_min + m$inc_max)/2
cat(sprintf("  incidence vs HIV      r = %+.2f\n", cor(m$inc_mid, m$hiv_naiis)))
cat(sprintf("  incidence vs poverty  r = %+.2f\n", cor(m$inc_mid, m$poverty_wb)))

write.csv(m, file.path(out_dir, "tb_state_master.csv"), row.names = FALSE)
cat("\nWrote tb_state_master.csv (consolidated state analysis table, 37 rows).\n")
# =============================================================================
