# =============================================================================
# Sub-national TB, Nigeria — add NDHS 2018 structural/nutrition covariates
# and TEST whether they explain TB geography where HIV did not.
#
# Source: NDHS 2018 via DHS StatCompiler API, subnational (all 37 states):
#   stunting CN_NUTS_C_HA2 | women thin (BMI<18.5) AN_NUTS_W_THN |
#   no education ED_EDAT_W_NED | electricity HC_ELEC_H_ELC |
#   solid cooking fuel HC_CKFL_H_SLD.
# TB rationale: undernutrition = largest population-attributable risk for TB in
# high-burden LMICs; solid-fuel smoke + poor housing drive transmission/progression.
# =============================================================================

out_dir <- file.path("data", "tb_ntblcp")
V <- function(x) as.numeric(scale(x))

stunting <- c(FCT=21.2,Benue=20.8,Kogi=20.0,Kwara=32.9,Nasarawa=31.4,Niger=28.2,Plateau=44.7,
Adamawa=39.7,Bauchi=54.7,Borno=45.1,Gombe=51.2,Taraba=41.9,Yobe=57.2,Jigawa=64.0,Kaduna=48.1,
Kano=56.9,Katsina=60.5,Kebbi=66.1,Sokoto=54.8,Zamfara=50.8,Abia=22.2,Anambra=14.0,Ebonyi=25.2,
Enugu=14.8,Imo=17.6,Ekiti=22.1,Lagos=17.2,Ogun=26.6,Ondo=20.4,Osun=23.7,Oyo=34.5,
`Akwa Ibom`=19.6,Bayelsa=24.9,`Cross River`=22.9,Delta=23.7,Edo=16.0,Rivers=16.8)

women_thin <- c(FCT=9.4,Benue=6.3,Kogi=10.2,Kwara=11.1,Nasarawa=11.9,Niger=11.1,Plateau=6.0,
Adamawa=18.8,Bauchi=23.9,Borno=23.1,Gombe=21.4,Taraba=9.2,Yobe=36.8,Jigawa=30.4,Kaduna=10.9,
Kano=17.7,Katsina=12.7,Kebbi=15.8,Sokoto=21.1,Zamfara=19.8,Abia=4.7,Anambra=4.2,Ebonyi=9.2,
Enugu=3.8,Imo=3.6,Ekiti=7.2,Lagos=6.5,Ogun=8.6,Ondo=7.7,Osun=9.5,Oyo=11.8,
`Akwa Ibom`=6.0,Bayelsa=6.5,`Cross River`=5.3,Delta=8.0,Edo=6.3,Rivers=4.4)

no_educ <- c(FCT=24.0,Benue=24.0,Kogi=24.6,Kwara=38.2,Nasarawa=30.0,Niger=63.5,Plateau=23.7,
Adamawa=51.2,Bauchi=57.1,Borno=52.9,Gombe=61.6,Taraba=40.2,Yobe=73.7,Jigawa=56.9,Kaduna=41.2,
Kano=45.5,Katsina=45.7,Kebbi=78.9,Sokoto=81.6,Zamfara=71.8,Abia=8.9,Anambra=10.2,Ebonyi=23.4,
Enugu=17.2,Imo=11.1,Ekiti=12.3,Lagos=7.1,Ogun=16.6,Ondo=13.8,Osun=17.4,Oyo=21.2,
`Akwa Ibom`=13.5,Bayelsa=10.2,`Cross River`=14.2,Delta=9.7,Edo=15.6,Rivers=7.5)

electricity <- c(FCT=80.8,Benue=43.9,Kogi=59.8,Kwara=79.3,Nasarawa=59.1,Niger=54.1,Plateau=46.9,
Adamawa=44.8,Bauchi=34.4,Borno=42.6,Gombe=42.9,Taraba=23.0,Yobe=28.3,Jigawa=24.5,Kaduna=64.0,
Kano=52.1,Katsina=43.4,Kebbi=32.8,Sokoto=31.6,Zamfara=33.3,Abia=89.5,Anambra=81.5,Ebonyi=25.7,
Enugu=63.4,Imo=56.8,Ekiti=62.4,Lagos=98.9,Ogun=92.2,Ondo=55.3,Osun=77.9,Oyo=76.7,
`Akwa Ibom`=73.7,Bayelsa=47.1,`Cross River`=53.5,Delta=72.0,Edo=70.1,Rivers=81.9)

solid_fuel <- c(FCT=45.7,Benue=88.1,Kogi=82.2,Kwara=75.1,Nasarawa=76.3,Niger=89.3,Plateau=81.6,
Adamawa=91.9,Bauchi=95.8,Borno=92.4,Gombe=94.3,Taraba=92.2,Yobe=94.8,Jigawa=94.9,Kaduna=83.9,
Kano=83.3,Katsina=91.3,Kebbi=99.3,Sokoto=98.0,Zamfara=96.3,Abia=57.0,Anambra=57.6,Ebonyi=93.4,
Enugu=75.2,Imo=65.3,Ekiti=62.7,Lagos=3.5,Ogun=22.4,Ondo=61.9,Osun=55.2,Oyo=38.8,
`Akwa Ibom`=63.0,Bayelsa=52.4,`Cross River`=67.2,Delta=43.7,Edo=61.3,Rivers=36.7)

m <- read.csv(file.path(out_dir, "tb_state_master.csv"), stringsAsFactors = FALSE)
m$stunting    <- stunting[m$state]
m$women_thin  <- women_thin[m$state]
m$no_educ     <- no_educ[m$state]
m$electricity <- electricity[m$state]
m$solid_fuel  <- solid_fuel[m$state]
stopifnot(nrow(m) == 37,
          !anyNA(m[, c("stunting","women_thin","no_educ","electricity","solid_fuel")]))

# --- deprivation composite (PCA) -- all facets of one SES axis ---------------
dep_vars <- data.frame(poverty = m$poverty_wb, no_educ = m$no_educ,
                       solid_fuel = m$solid_fuel, no_elec = 100 - m$electricity,
                       stunting = m$stunting, thin = m$women_thin)
pca <- prcomp(dep_vars, scale. = TRUE)
pc1 <- pca$x[, 1]
if (cor(pc1, m$poverty_wb) < 0) pc1 <- -pc1   # orient: higher = more deprived
m$deprivation_index <- as.numeric(scale(pc1))
cat(sprintf("Deprivation PCA: PC1 explains %.0f%% of variance (6 SES/nutrition vars).\n",
            100 * summary(pca)$importance[2, 1]))

# --- KEY TEST: do these explain TB where HIV did not? ------------------------
inc <- (m$inc_min + m$inc_max) / 2                 # modelled incidence midpoint
cat("\n== Correlation with modelled incidence (undernutrition = the TB driver?) ==\n")
for (v in c("stunting","women_thin","no_educ","solid_fuel","deprivation_index","hiv_naiis")) {
  cat(sprintf("  %-18s r = %+.2f\n", v, cor(inc, m[[v]])))
}

# raw notification rate (NON-circular check) vs deprivation & access
cat("\n== Raw notification rate (log CNR) — deprivation vs access ==\n")
fit <- lm(log(cnr_2023) ~ V(deprivation_index) + V(xpert_lga_cov_2021), data = m)
co <- summary(fit)$coefficients
cat(sprintf("  deprivation  beta = %+.3f  p = %.3f\n", co[2,1], co[2,4]))
cat(sprintf("  access       beta = %+.3f  p = %.3f\n", co[3,1], co[3,4]))
cat(sprintf("  adj R-squared = %.2f  (still low => incidence x detection cancel in raw CNR)\n",
            summary(fit)$adj.r.squared))

write.csv(m, file.path(out_dir, "tb_state_master.csv"), row.names = FALSE)
cat("\nUpdated tb_state_master.csv with 5 NDHS covariates + deprivation index.\n")
cat("NOTE: incidence~deprivation is partly mechanical (low-access NW modelled as\n",
    "under-detected AND is most deprived); a proper joint/anchored model is the fix.\n")
# =============================================================================
