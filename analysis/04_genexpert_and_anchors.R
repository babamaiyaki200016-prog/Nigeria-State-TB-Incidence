# =============================================================================
# Sub-national TB, Nigeria — add 2018 GeneXpert distribution + 2018 actual
# state notification anchors (both REAL tables from the 2018 NTBLCP report).
#
# Sources (transcribed from tables):
#   NTBLCP 2018 Annual Report:
#     - GeneXpert machines by state, 2018 (zonal tables, p.11-13; sum = 394).
#     - Actual DS-TB & DR-TB notifications for 9 LTR-supported states
#       (p.61-62; DS sum = 27,482; DR sum = 516) -> real ground-truth counts.
#   NTBLCP 2021 report: GeneXpert machines by state (from 03_extend_panel.R).
#
# The Kenya 2019 NTLDP report is a DIFFERENT country -> used only as the
# deliverable TEMPLATE (county CNR choropleth + county-profile annex), not data.
# =============================================================================

out_dir <- file.path("data", "tb_ntblcp")

# --- 2018 GeneXpert machines by state (2018 report, p.11-13) -----------------
gx2018 <- c(
  Benue = 28, FCT = 16, Kogi = 7, Kwara = 6, Nasarawa = 19, Niger = 12, Plateau = 13,
  Adamawa = 6, Bauchi = 12, Borno = 5, Gombe = 7, Taraba = 8, Yobe = 5,
  Jigawa = 7, Kaduna = 12, Kano = 17, Katsina = 10, Kebbi = 5, Sokoto = 6, Zamfara = 7,
  Abia = 5, Anambra = 9, Ebonyi = 6, Enugu = 13, Imo = 10,
  `Akwa Ibom` = 13, Bayelsa = 7, `Cross River` = 12, Delta = 10, Edo = 8, Rivers = 12,
  Ekiti = 6, Lagos = 32, Ogun = 13, Ondo = 8, Osun = 12, Oyo = 10
)
stopifnot(length(gx2018) == 37, sum(gx2018) == 394)  # matches "394 in Q4 2018"

# join to 2021 machine counts from the distribution table
xp2021 <- read.csv(file.path(out_dir, "ntblcp_2021_genexpert_distribution.csv"),
                   stringsAsFactors = FALSE)
gx <- merge(data.frame(state = names(gx2018), gx_machines_2018 = as.numeric(gx2018)),
            xp2021[, c("state", "xpert_machines")], by = "state", all = TRUE)
names(gx)[names(gx) == "xpert_machines"] <- "gx_machines_2021"
stopifnot(nrow(gx) == 37)
gx$gx_growth_18_21 <- gx$gx_machines_2021 - gx$gx_machines_2018

cat("== GeneXpert machines by state: 2018 -> 2021 ==\n")
cat(sprintf("National machines: 394 (2018) -> %d (2021).\n", sum(gx$gx_machines_2021)))
big <- gx[order(-gx$gx_growth_18_21), ][1:5, ]
cat("Biggest state expansions:",
    paste0(big$state, " (+", big$gx_growth_18_21, ")", collapse = ", "), "\n")

# --- 2018 ACTUAL state notification counts, 9 states (2018 report p.61-62) ----
anchor <- read.csv(text = "state,ds_tb_2018,dr_tb_2018
Adamawa,2757,67
Bauchi,3324,63
Borno,2480,36
Gombe,1534,61
Jigawa,2512,30
Kano,8007,139
Plateau,2626,50
Taraba,2645,57
Yobe,1597,13
", stringsAsFactors = FALSE, strip.white = TRUE)
stopifnot(sum(anchor$ds_tb_2018) == 27482, sum(anchor$dr_tb_2018) == 516)
cat(sprintf(
  "\n== 2018 ACTUAL notification anchor (9 states) ==\n  DS-TB total %s, DR-TB total %s. Kano DS-TB = %s (real count).\n",
  format(sum(anchor$ds_tb_2018), big.mark = ","),
  sum(anchor$dr_tb_2018), format(anchor$ds_tb_2018[anchor$state == "Kano"], big.mark = ",")))

write.csv(gx,     file.path(out_dir, "ntblcp_genexpert_machines_panel.csv"), row.names = FALSE)
write.csv(anchor, file.path(out_dir, "ntblcp_2018_actual_9states.csv"),     row.names = FALSE)
cat("\nWrote GeneXpert machine panel (2018+2021) and 2018 9-state actual anchor.\n")
# =============================================================================
