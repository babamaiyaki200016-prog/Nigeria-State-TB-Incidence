# =============================================================================
# Sub-national TB, Nigeria — reconstruct 2023 state NOTIFICATION COUNTS
#
# WHY THIS SCRIPT EXISTS: the NTBLCP 2023 report publishes state TB data only as
# RATES (Fig 13 CNR/100k). Absolute per-state counts are NOT tabulated anywhere in
# the report (verified: full-text search of all 124 pages), and the Global Fund /
# WHO release Nigeria TB counts only NATIONALLY. So counts must be reconstructed:
#         count(state) = CNR(state) x population(state) / 100,000
#
# This is the DEFENSIBLE version of that reconstruction:
#   * populations are SOURCED and citable (not guessed);
#   * a SINGLE, REPORTED calibration constant aligns the total to the 371,019
#     national notifications (vs the earlier Gemini script's hidden per-state
#     scaling + dumping the whole rounding residual onto the largest state);
#   * the calibration constant's distance from 1.0 is itself the DIAGNOSTIC of how
#     well the population base matches the denominator NTBLCP actually used.
#
# Population source: citypopulation.de (2022 projection, dated 2022-03-21) built on
# the 2006 NPopC census. 5 states' 2022 projection were truncated in the source and
# are INTERPOLATED from their 2006 census x the median 2022/2006 growth ratio of the
# other 32 states (flagged pop_interpolated = TRUE). 2006 census for those 5
# cross-checked to the 2009 Official Gazette.
# =============================================================================

out_dir <- file.path("data", "tb_ntblcp")
NAT_NOTIFIED_2023 <- 371019   # NTBLCP 2023 report, national total

# --- population table: 2006 census (all 37) + 2022 projection (32 sourced) -----
pop <- read.csv(text = "state,census_2006,proj_2022
Abia,2845380,4143100
Adamawa,3178950,4902100
Akwa Ibom,3902051,4979400
Anambra,4177828,5953500
Bauchi,4653066,8308800
Bayelsa,1704515,2537400
Benue,4253641,6141300
Borno,4171104,6111500
Cross River,2892988,4406200
Delta,4112445,5636100
Ebonyi,2176947,3242500
Edo,3233366,4777000
Ekiti,2398957,3592200
Enugu,3267837,4690100
FCT,1406239,3067500
Gombe,2365040,3960100
Imo,3927563,5459300
Jigawa,4361002,7499100
Kaduna,6113503,9032200
Kano,9401288,15462200
Katsina,5801584,10368500
Kebbi,3256541,5563900
Kogi,3314043,4466800
Kwara,2365353,3551000
Lagos,9113605,13491800
Nasarawa,1869377,2886000
Niger,3954772,6783300
Ogun,3751140,6379500
Ondo,3460877,5316600
Osun,3416959,4435800
Oyo,5580894,7976100
Plateau,3206531,4717300
Rivers,5198716,NA
Sokoto,3702676,NA
Taraba,2294800,NA
Yobe,2321339,NA
Zamfara,3278873,NA
", stringsAsFactors = FALSE, strip.white = TRUE)

# interpolate the 5 missing 2022 projections via median state growth ratio
ratio <- with(pop[!is.na(pop$proj_2022), ], proj_2022 / census_2006)
med_ratio <- median(ratio)
pop$pop_interpolated <- is.na(pop$proj_2022)
pop$proj_2022[pop$pop_interpolated] <-
  round(pop$census_2006[pop$pop_interpolated] * med_ratio)
cat(sprintf("Median 2022/2006 growth ratio = %.3f (applied to %d states)\n",
            med_ratio, sum(pop$pop_interpolated)))

# --- join CNR (Layer 1 foundation) and reconstruct ----------------------------
state <- read.csv(file.path(out_dir, "ntblcp_2023_state.csv"),
                  stringsAsFactors = FALSE)
df <- merge(state[, c("state", "cnr_2023", "xpert_lga_cov_2023")],
            pop, by = "state", all = TRUE)
stopifnot(nrow(df) == 37, !anyNA(df$cnr_2023), !anyNA(df$proj_2022))

df$raw_count <- df$cnr_2023 * df$proj_2022 / 1e5

# SINGLE calibration constant -> total matches national notifications exactly
calib <- NAT_NOTIFIED_2023 / sum(df$raw_count)
df$count_calibrated <- df$raw_count * calib

cat(sprintf("\nVALIDATION: reconstructed raw total = %s vs national %s\n",
            format(round(sum(df$raw_count)), big.mark = ","),
            format(NAT_NOTIFIED_2023, big.mark = ",")))
cat(sprintf("Single calibration constant = %.4f  (closer to 1.00 = better pop base)\n",
            calib))

# integer counts summing EXACTLY to national, via largest-remainder (no dumping)
target <- df$count_calibrated
floors <- floor(target)
resid  <- NAT_NOTIFIED_2023 - sum(floors)
order_rem <- order(target - floors, decreasing = TRUE)
add <- rep(0, nrow(df)); if (resid > 0) add[order_rem[seq_len(resid)]] <- 1
df$tb_cases_2023 <- as.integer(floors + add)
stopifnot(sum(df$tb_cases_2023) == NAT_NOTIFIED_2023)

# --- report -------------------------------------------------------------------
out <- df[order(-df$tb_cases_2023),
          c("state", "cnr_2023", "proj_2022", "pop_interpolated",
            "tb_cases_2023", "xpert_lga_cov_2023")]
cat("\n== Reconstructed 2023 state TB notification counts (top 8) ==\n")
print(head(out[, c("state", "cnr_2023", "tb_cases_2023")], 8), row.names = FALSE)
cat("...\n")
print(tail(out[, c("state", "cnr_2023", "tb_cases_2023")], 3), row.names = FALSE)

write.csv(out, file.path(out_dir, "ntblcp_2023_state_counts.csv"), row.names = FALSE)
cat("\nWrote", file.path(out_dir, "ntblcp_2023_state_counts.csv"),
    "- reconstructed, NOT reported counts. Flagged pop_interpolated for 5 states.\n")
# =============================================================================
