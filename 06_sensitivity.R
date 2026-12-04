# ============================================================
# 06_sensitivity.R: sensitivity analyses in Appendix S1.
#
# Table S10 (Section S9): catchability fitted to the fishers' 2000-2020
#   CPUE decline instead of published mortality; reports the F/M this
#   needs and whether the fit reaches its tolerance.
# Table S11 (Section S10): hilsa target F/M 0.45 and M 1.10 (Barua & Liu,
#   2025) instead of 1.96 and 1.03 (Alam et al., 2021). Compares hilsa
#   CPUE, FRSS direction and scenario results with the main model.
#   Baseline parameter set only.
#
# Needs stages 1-3 (stage1_basic_model.rds,
# stage2_calibrated_assessment.rds, stage3_frss_assessment.csv).
# Output: output/sensitivity/TableS10_fishers_mode.csv,
#         TableS11_low_hilsa_F.csv, TableS11_hilsa_fit.csv
# ============================================================

source("00_setup.R")
SEN <- file.path(OUT_DIR, "sensitivity"); dir.create(SEN, showWarnings = FALSE)
basic <- readRDS(file.path(OUT_DIR, "stage1_basic_model.rds"))
main  <- readRDS(stage_file("stage2_calibrated", "assessment"))
scen  <- read_scenarios()
tg    <- load_assess_targets()

# ---------------- Table S10: fishers-mode calibration ----------------
cat("\n===== Table S10: calibrating catchability to the fishers' CPUE decline =====\n")
fm <- calibrate(basic, theta = 1, phi = 0.5, verbose = TRUE)
simf <- run_history(fm$params, 1)
rf <- rates_at(fm$params, simf, 2020)
s10 <- data.frame(
  species        = sp,
  CPUE2020_obs   = round(cpue_rel_obs[, "2020"], 2),
  CPUE2020_model = round(fm$cpue_rel[, "2020"], 2),
  CPUE2010_obs   = round(cpue_rel_obs[, "2010"], 2),
  CPUE2010_model = round(fm$cpue_rel[, "2010"], 2),
  FM2020_needed  = round(rf[, "FM"], 1),
  FM_published   = tg$FM,
  catchability   = signif(fm$q, 3),
  at_upper_bound = fm$q >= Q_MAX * 0.99, row.names = NULL)
print(s10, row.names = FALSE)
cat(sprintf("\nFit (weighted RMS log error, 2020 CPUE): %.3f  (tolerance %.2f) -> %s\n",
            fm$fit_rms, FIT_TOL, ifelse(fm$fit_rms < FIT_TOL, "PASSES", "FAILS")))
cat(sprintf("2010 CPUE error: %.3f\n", val_rms(fm)))
cat(sprintf("F/M needed in 2020: %.1f to %.1f (published %.2f to %.2f)\n",
            min(rf[, "FM"]), max(rf[, "FM"]), min(tg$FM), max(tg$FM)))
chk <- check_model(fm$params)
cat("Ecological checks:", ifelse(chk$pass, "ALL PASS",
    paste("FAIL:", paste(chk$table$species[!chk$table$ok], collapse = ", "))), "\n")
write.csv(s10, file.path(SEN, "TableS10_fishers_mode.csv"), row.names = FALSE)

# ---------------- Table S11: low hilsa fishing mortality ----------------
cat("\n===== Table S11: low hilsa F (F/M 0.45, M 1.10) =====\n")
a <- read.csv(ASSESS_CSV, stringsAsFactors = FALSE)
a$FM[a$species == "Hilsa"] <- 0.45
a$M[a$species == "Hilsa"]  <- 1.10
tmp <- file.path(SEN, "assessment_targets_lowhilsaF.csv")
write.csv(a, tmp, row.names = FALSE)
ASSESS_CSV_MAIN <- ASSESS_CSV
ASSESS_CSV <- tmp
low <- calibrate_assess(basic, theta = 1, phi = 0.5, verbose = TRUE)
ASSESS_CSV <- ASSESS_CSV_MAIN
low$pert <- list(phi = 0.5); low$i <- 0
main$i <- 0

yield_change <- function(m) {
  Y <- m$Y[, "Hilsa"]
  round(100 * (mean(Y[as.character(2018:2020)]) / mean(Y[as.character(2002:2004)]) - 1))
}
frss <- read.csv(stage_file("stage3_frss", "assessment", "csv"), stringsAsFactors = FALSE)
cat(sprintf("Hilsa CPUE 2010: observed %.2f | main %.2f | low F %.2f\n",
            cpue_rel_obs["Hilsa", "2010"], main$cpue_rel["Hilsa", "2010"], low$cpue_rel["Hilsa", "2010"]))
cat(sprintf("Hilsa CPUE 2020: observed %.2f | main %.2f | low F %.2f\n",
            cpue_rel_obs["Hilsa", "2020"], main$cpue_rel["Hilsa", "2020"], low$cpue_rel["Hilsa", "2020"]))
cat(sprintf("Hilsa landings change 2002-04 to 2018-20: FRSS %+d%% | main %+d%% | low F %+d%%\n",
            frss$FRSS_national_pct[frss$species == "Hilsa"], yield_change(main), yield_change(low)))

pm <- run_scenarios(main, scen) %>% mutate(Model = "Main (hilsa F/M 1.96)")
pl <- run_scenarios(low,  scen) %>% mutate(Model = "Low hilsa F (F/M 0.45)")
s11 <- bind_rows(pm, pl) %>%
  filter(Year %in% c(2035, 2050), Species %in% c("Hilsa", "Community")) %>%
  select(Model, Scenario, Species, Year, Biomass, Yield) %>%
  mutate(across(c(Biomass, Yield), ~ round(.x, 2))) %>%
  arrange(Species, Scenario, Year, Model)
print(as.data.frame(s11), row.names = FALSE)
write.csv(s11, file.path(SEN, "TableS11_low_hilsa_F.csv"), row.names = FALSE)
hil <- data.frame(
  quantity = c("Hilsa CPUE 2010 (rel. 2000)", "Hilsa CPUE 2020 (rel. 2000)",
               "Hilsa landings change 2002-04 to 2018-20 (%)", "Hilsa F 2000", "Hilsa F 2020"),
  observed = c(cpue_rel_obs["Hilsa", "2010"], cpue_rel_obs["Hilsa", "2020"],
               frss$FRSS_national_pct[frss$species == "Hilsa"], NA, NA),
  main  = c(main$cpue_rel["Hilsa", "2010"], main$cpue_rel["Hilsa", "2020"], yield_change(main),
            main$rates2000["Hilsa", "F"], main$rates2020["Hilsa", "F"]),
  low_F = c(low$cpue_rel["Hilsa", "2010"], low$cpue_rel["Hilsa", "2020"], yield_change(low),
            rates_at(low$params, run_history(low$params, 1), 2000)["Hilsa", "F"],
            low$rates2020["Hilsa", "F"]))
hil[, -1] <- round(hil[, -1], 2)
print(hil, row.names = FALSE)
write.csv(hil, file.path(SEN, "TableS11_hilsa_fit.csv"), row.names = FALSE)
cat("\nDone. Results in", SEN, "\n")
