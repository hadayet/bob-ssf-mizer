# ============================================================
# 02_calibrate.R: stage 2, calibration.
#
# MODES = "assessment" (main model): catchability, background mortality
# and availability are fitted to published F/M and M in 2020
# (data/assessment_targets.csv); abundance is scaled to the 2000 FGD
# landings. Fishers' CPUE is not fitted.
# MODES = "fishers,assessment" also fits catchability to the fishers'
# CPUE decline and compares the two (Appendix S1, Section S9).
# Effort = boats^THETA x (engine power per boat)^PHI x fishing season.
#
# Output per mode: output/stage2_calibrated_<mode>.rds, stage2_fit_<mode>.csv
# Comparison:      output/stage2_mode_comparison.csv, stage2_fit.pdf
# ============================================================

source("00_setup.R")

THETA <- 1    # 1: fishing mortality scales with boat numbers. Stage 3 varies it.

basic <- readRDS(file.path(OUT_DIR, "stage1_basic_model.rds"))
if (!check_model(basic)$pass)
  warning("Basic model failed stage 1 checks. Calibrating anyway.")

cat("\n===== Effort inputs from fishers' data (relative to 2000) =====\n")
print(round(rbind(boats = boats_shape, engine_power = hp_shape,
                  season_hilsa = season_h_shape, season_other = season_m_shape), 3))

tg <- load_assess_targets()
cat("\n===== Published targets (assessment mode) =====\n")
print(data.frame(species = sp, FM = tg$FM, FM_source = tg$FM_source,
                 M = round(tg$M, 2), M_source = tg$M_source,
                 F = round(tg$F, 2), row.names = NULL), row.names = FALSE)

cals <- list()
for (mode in MODES) {
  cat(sprintf("\n===== Calibrating: %s mode =====\n", mode))
  t0  <- Sys.time()
  cal <- calibrate_mode(basic, mode, THETA, phi = PHI, verbose = TRUE)
  if (is.null(cal)) stop("Calibration failed in ", mode, " mode: steady state not found.")
  cat(sprintf("Done in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

  sim <- run_history(cal$params, THETA)
  cal$rates2000 <- rates_at(cal$params, sim, 2000)
  cal$rates2020 <- rates_at(cal$params, sim, 2020)
  B <- getBiomass(sim); cal$B_rel2020 <- B["2020", sp] / B["2000", sp]

  fit <- data.frame(
    species      = sp,
    catchability = round(cal$q, 3),
    at_bound     = cal$at_bound,
    land2000_obs = round(land_obs[, "2000"]),
    land2000_mod = round(cal$Y["2000", ] / 1e6),
    CPUE2020_obs = round(cpue_rel_obs[, "2020"], 2),
    CPUE2020_mod = round(cal$cpue_rel[, "2020"], 2),
    F2020 = round(cal$rates2020[, "F"], 2), M2020 = round(cal$rates2020[, "M"], 2),
    FM2020 = round(cal$rates2020[, "FM"], 2), FM_published = tg$FM,
    B2020_B2000 = round(cal$B_rel2020, 2), row.names = NULL)
  if (mode == "assessment") {
    fit$availability <- round(cal$avail, 2)
    fit$background_M <- round(cal$bg_mort, 2)
  }
  cat(sprintf("\n----- Fit, %s mode -----\n", mode))
  print(fit, row.names = FALSE)
  cat(sprintf("\nMode objective (RMS log error): %.3f  (tolerance %.2f)\n",
              cal$fit_rms, mode_tol(mode)))
  cat(sprintf("Fishers' CPUE 2020 misfit (weighted RMS log): %.3f\n", cal$cpue_rms))
  write.csv(fit, stage_file("stage2_fit", mode, "csv"), row.names = FALSE)

  chk <- check_model(cal$params)
  cat(sprintf("Ecological checks on calibrated model: %s\n",
              ifelse(chk$pass, "ALL PASS", paste("FAIL:", paste(chk$table$species[!chk$table$ok], collapse = ", ")))))

  pert0 <- default_pert(); pert0$theta <- THETA; pert0$phi <- PHI
  cal$pert <- pert0; cal$checks <- chk$table
  saveRDS(cal, stage_file("stage2_calibrated", mode))
  cals[[mode]] <- cal
}

# ---------- side-by-side comparison ----------
if (length(cals) == 2) {
  f <- cals$fishers; a <- cals$assessment
  cmp <- data.frame(
    species = sp,
    CPUE2020_fishers_data = round(cpue_rel_obs[, "2020"], 2),
    CPUE2020_fishers_mode = round(f$cpue_rel[, "2020"], 2),
    CPUE2020_assess_mode  = round(a$cpue_rel[, "2020"], 2),
    FM_published          = tg$FM,
    FM_fishers_mode       = round(f$rates2020[, "FM"], 2),
    FM_assess_mode        = round(a$rates2020[, "FM"], 2),
    B2020_fishers_mode    = round(f$B_rel2020, 2),
    B2020_assess_mode     = round(a$B_rel2020, 2), row.names = NULL)
  cat("\n===== The two calibrations side by side =====\n")
  print(cmp, row.names = FALSE)
  cat("\nFishers mode matches the CPUE decline but needs F/M far above the\n",
      "assessments. Assessment mode matches F/M but not the CPUE decline.\n",
      "Carry both into stages 3 and 4 as alternative hypotheses.\n")
  write.csv(cmp, file.path(OUT_DIR, "stage2_mode_comparison.csv"), row.names = FALSE)
}

# ---------- plot: CPUE paths per mode vs fishers' points ----------
path <- bind_rows(lapply(names(cals), function(m) {
  cp <- cals[[m]]$Y / boats_obs; cp <- sweep(cp, 2, cp["2000", ], "/")
  data.frame(Mode = m, Year = obs_yrs, Species = rep(sp, each = length(obs_yrs)),
             CPUE = as.vector(cp))
}))
pts <- data.frame(Species = rep(sp, 2), Year = rep(c(2000, 2020), each = nsp),
                  CPUE = c(rep(1, nsp), cpue_rel_obs[, "2020"]))
pdf(file.path(OUT_DIR, "stage2_fit.pdf"), width = 11, height = 8)
print(ggplot(path, aes(Year, CPUE, colour = Mode)) + geom_line(linewidth = 1) +
        geom_point(data = pts, aes(Year, CPUE), inherit.aes = FALSE,
                   colour = "black", size = 2.5) +
        facet_wrap(~Species, scales = "free_y") +
        labs(title = "CPUE per boat relative to 2000: two calibration modes",
             subtitle = "Points = fishers' data (2010 withheld)") +
        theme_bw() + theme(legend.position = "bottom"))
dev.off()
cat("\nSaved. Go to 03_validate.R\n")
