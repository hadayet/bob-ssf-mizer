# ============================================================
# 03_validate.R: stage 3, model evaluation and ensemble.
#
# For each calibration mode in MODES:
#   3a  CPUE test: 2010 and 2020 (neither is fitted in assessment mode)
#   3b  FRSS national landings, direction of change only
#   3c  Ensemble: perturb parameters, rebuild the basic model, apply the
#       stage 1 checks and the calibration; keep sets that pass both
# Output per mode: output/stage3_ensemble_<mode>.rds, stage3_*_<mode>.csv,
#                  output/stage3_validation_<mode>.pdf
#
# Runtime per set: about 0.5 min in assessment mode (sets that fail the
# stage 1 checks take seconds). The published run used N_ENS = 200;
# set a smaller value for a quick test, e.g. Sys.setenv(N_ENS = "10").
# ============================================================

source("00_setup.R")
library(parallel)

N_ENS   <- as.integer(Sys.getenv("N_ENS", "200"))     # members beyond the baseline
N_CORES <- as.integer(Sys.getenv("N_CORES", "1"))    # >1 on Mac/Linux only

frss_panel <- function(base) {
  if (!file.exists(FRSS_CSV)) return(NULL)
  fmap <- c(Hilsa = "Hilsa", BombayDuck = "Bombay_duck", Pomfret = "Pomfret",
            JewFish = "Drums_croakers", Catfish = "Sea_catfish")
  fr <- read.csv(FRSS_CSV, stringsAsFactors = FALSE) %>%
    mutate(MajorGroup = trimws(MajorGroup)) %>%
    filter(MajorGroup %in% names(fmap)) %>%
    transmute(species = unname(fmap[MajorGroup]), Year = as.integer(Year),
              Harvest = as.numeric(Harvest))
  chg <- function(y, yr) mean(y[yr %in% 2018:2020]) / mean(y[yr %in% 2002:2004]) - 1
  fr %>% group_by(species) %>%
    summarise(FRSS_national_pct = round(100 * chg(Harvest, Year)), .groups = "drop") %>%
    mutate(Model_nearshore_pct = round(100 * sapply(species, function(s)
             mean(base$Y[as.character(2018:2020), s]) /
             mean(base$Y[as.character(2002:2004), s]) - 1)),
           same_direction = sign(FRSS_national_pct) == sign(Model_nearshore_pct))
}

for (mode in MODES) {
  cat(sprintf("\n\n############ %s mode ############\n", toupper(mode)))
  base <- readRDS(stage_file("stage2_calibrated", mode))
  cache_dir <- file.path(OUT_DIR, paste0("ens_cache_", mode))
  dir.create(cache_dir, showWarnings = FALSE)

  # ---------- 3a. CPUE hold-out ----------
  val <- data.frame(species = sp, stations = stations[, "2020"],
                    CPUE2010_obs = round(cpue_rel_obs[, "2010"], 2),
                    CPUE2010_mod = round(base$cpue_rel[, "2010"], 2),
                    CPUE2020_obs = round(cpue_rel_obs[, "2020"], 2),
                    CPUE2020_mod = round(base$cpue_rel[, "2020"], 2), row.names = NULL)
  val$log_error_2010 <- round(log(val$CPUE2010_mod / val$CPUE2010_obs), 2)
  cat("\n===== 3a. CPUE against the fishers' data =====\n"); print(val, row.names = FALSE)
  cat(sprintf("\nWeighted RMS log error: 2010 %.3f | 2020 %.3f\n", val_rms(base), base$cpue_rms))
  if (mode == "fishers") cat("2020 was fitted in this mode; only 2010 is a test.\n")
  if (mode == "assessment") cat("Neither year was fitted in this mode; both are tests.\n")
  write.csv(val, stage_file("stage3_validation_cpue", mode, "csv"), row.names = FALSE)

  # ---------- 3b. FRSS ----------
  frss_tab <- frss_panel(base)
  if (!is.null(frss_tab)) {
    cat("\n===== 3b. Landings change 2002-04 to 2018-20: FRSS vs model =====\n")
    print(as.data.frame(frss_tab), row.names = FALSE)
    write.csv(frss_tab, stage_file("stage3_frss", mode, "csv"), row.names = FALSE)
  }

  # ---------- 3c. Ensemble ----------
  run_member <- function(i) {
    f <- file.path(cache_dir, sprintf("member_%03d.rds", i))
    if (file.exists(f)) return(readRDS(f))
    t0 <- Sys.time(); pert <- draw_pert(i)
    res <- tryCatch({
      basic <- build_basic(pert)
      chk   <- check_model(basic)
      if (!chk$pass) {
        list(i = i, pert = pert, accepted = FALSE, reason = "failed basic checks")
      } else {
        cal <- calibrate_mode(basic, mode, pert$theta, phi = pert$phi)
        if (is.null(cal)) stop("calibration failed")
        ok <- cal$fit_rms < mode_tol(mode)
        c(cal, list(i = i, pert = pert, val_rms = val_rms(cal), accepted = ok,
                    reason = ifelse(ok, "accepted", "poor fit")))
      }
    }, error = function(e) list(i = i, pert = pert, accepted = FALSE,
                                reason = paste("error:", conditionMessage(e))))
    if (!isTRUE(res$accepted)) res$params <- NULL
    saveRDS(res, f)
    cat(sprintf("  %s member %3d  %-22s %.1f min\n", mode, i, res$reason,
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    res
  }

  cat(sprintf("\n===== 3c. Ensemble: %d members (%s mode) =====\n", N_ENS, mode))
  members <- if (N_ENS > 0) mclapply(seq_len(N_ENS), run_member, mc.cores = N_CORES) else list()
  base_m <- c(base, list(i = 0, val_rms = val_rms(base),
                         accepted = base$fit_rms < mode_tol(mode), reason = "baseline"))
  all_m <- c(list(base_m), members)
  acc   <- Filter(function(m) isTRUE(m$accepted), all_m)

  nz <- function(x) if (is.null(x)) NA else x
  ens_tab <- data.frame(
    member  = sapply(all_m, `[[`, "i"),
    reason  = sapply(all_m, function(m) m$reason),
    theta   = round(sapply(all_m, function(m) if (!is.null(m$theta)) m$theta else m$pert$theta), 2),
    phi     = round(sapply(all_m, function(m) nz(m$pert$phi)), 2),
    fit_rms = round(sapply(all_m, function(m) nz(m$fit_rms)), 3),
    cpue2010_rms = round(sapply(all_m, function(m) nz(m$val_rms)), 3),
    cpue2020_rms = round(sapply(all_m, function(m) nz(m$cpue_rms)), 3))
  print(table(ens_tab$reason))
  cat(sprintf("Accepted: %d of %d\n", length(acc), nrow(ens_tab)))
  write.csv(ens_tab, stage_file("stage3_ensemble", mode, "csv"), row.names = FALSE)
  if (length(acc) < 5 && N_ENS >= 5)
    warning(mode, " mode: fewer than 5 accepted members. Check 'reason'.")

  if (length(acc) == 0) {
    warning(mode, " mode: no accepted models. Nothing to validate or project for this mode.")
    saveRDS(list(), stage_file("stage3_ensemble", mode))
    next
  }
  hist_df <- bind_rows(lapply(acc, function(m) {
    cp <- m$Y / boats_obs; cp <- sweep(cp, 2, cp["2000", ], "/")
    data.frame(member = m$i, Year = obs_yrs,
               Species = rep(sp, each = length(obs_yrs)), CPUE = as.vector(cp))
  })) %>% group_by(Species, Year) %>%
    summarise(med = median(CPUE), lo = quantile(CPUE, 0.05),
              hi = quantile(CPUE, 0.95), .groups = "drop")
  use <- if (mode == "fishers") c("reference", "held out (2010)", "fitted (2020)")
         else c("reference", "not fitted (2010)", "not fitted (2020)")
  pts <- data.frame(Species = rep(sp, 3), Year = rep(anchor_years, each = nsp),
                    CPUE = as.vector(cpue_rel_obs), Use = rep(use, each = nsp))
  pdf(stage_file("stage3_validation", mode, "pdf"), width = 11, height = 8)
  print(ggplot(hist_df, aes(Year)) +
          geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey80") +
          geom_line(aes(y = med), linewidth = 1) +
          geom_point(data = pts, aes(y = CPUE, shape = Use), size = 2.5, colour = "steelblue") +
          facet_wrap(~Species, scales = "free_y") +
          labs(title = sprintf("%s mode: accepted ensemble vs fishers' CPUE", mode),
               caption = "Line = median, band = 5-95% of accepted members") +
          theme_bw() + theme(legend.position = "bottom"))
  dev.off()

  saveRDS(lapply(acc, function(m) m[c("i", "params", "theta", "pert", "fit_rms", "val_rms", "cpue_rms", "Y", "cpue_rel")]),
          stage_file("stage3_ensemble", mode))
}
cat("\nSaved accepted models for each mode. Go to 04_project.R\n")
