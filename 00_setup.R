# ============================================================
# 00_setup.R: shared settings, data and functions.
# Sourced by every stage script; do not run it on its own.
#
# Stages (run in order; see run_all.R):
#   01_basic_model.R    basic model from life-history data, ecological checks
#   02_calibrate.R      calibration to published F/M and M in 2020
#   03_validate.R       test against fishers' CPUE and FRSS landings; ensemble
#   04_project.R        seven fishing and closure scenarios, 2020-2050
#   05_paper_outputs.R  manuscript tables and figures
#   06_sensitivity.R    Tables S10 and S11 (Appendix S1, Sections S9-S10)
#
# The model has no environmental forcing; fishing is the only driver.
# ============================================================

suppressPackageStartupMessages({
  library(mizer); library(dplyr); library(tidyr); library(ggplot2)
})
cat("mizer version:", as.character(packageVersion("mizer")), "\n")

# ---------------- files -------------------------------------
DATA_DIR     <- "data"
FISHERS_CSV  <- file.path(DATA_DIR, "fishers_fgd.csv")          # focus group discussion data
LH_CSV       <- file.path(DATA_DIR, "species_lifehistory.csv")
SCEN_CSV     <- file.path(DATA_DIR, "scenarios.csv")
ASSESS_CSV   <- file.path(DATA_DIR, "assessment_targets.csv")   # published F/M and M
FRSS_CSV     <- file.path(DATA_DIR, "frss_landings.csv")        # national landings (stage 3)
HILSA_F_CSV  <- file.path(DATA_DIR, "hilsa_F_series.csv")       # published hilsa F by year
OUT_DIR      <- "output"
dir.create(OUT_DIR, showWarnings = FALSE)

# ---------------- settings ----------------------------------
NO_W      <- 100      # size bins
Q_NOMINAL <- 0.3      # placeholder catchability in the basic model
Q_MIN <- 0.001; Q_MAX <- 5
MAX_ITER  <- 25
DRIFT_TOL <- 0.06     # max biomass drift over 50 yr at steady effort (long-lived snappers settle slowly)
FIT_TOL   <- 0.20     # fishers mode: weighted RMS log CPUE error allowed at 2020
FIT_TOL_A <- 0.10     # assessment mode: RMS log error allowed on F and M targets
MAX_ITER_A <- 20      # assessment-mode iterations
MK_PRIOR  <- 1.5      # M = MK_PRIOR x K where no M estimate is published

# Calibration mode: "assessment" (main model) fits published F/M and M;
# "fishers" fits the fishers' CPUE decline (Appendix S1, Section S9).
MODES <- strsplit(Sys.getenv("MODES", "assessment"), ",")[[1]]
GEARS     <- c("hilsa", "mixed")   # hilsa gear catches hilsa only

anchor_years <- c(2000, 2010, 2020)
obs_yrs      <- 2000:2020

# ============================================================
# A. Biology
# ============================================================
lh  <- read.csv(LH_CSV, stringsAsFactors = FALSE)
sp  <- lh$species
nsp <- length(sp)
if (!"beta" %in% names(lh))
  stop("species_lifehistory.csv needs a 'beta' column (see data/README.md).")
guild_sigma <- c(planktivore = 2.0, piscivore = 1.3, benthic = 1.6)

default_pert <- function() list(
  wf = rep(1, nsp), kf = rep(1, nsp), bf = rep(1, nsp),
  rl = rep(0.5, nsp), cross = 0.4, theta = 1, af = 1, phi = 0.5)

draw_pert <- function(i) {
  set.seed(1000 + i)
  list(wf    = exp(rnorm(nsp, 0, 0.10)),   # body size
       kf    = exp(rnorm(nsp, 0, 0.15)),   # growth rate
       bf    = exp(rnorm(nsp, 0, 0.40)),   # predator/prey mass ratio
       rl    = runif(nsp, 0.3, 0.8),       # reproduction level
       cross = runif(1, 0.2, 0.7),         # pelagic-demersal overlap
       theta = runif(1, 0.8, 1.6),         # effort = boats^theta
       af    = runif(1, 0.6, 1.4),         # scales availability < 1 (refuges)
       phi   = runif(1, 0, 1))             # weight of engine power in effort
}

# ============================================================
# B. Basic model: biology only (no catch or CPUE data)
# ============================================================
build_basic <- function(pert = default_pert()) {
  spp <- data.frame(
    species = sp,
    w_inf   = lh$w_inf * pert$wf,
    w_mat   = lh$w_mat * pert$wf,
    k_vb    = lh$k_vb  * pert$kf,
    beta    = lh$beta  * pert$bf,
    sigma   = unname(guild_sigma[lh$guild]),
    stringsAsFactors = FALSE)
  spp$w_max <- 1.1 * spp$w_inf
  # Egg (recruit) size. Default 0.001 g; larger for mouthbrooders such as
  # ariid catfishes, whose young skip the smallest, most heavily preyed sizes.
  if ("w_min" %in% names(lh)) spp$w_min <- ifelse(is.na(lh$w_min), 0.001, lh$w_min)

  inter <- outer(lh$habitat, lh$habitat,
                 function(a, b) ifelse(a == b, 1, pert$cross))
  # Optional 'availability' column: how exposed a group is to the other
  # modelled predators (e.g. estuarine juveniles). Scales its prey column.
  if ("availability" %in% names(lh)) {
    av <- ifelse(lh$availability < 1, pmin(1, lh$availability * pert$af), 1)
    inter <- sweep(inter, 2, av, "*")
  }
  dimnames(inter) <- list(sp, sp)

  # Gears go into the constructor: in mizer 3.x setFishing() ignores a
  # gear_params argument, and gear_params<- resets effort to zero.
  gp <- data.frame(species = sp,
                   gear = ifelse(sp == "Hilsa", "hilsa", "mixed"),
                   sel_func = "knife_edge",
                   knife_edge_size = lh$sel_frac * spp$w_mat,
                   catchability = Q_NOMINAL, stringsAsFactors = FALSE)
  p <- suppressMessages(suppressWarnings(
    newMultispeciesParams(spp, interaction = inter, min_w = 1e-3,
                          max_w = 1.2 * max(spp$w_max), no_w = NO_W,
                          gear_params = gp,
                          initial_effort = setNames(c(1, 1), GEARS))))
  p <- steady(p, progress_bar = FALSE)
  p <- setBevertonHolt(p, reproduction_level = pert$rl)
  steady(p, progress_bar = FALSE)
}

# ============================================================
# C. Ecological checks (stages 1, 2, 3)
# ============================================================
check_model <- function(p) {
  spc <- species_params(p)
  wv  <- w(p)
  fl  <- getFeedingLevel(p)
  fl_mat <- sapply(seq_len(nsp), function(i)
    fl[i, which.min(abs(log(wv) - log(spc$w_mat[i])))])

  gc   <- getGrowthCurves(p, max_age = 12)          # ~0.25 yr steps
  ages <- as.numeric(dimnames(gc)[[2]])
  age_mod <- sapply(seq_len(nsp), function(i) {
    g <- gc[i, ]; k <- which(g >= spc$w_mat[i])[1]
    if (is.na(k)) return(NA)
    if (k == 1) return(ages[1])
    ages[k - 1] + (spc$w_mat[i] - g[k - 1]) / (g[k] - g[k - 1]) *
      (ages[k] - ages[k - 1])
  })
  age_vb <- -log(1 - (spc$w_mat / spc$w_inf)^(1 / 3)) / spc$k_vb

  sim <- project(p, t_max = 50, t_save = 1, progress_bar = FALSE)
  Bt  <- getBiomass(sim)
  drift <- abs(Bt[nrow(Bt), ] / Bt[1, ] - 1)

  tab <- data.frame(
    species        = sp,
    erepro         = signif(spc$erepro, 3),
    repro_level    = round(getReproductionLevel(p), 2),
    feeding_at_mat = round(fl_mat, 2),
    age_mat_model  = round(age_mod, 2),
    age_mat_VB     = round(age_vb, 2),
    drift_50y      = round(drift, 3),
    row.names = NULL)
  ratio <- tab$age_mat_model / tab$age_mat_VB
  tab$ok_erepro  <- tab$erepro < 1
  tab$ok_feeding <- tab$feeding_at_mat > 0.2 & tab$feeding_at_mat < 0.9
  tab$ok_growth  <- !is.na(ratio) & ratio > 0.5 & ratio < 2
  tab$ok_stable  <- tab$drift_50y < DRIFT_TOL
  tab$ok <- with(tab, ok_erepro & ok_feeding & ok_growth & ok_stable)
  list(table = tab, pass = all(tab$ok))
}

# Mortality breakdown for one species at small sizes (why erepro > 1)
mortality_breakdown <- function(p, species) {
  i  <- which(species_params(p)$species == species)
  wm <- species_params(p)$w_mat[i]
  wv <- w(p); k <- which(wv >= 1e-3 & wv <= wm)
  k  <- k[unique(round(seq(1, length(k), length.out = 8)))]
  ext <- tryCatch(getExtMort(p)[i, k], error = function(e) rep(NA, length(k)))
  data.frame(species = species, w_g = signif(wv[k], 2),
             predation  = round(getPredMort(p)[i, k], 2),
             fishing    = round(getFMort(p)[i, k], 2),
             background = round(ext, 2),
             growth_g_per_yr = signif(getEGrowth(p)[i, k], 2))
}

# ============================================================
# D. Fishers' data
# ============================================================
grp2sp <- setNames(lh$species, lh$MajorGroup)
raw <- read.csv(FISHERS_CSV, encoding = "latin1",
                stringsAsFactors = FALSE, check.names = TRUE)
fd  <- raw[raw$MajorGroup %in% lh$MajorGroup, ]
fd$sp <- unname(grp2sp[fd$MajorGroup])

tab_fd <- function(x, fun) {
  m <- tapply(x, list(fd$sp, fd$Year), fun)
  m[sp, as.character(anchor_years), drop = FALSE]
}
cpue_obs <- tab_fd(fd$CPUEPerBoatPerYear, function(v) mean(v, na.rm = TRUE))
land_obs <- tab_fd(fd$TotalAnnualHarvestKg, function(v) sum(v, na.rm = TRUE)) / 1000
stations <- tab_fd(fd$Station, function(v) length(unique(v)))
months   <- tab_fd(fd$Month, function(v) mean(v, na.rm = TRUE))

cpue_rel_obs <- cpue_obs / cpue_obs[, "2000"]
w_sp <- stations[, "2020"] / sum(stations[, "2020"])

# Each record is one species reported by one FGD group in one year; fleet
# values (boats, engine power per boat, months) repeat on every species
# record of that group. Boats: mean of NumberOfBoatED over the records of
# each group-year, relative to 2000, median across groups.
boats_t     <- tab_fd(fd$NumberOfBoatED, function(v) mean(v, na.rm = TRUE))
boats_rel   <- boats_t / boats_t[, "2000"]
boats_shape <- apply(boats_rel, 2, median)

# Fishing season (months fished per year) relative to 2000.
# Captures closures and bans. Hilsa gets its own season.
season_rel     <- months / months[, "2000"]
season_h_shape <- season_rel["Hilsa", ]
season_m_shape <- apply(season_rel[sp != "Hilsa", , drop = FALSE], 2, median)

# Engine power per boat relative to 2000, median across groups.
# Effort = boats^theta x (engine power)^PHI x season. PHI = 0: boats only.
PHI      <- as.numeric(Sys.getenv("PHI", "0.5"))   # baseline; ensemble varies 0-1
hp_obs_t <- tab_fd(fd$TotalEngineHPEd, function(v) mean(v, na.rm = TRUE))
hp_shape <- apply(hp_obs_t / hp_obs_t[, "2000"], 2, median)

interp_log <- function(v) setNames(exp(approx(anchor_years, log(v), obs_yrs)$y), obs_yrs)
interp_lin <- function(v) setNames(approx(anchor_years, v, obs_yrs)$y, obs_yrs)
boats_obs    <- interp_log(boats_shape)
season_h_obs <- interp_lin(season_h_shape)
season_m_obs <- interp_lin(season_m_shape)
hp_obs       <- interp_log(hp_shape)

# Five-year windows as in the FGDs; the model is at steady state in 2000,
# so its 2000 value equals the mean of the preceding five years.
win <- list(`2000` = 2000, `2010` = 2006:2010, `2020` = 2016:2020)

# Effort array (time x gear): boats^theta x engine power^PHI x season
effort_array <- function(boats, season_h, season_m, theta, yrs,
                         hp = rep(1, length(yrs))) {
  b <- boats^theta * hp^PHI
  array(c(b * season_h, b * season_m), dim = c(length(yrs), 2),
        dimnames = list(time = yrs, gear = GEARS))
}
# ---- Hilsa: effort shape from published fishing mortality ----
# If hilsa_F_series.csv exists, the hilsa gear follows the log-linear trend
# of published F (from HILSA_F_FROM onward) instead of the fleet index.
# Published annual F already includes the bans, so no season multiplier is
# applied to the history. Future scenarios scale from the 2020 value.
HILSA_F_FROM <- as.numeric(Sys.getenv("HILSA_F_FROM", "2000"))
USE_HILSA_F  <- Sys.getenv("USE_HILSA_F", "TRUE") == "TRUE"
hilsa_F_trend <- NULL
if (USE_HILSA_F && file.exists(HILSA_F_CSV)) {
  hf <- read.csv(HILSA_F_CSV); hf <- hf[hf$Year >= HILSA_F_FROM & is.finite(hf$F), ]
  fitF <- lm(log(F) ~ Year, data = hf)
  hilsa_F_trend <- setNames(exp(predict(fitF, data.frame(Year = obs_yrs))), obs_yrs)
  hilsa_F_trend <- hilsa_F_trend / hilsa_F_trend[["2000"]]
}
hilsa_mult <- function(theta) {        # multiplier on the hilsa gear, by year
  if (is.null(hilsa_F_trend)) return(setNames(rep(1, length(obs_yrs)), obs_yrs))
  hilsa_F_trend / (boats_obs^theta * hp_obs^PHI * season_h_obs)
}
effort_hist <- function(theta) {
  e <- effort_array(boats_obs, season_h_obs, season_m_obs, theta, obs_yrs, hp = hp_obs)
  e[, "hilsa"] <- e[, "hilsa"] * hilsa_mult(theta)
  e
}

cpue_rel_mod <- function(Y) {                # CPUE per boat, as in the FGDs
  cp <- Y / boats_obs
  m  <- sapply(win, function(yy) colMeans(cp[as.character(yy), , drop = FALSE]))
  m / m[, "2000"]
}

set_q <- function(p, q) {
  gp <- gear_params(p)
  gp$catchability <- unname(q[as.character(gp$species)])
  gear_params(p) <- gp
  p
}

# Project 2000-2020 with historical effort
run_history <- function(p, theta) {
  project(p, effort = effort_hist(theta),
          t_max = length(obs_yrs) - 1, t_save = 1, progress_bar = FALSE)
}

# ============================================================
# E. Calibration to fishers' CPUE (fishers mode, Appendix S1, Section S9)
#    Step 1: 2000 state  -> catch composition (calibrateBiomass, matchBiomasses)
#    Step 2: dynamics    -> catchability per group, 2000->2020 CPUE decline
#    Iterated because catchability changes the 2000 state. 2010 unused.
# ============================================================
# mizer 3.x removed matchYields()/calibrateYield(). Observed 2000 yield
# is converted to an implied biomass (Y_obs / F_model, via the model's
# own Y/B ratio) and matched with the supported functions.
match_2000 <- function(p, rounds = 4) {
  # Re-settling the steady state after matching shifts abundances again,
  # so match and re-settle until the 2000 yields hold.
  for (r in seq_len(rounds)) {
    Ymod <- getYield(p); Bmod <- getBiomass(p)
    species_params(p)$biomass_observed <- Bmod * species_params(p)$yield_observed / Ymod
    species_params(p)$biomass_cutoff   <- 0
    if (r == 1) p <- calibrateBiomass(p)   # overall scale
    p <- matchBiomasses(p)                  # each group
    p <- steady(p, progress_bar = FALSE)
  }
  p
}

calibrate <- function(p_basic, theta, phi = PHI, verbose = FALSE) {
  PHI <<- phi
  species_params(p_basic)$yield_observed <- land_obs[, "2000"] * 1e6  # g/yr
  q      <- setNames(rep(Q_NOMINAL, nsp), sp)
  gain   <- setNames(rep(1, nsp), sp)
  last_e <- setNames(rep(0, nsp), sp)
  out    <- NULL

  for (it in seq_len(MAX_ITER)) {
    p <- tryCatch(steady(set_q(p_basic, q), t_max = 150, progress_bar = FALSE),
                  error = function(e) NULL)
    if (is.null(p)) return(out)
    p   <- match_2000(p)
    sim <- run_history(p, theta)
    Y   <- getYield(sim)[as.character(obs_yrs), sp, drop = FALSE]
    cr  <- cpue_rel_mod(Y)
    e   <- log(pmax(cr[, "2020"], 1e-8)) - log(cpue_rel_obs[, "2020"])
    out <- list(params = p, q = q, theta = theta, phi = phi, Y = Y,
                SSB = getSSB(sim)[as.character(obs_yrs), sp, drop = FALSE],
                cpue_rel = cr, err20 = e, mode = "fishers",
                fit_rms = sqrt(sum(w_sp * e^2)), cpue_rms = sqrt(sum(w_sp * e^2)),
                iter = it)
    if (verbose) cat(sprintf("  iter %2d  weighted RMS log error = %.3f\n",
                             it, out$fit_rms))
    if (max(abs(e)) < 0.03) break
    flip <- it > 1 & sign(e) != sign(last_e)
    gain[flip] <- gain[flip] * 0.5
    q <- pmin(pmax(q * exp(pmax(pmin(gain * e, 0.7), -0.7)), Q_MIN), Q_MAX)
    last_e <- e
  }
  out$at_bound <- out$q <= Q_MIN * 1.01 | out$q >= Q_MAX * 0.99
  out
}

val_rms <- function(cal) {
  e10 <- log(cal$cpue_rel[, "2010"]) - log(cpue_rel_obs[, "2010"])
  sqrt(sum(w_sp * e10^2))
}

# ============================================================
# F. Assessment mode (main): fit published F and M in 2020
#    q (catchability)        -> F target  = (F/M) x M
#    background mortality    -> M target when the model's M is too low
#    availability to predators -> M target when the model's M is too high
#    abundance               -> 2000 landings, as in fishers mode
#    The fishers' CPUE decline is NOT fitted here; it becomes a test.
# ============================================================
load_assess_targets <- function() {
  a  <- read.csv(ASSESS_CSV, stringsAsFactors = FALSE)
  a  <- a[match(sp, a$species), ]
  FM <- ifelse(is.na(a$FM), median(a$FM, na.rm = TRUE), a$FM)
  M  <- ifelse(is.na(a$M), MK_PRIOR * lh$k_vb, a$M)
  list(FM = setNames(FM, sp), M = setNames(M, sp), F = setNames(FM * M, sp),
       FM_source = ifelse(is.na(a$FM), "imputed: median of other groups", a$FM_source),
       M_source  = ifelse(is.na(a$M), paste0("imputed: ", MK_PRIOR, " x K"), a$M_source))
}

# Biomass-weighted fishing, predation and background mortality over the
# exploited sizes (above knife-edge) in a given year
rates_at <- function(p, sim, yr) {
  yr <- as.character(yr)
  n  <- N(sim)[yr, , ]
  Fm <- getFMort(sim, time_range = as.numeric(yr), drop = TRUE)
  Pm <- getPredMort(sim, time_range = as.numeric(yr), drop = TRUE)
  Em <- getExtMort(p)
  gp <- gear_params(p)
  ke <- gp$knife_edge_size[match(sp, gp$species)]
  r  <- t(sapply(seq_len(nsp), function(i) {
    k <- w(p) >= ke[i]; b <- n[i, k] * w(p)[k]
    c(F = sum(Fm[i, k] * b), Mp = sum(Pm[i, k] * b), Me = sum(Em[i, k] * b)) / sum(b)
  }))
  rownames(r) <- sp
  cbind(r, M = r[, "Mp"] + r[, "Me"], FM = r[, "F"] / (r[, "Mp"] + r[, "Me"]))
}

calibrate_assess <- function(p_basic, theta, phi = PHI, verbose = FALSE) {
  PHI <<- phi
  tg <- load_assess_targets(); Ft <- tg$F; Mt <- tg$M
  species_params(p_basic)$yield_observed <- land_obs[, "2000"] * 1e6
  inter0 <- interaction_matrix(p_basic)
  em0 <- getExtMort(p_basic); z0 <- em0[, 1]
  build <- function(q, a, z) {
    p <- setInteraction(p_basic, sweep(inter0, 2, a, "*"))
    p <- setExtMort(p, ext_mort = sweep(em0, 1, z / z0, "*"))
    p <- steady(set_q(p, q), t_max = 150, progress_bar = FALSE)
    match_2000(p)
  }
  q <- pmin(pmax(Ft / 3, Q_MIN), Q_MAX); a <- setNames(rep(1, nsp), sp); z <- z0
  out <- NULL
  for (it in seq_len(MAX_ITER_A)) {
    p <- tryCatch(build(q, a, z), error = function(e) NULL)
    if (is.null(p)) return(out)
    sim <- run_history(p, theta)
    r   <- rates_at(p, sim, 2020)
    eF  <- log(r[, "F"] / Ft); eM <- log(r[, "M"] / Mt)
    Y   <- getYield(sim)[as.character(obs_yrs), sp, drop = FALSE]
    cr  <- cpue_rel_mod(Y)
    e20 <- log(pmax(cr[, "2020"], 1e-8)) - log(cpue_rel_obs[, "2020"])
    out <- list(params = p, q = q, avail = a, bg_mort = z, theta = theta, phi = phi,
                Y = Y, SSB = getSSB(sim)[as.character(obs_yrs), sp, drop = FALSE],
                cpue_rel = cr, err20 = e20, mode = "assessment",
                rates2020 = r, errF = eF, errM = eM,
                fit_rms = sqrt(mean(c(eF, eM)^2)),
                cpue_rms = sqrt(sum(w_sp * e20^2)), iter = it)
    if (verbose) cat(sprintf("  iter %2d  RMS log error: F %.3f, M %.3f\n", it,
                             sqrt(mean(eF^2)), sqrt(mean(eM^2))))
    if (sqrt(mean(eF^2)) < 0.03 && sqrt(mean(eM^2)) < 0.03) break
    q  <- pmin(pmax(q * exp(-pmax(pmin(0.8 * eF, 0.7), -0.7)), Q_MIN), Q_MAX)
    dM <- Mt - r[, "M"]; up <- dM > 0; dn <- !up
    # M too low: restore availability first, then add background mortality
    ia <- up & a < 1
    a[ia] <- pmin(1, a[ia] * pmin(1.5, (r[ia, "Mp"] + 0.7 * dM[ia]) / pmax(r[ia, "Mp"], 1e-3)))
    iz <- up & a >= 1
    z[iz] <- z[iz] + 0.7 * dM[iz]
    # M too high: remove added background mortality first, then cut availability
    cut_z <- pmin(pmax(0, z - z0), -0.7 * dM)
    z[dn] <- z[dn] - cut_z[dn]
    rest  <- pmax(0, -0.7 * dM - cut_z)
    a[dn] <- a[dn] * pmax(0.3, (r[dn, "Mp"] - rest[dn]) / pmax(r[dn, "Mp"], 1e-3))
  }
  out$at_bound <- out$q <= Q_MIN * 1.01 | out$q >= Q_MAX * 0.99
  out
}

# One entry point for either mode
calibrate_mode <- function(p_basic, mode, theta, phi = PHI, verbose = FALSE) {
  switch(mode,
         fishers    = calibrate(p_basic, theta, phi = phi, verbose = verbose),
         assessment = calibrate_assess(p_basic, theta, phi = phi, verbose = verbose),
         stop("unknown calibration mode: ", mode))
}
mode_tol <- function(mode) if (mode == "assessment") FIT_TOL_A else FIT_TOL
stage_file <- function(stage, mode, ext = "rds")
  file.path(OUT_DIR, sprintf("%s_%s.%s", stage, mode, ext))


# ============================================================
# G. Scenario projections 2020-2050 (stage 4 and 06_sensitivity.R)
#    Each model runs 2000-2020 with historical effort, then each
#    scenario continues from that model's own 2020 state. Results
#    are relative to 2020. Engine power is held at its 2020 level.
# ============================================================
BAU_GROWTH  <- 0.5    # BAU boats grow at this fraction of the 2010-2020 rate
REDUCE_RATE <- 0.03   # "reduce": boats fall 3% per year
MESH_FRAC   <- 1.0    # larger mesh: first capture at MESH_FRAC x w_mat
fut_yrs     <- 2020:2050

read_scenarios <- function() {
  scen <- read.csv(SCEN_CSV, stringsAsFactors = FALSE, strip.white = TRUE)
  need <- c("name", "effort", "season_ref", "season_all", "season_hilsa", "mesh")
  if (!all(need %in% names(scen)))
    stop("scenarios.csv needs columns: ", paste(need, collapse = ", "))
  scen
}

boats_path <- function(type) {
  dt    <- fut_yrs - 2020
  slope <- (log(boats_shape[["2020"]]) - log(boats_shape[["2010"]])) / 10
  b20   <- boats_obs[["2020"]]
  switch(type,
    bau    = b20 * exp(BAU_GROWTH * slope * dt),
    stable = rep(b20, length(dt)),
    reduce = b20 * exp(-REDUCE_RATE * dt),
    stop("unknown effort type: ", type))
}

run_scenarios <- function(m, scen) {
  theta <- m$theta
  PHI <<- if (!is.null(m$pert$phi)) m$pert$phi else 0.5
  p20 <- setInitialValues(m$params, run_history(m$params, theta))
  bind_rows(lapply(seq_len(nrow(scen)), function(k) {
    s  <- scen[k, ]
    pp <- p20
    if (as.logical(s$mesh)) {
      gp <- gear_params(pp)
      wm <- setNames(species_params(pp)$w_mat, species_params(pp)$species)
      gp$knife_edge_size <- MESH_FRAC * wm[as.character(gp$species)]
      gear_params(pp) <- gp
    }
    sh <- if (s$season_ref == 2000) 1 else season_h_obs[["2020"]]
    sm <- if (s$season_ref == 2000) 1 else season_m_obs[["2020"]]
    boats <- boats_path(s$effort)
    eff <- effort_array(boats, sh * s$season_all * s$season_hilsa,
                        sm * s$season_all, theta, fut_yrs,
                        hp = rep(hp_obs[["2020"]], length(fut_yrs)))
    eff[, "hilsa"] <- eff[, "hilsa"] * hilsa_mult(theta)[["2020"]]  # hilsa gear follows the scenario, scaled by its 2020 factor
    sim <- project(pp, effort = eff, t_max = length(fut_yrs) - 1, t_save = 1,
                   progress_bar = FALSE)
    B <- getBiomass(sim); Y <- getYield(sim); S <- getSSB(sim)
    B <- cbind(B, Community = rowSums(B))
    Y <- cbind(Y, Community = rowSums(Y))
    S <- cbind(S, Community = rowSums(S))
    C <- Y / boats                                     # catch per boat
    rel <- function(M) as.vector(sweep(M, 2, M[1, ], "/"))
    data.frame(member = m$i, Scenario = s$name, Year = fut_yrs,
               Species = rep(colnames(B), each = nrow(B)),
               Biomass = rel(B), SSB = rel(S), Yield = rel(Y), CPUE = rel(C))
  }))
}
