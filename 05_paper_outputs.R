# ============================================================
# 05_paper_outputs.R: stage 5, manuscript tables and figures.
#
# Reads the results of stages 2-4 (assessment mode, the main model)
# and writes the manuscript tables (CSV) and figures (PNG, 300 dpi)
# to output/paper/. File names match the manuscript numbering.
#
#   Table1_parameters.csv          biology and mortality targets (copy of input)
#   Table2_scenarios.csv           scenario definitions (copy of scenarios.csv)
#   Table3_calibration.csv         F/M and M fit, F 2000 and 2020, landings
#   Table4_validation.csv          fishers' CPUE 2010/2020 (not fitted), FRSS
#   Table5_community_2035.csv      community biomass, yield, CPUE in 2035
#   TableS5_biomass_2035.csv       biomass by group and scenario, 2035
#   TableS6_yield_2035.csv         yield by group and scenario, 2035
#   TableS7_biomass_2050.csv       biomass by group and scenario, 2050
#   TableS8_community_2050.csv     community biomass, yield, CPUE in 2050
#   TableS9_F_by_year.csv          model F per group, 2000-2020
#   Fig1_effort_drivers.png        effort components from the FGD data
#   Fig2_hilsa_F.png               published hilsa F, trend, model F
#   Fig3_cpue_validation.png       fishers' CPUE vs the ensemble
#   Fig4_biomass_fishery.png       biomass 2020-2050, effort and mesh scenarios
#   Fig5_heatmap_2035.png          biomass 2035/2020, all scenarios
#   FigS1_biomass_closures.png     biomass 2020-2050, closure scenarios
#   FigS2_heatmap_2050.png         biomass 2050/2020
#   FigS3_heatmap_yield_2035.png   yield 2035/2020
#   FigS4_calibration_fit.png      model vs target F/M, M and 2000 landings
#   FigS5_calibrated_model.png     mizer plot(sim) of the calibrated model, 2000-2020
#
# Runtime: under 1 minute.
# ============================================================

source("00_setup.R")

PAPER_MODE <- Sys.getenv("PAPER_MODE", "assessment")
MAIN_YEAR  <- 2035
SUPP_YEAR  <- 2050
PAP <- file.path(OUT_DIR, "paper"); dir.create(PAP, showWarnings = FALSE)

need <- c(stage_file("stage2_calibrated", PAPER_MODE),
          stage_file("stage3_ensemble", PAPER_MODE),
          file.path(OUT_DIR, "stage4_projections.csv"))
miss <- need[!file.exists(need)]
if (length(miss)) stop("Run stages 2-4 first. Missing: ", paste(miss, collapse = ", "))

cal  <- readRDS(stage_file("stage2_calibrated", PAPER_MODE))
ens  <- readRDS(stage_file("stage3_ensemble", PAPER_MODE))
proj <- read.csv(file.path(OUT_DIR, "stage4_projections.csv"), stringsAsFactors = FALSE)
proj <- proj[proj$Mode == PAPER_MODE, ]
scen <- read_scenarios()
tg   <- load_assess_targets()
n_ens <- length(ens)
if (n_ens == 0) stop("No accepted models in ", PAPER_MODE, " mode.")
cat(sprintf("Paper outputs for %s mode, %d accepted models\n", PAPER_MODE, n_ens))

lab_sp <- setNames(gsub("_", " ", sp), sp)
lab_sp["Mackerels_tunas"] <- "Mackerels & tunas"
lab_sp["Drums_croakers"]  <- "Drums & croakers"
lab_all <- c(lab_sp, Community = "All groups")
fmt_ci <- function(m, lo, hi, d = 2) sprintf(paste0("%.", d, "f [%.", d, "f-%.", d, "f]"), m, lo, hi)

# ---------------- style (light surface, fixed hue order) ----------------
PAL  <- c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#4a3aa7", "#e34948")
INK  <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#898781"
GRID <- "#e1e0d9"; AXIS <- "#c3c2b7"; SURF <- "#fcfcfb"; MID <- "#f0efec"
theme_paper <- function(base = 9) {
  theme_minimal(base_size = base) %+replace% theme(
    plot.background  = element_rect(fill = SURF, colour = NA),
    panel.background = element_rect(fill = SURF, colour = NA),
    panel.grid.major = element_line(colour = GRID, linewidth = 0.25),
    panel.grid.minor = element_blank(),
    axis.line.x      = element_line(colour = AXIS, linewidth = 0.3),
    axis.text        = element_text(colour = INK2, size = base - 1),
    axis.title       = element_text(colour = INK2),
    strip.text       = element_text(colour = INK, face = "bold", hjust = 0,
                                    margin = margin(2, 0, 2, 0)),
    plot.title       = element_text(colour = INK, face = "bold", hjust = 0,
                                    margin = margin(0, 0, 4, 0)),
    plot.caption     = element_text(colour = MUTED, hjust = 0, size = base - 2),
    legend.position  = "bottom", legend.title = element_blank(),
    legend.text      = element_text(colour = INK2, size = base - 1),
    legend.key.size  = unit(10, "pt"),
    plot.margin      = margin(6, 12, 6, 6),
    panel.spacing    = unit(8, "pt"))
}
save_fig <- function(g, f, w, h) {
  ggsave(file.path(PAP, f), g, width = w, height = h, units = "mm", dpi = 300, bg = SURF)
  cat("  wrote", f, "\n")
}

# ============================================================
# Model F and M by year, baseline model (Table 3, Table S9, Fig 2)
# ============================================================
PHI <- if (!is.null(cal$phi)) cal$phi else PHI
sim0 <- run_history(cal$params, cal$theta)
F_yr <- sapply(obs_yrs, function(y) rates_at(cal$params, sim0, y)[, "F"])
colnames(F_yr) <- obs_yrs
B0 <- getBiomass(sim0)

# ============================================================
# Tables
# ============================================================
invisible(file.copy(file.path(DATA_DIR, "Table1_parameters.csv"), file.path(PAP, "Table1_parameters.csv"), overwrite = TRUE))
write.csv(scen, file.path(PAP, "Table2_scenarios.csv"), row.names = FALSE)

r20 <- cal$rates2020; r00 <- cal$rates2000
t2 <- data.frame(
  Group            = lab_sp[sp],
  FM_target        = round(tg$FM, 2),
  FM_target_source = tg$FM_source,
  FM_model_2020    = round(r20[, "FM"], 2),
  M_target         = round(tg$M, 2),
  M_target_source  = tg$M_source,
  M_model_2020     = round(r20[, "M"], 2),
  M_predation      = round(r20[, "Mp"], 2),
  M_background     = round(r20[, "Me"], 2),
  F_model_2000     = round(r00[, "F"], 2),
  F_model_2020     = round(r20[, "F"], 2),
  Landings2000_obs_t = round(land_obs[, "2000"]),
  Landings2000_mod_t = round(cal$Y["2000", sp] / 1e6),
  B2020_over_B2000 = round(B0["2020", sp] / B0["2000", sp], 2),
  catchability     = signif(cal$q, 3),
  row.names = NULL)
if (!is.null(cal$avail)) t2$availability <- round(cal$avail, 2)
write.csv(t2, file.path(PAP, "Table3_calibration.csv"), row.names = FALSE)
cat(sprintf("\nTable 3: RMS log error on F %.3f, on M %.3f\n",
            sqrt(mean(log(r20[, "F"] / tg$F)^2)), sqrt(mean(log(r20[, "M"] / tg$M)^2))))

# Ensemble CPUE (relative to 2000, FGD windows) for Table 3 and Fig 3
ens_cp <- simplify2array(lapply(ens, function(m) m$cpue_rel))    # sp x year x member
q3 <- function(yr, f) apply(ens_cp[, yr, , drop = FALSE], 1, f)
t3 <- data.frame(
  Group        = lab_sp[sp],
  Stations2020 = stations[, "2020"],
  CPUE2010_obs = round(cpue_rel_obs[, "2010"], 2),
  CPUE2010_model = fmt_ci(q3("2010", median), q3("2010", function(x) quantile(x, .05)),
                          q3("2010", function(x) quantile(x, .95))),
  CPUE2020_obs = round(cpue_rel_obs[, "2020"], 2),
  CPUE2020_model = fmt_ci(q3("2020", median), q3("2020", function(x) quantile(x, .05)),
                          q3("2020", function(x) quantile(x, .95))),
  row.names = NULL)
t3$obs2020_inside_range <- cpue_rel_obs[, "2020"] >= q3("2020", function(x) quantile(x, .05)) &
                           cpue_rel_obs[, "2020"] <= q3("2020", function(x) quantile(x, .95))
t3$same_direction_2020 <- sign(log(cpue_rel_obs[, "2020"])) == sign(log(q3("2020", median)))
ff <- stage_file("stage3_frss", PAPER_MODE, "csv")
if (file.exists(ff)) {
  fr <- read.csv(ff, stringsAsFactors = FALSE)
  t3$FRSS_national_change_pct <- fr$FRSS_national_pct[match(sp, fr$species)]
  t3$Model_change_pct         <- fr$Model_nearshore_pct[match(sp, fr$species)]
}
write.csv(t3, file.path(PAP, "Table4_validation.csv"), row.names = FALSE)
wrms <- function(yr) sqrt(sum(w_sp * (log(q3(yr, median)) - log(cpue_rel_obs[, yr]))^2))
cat(sprintf("Table 4: ensemble-median CPUE error (weighted RMS log): 2010 %.3f, 2020 %.3f\n",
            wrms("2010"), wrms("2020")))
cat(sprintf("         2020 direction matches fishers for %d of %d groups\n",
            sum(t3$same_direction_2020), nsp))

group_table <- function(yr, ind) {
  d <- proj[proj$Year == yr & proj$Indicator == ind, ]
  d$value <- fmt_ci(d$median, d$lo5, d$hi95)
  d$Group <- lab_all[d$Species]
  w <- pivot_wider(d[, c("Group", "Scenario", "value")],
                   names_from = Scenario, values_from = value)
  w <- w[, c("Group", intersect(scen$name, names(w)))]
  w[order(match(w$Group, lab_all)), ]
}
community_table <- function(yr) {
  d <- proj[proj$Year == yr & proj$Species == "Community", ]
  d$value <- fmt_ci(d$median, d$lo5, d$hi95)
  w <- pivot_wider(d[, c("Scenario", "Indicator", "value")],
                   names_from = Indicator, values_from = value)
  w <- w[match(scen$name, w$Scenario), c("Scenario", "Biomass", "Yield", "CPUE")]
  w
}
write.csv(community_table(MAIN_YEAR), file.path(PAP, "Table5_community_2035.csv"), row.names = FALSE)
write.csv(group_table(MAIN_YEAR, "Biomass"), file.path(PAP, "TableS5_biomass_2035.csv"), row.names = FALSE)
write.csv(group_table(MAIN_YEAR, "Yield"),   file.path(PAP, "TableS6_yield_2035.csv"), row.names = FALSE)
write.csv(group_table(SUPP_YEAR, "Biomass"), file.path(PAP, "TableS7_biomass_2050.csv"), row.names = FALSE)
write.csv(community_table(SUPP_YEAR), file.path(PAP, "TableS8_community_2050.csv"), row.names = FALSE)
write.csv(data.frame(Group = lab_sp[sp], round(F_yr, 3), check.names = FALSE, row.names = NULL),
          file.path(PAP, "TableS9_F_by_year.csv"), row.names = FALSE)
cat("Tables written to", PAP, "\n\nFigures:\n")

# ============================================================
# Fig 1. Effort drivers from the fishers' data
# ============================================================
eh <- effort_hist(cal$theta)
d1 <- bind_rows(
  data.frame(Panel = "a. Fleet components", Year = obs_yrs, Series = "Boats", value = boats_obs),
  data.frame(Panel = "a. Fleet components", Year = obs_yrs, Series = "Engine power per boat", value = hp_obs),
  data.frame(Panel = "a. Fleet components", Year = obs_yrs, Series = "Season, hilsa", value = season_h_obs),
  data.frame(Panel = "a. Fleet components", Year = obs_yrs, Series = "Season, other groups", value = season_m_obs),
  data.frame(Panel = "b. Gear effort in the model", Year = obs_yrs, Series = "Mixed gear", value = eh[, "mixed"]),
  data.frame(Panel = "b. Gear effort in the model", Year = obs_yrs, Series = "Hilsa gear", value = eh[, "hilsa"]))
lev1 <- c("Boats", "Engine power per boat", "Season, hilsa", "Season, other groups", "Mixed gear", "Hilsa gear")
d1$Series <- factor(d1$Series, lev1)
col1 <- setNames(PAL[c(1, 2, 3, 4, 7, 8)], lev1)
lab1 <- d1[d1$Year == 2020, ]
# the two season lines nearly coincide: stack their labels
lab1$value <- lab1$value +
  ifelse(lab1$Series == "Season, hilsa", -0.12, ifelse(lab1$Series == "Season, other groups", 0.12, 0))
g1 <- ggplot(d1, aes(Year, value, colour = Series)) +
  geom_hline(yintercept = 1, colour = AXIS, linewidth = 0.3) +
  geom_line(linewidth = 0.7) +
  geom_point(data = d1[d1$Year %in% anchor_years, ], size = 1.6) +
  geom_text(data = lab1, aes(label = Series), hjust = 0, nudge_x = 0.5,
            size = 2.5, colour = INK2, show.legend = FALSE) +
  facet_wrap(~Panel, nrow = 1) +
  scale_colour_manual(values = col1) +
  scale_x_continuous(breaks = c(2000, 2005, 2010, 2015, 2020), limits = c(2000, 2029)) +
  labs(y = "Relative to 2000", x = NULL) +
  theme_paper() + guides(colour = guide_legend(nrow = 2))
save_fig(g1, "Fig1_effort_drivers.png", 180, 95)

# ============================================================
# Fig 2. Hilsa F: published estimates, fitted trend, model
# ============================================================
if (file.exists(HILSA_F_CSV)) {
  hf_all <- read.csv(HILSA_F_CSV)
  hf_all$Used <- ifelse(hf_all$Year >= HILSA_F_FROM, "Published F (used in trend)",
                        "Published F (before trend window)")
  d2 <- data.frame(Year = obs_yrs, Model = F_yr["Hilsa", ])
  if (exists("fitF")) d2$Trend <- exp(predict(fitF, data.frame(Year = obs_yrs)))
  d2l <- pivot_longer(d2, -Year, names_to = "Series", values_to = "F")
  d2l$Series <- recode(d2l$Series, Model = "Model F (exploited sizes)",
                       Trend = "Log-linear trend of published F")
  g2 <- ggplot() +
    geom_line(data = d2l, aes(Year, F, colour = Series, linetype = Series), linewidth = 0.7) +
    geom_point(data = hf_all, aes(Year, F, shape = Used), colour = INK, size = 2) +
    scale_colour_manual(values = c("Model F (exploited sizes)" = PAL[1],
                                   "Log-linear trend of published F" = PAL[2])) +
    scale_linetype_manual(values = c("Model F (exploited sizes)" = "solid",
                                     "Log-linear trend of published F" = "dashed")) +
    scale_shape_manual(values = c("Published F (used in trend)" = 16,
                                  "Published F (before trend window)" = 1)) +
    scale_x_continuous(breaks = seq(1990, 2020, 5)) +
    expand_limits(y = 0) +
    labs(x = NULL, y = expression(paste("Fishing mortality, ", yr^{-1}))) +
    theme_paper() + theme(legend.box = "vertical", legend.spacing.y = unit(0, "pt")) +
    guides(colour = guide_legend(order = 1), linetype = guide_legend(order = 1),
           shape = guide_legend(order = 2))
  save_fig(g2, "Fig2_hilsa_F.png", 140, 115)
}

# ============================================================
# Fig 3. Fishers' CPUE vs accepted ensemble (not fitted in assessment mode)
# ============================================================
cp_all <- bind_rows(lapply(ens, function(m) {
  cp <- m$Y / boats_obs; cp <- sweep(cp, 2, cp["2000", ], "/")
  data.frame(member = m$i, Year = obs_yrs, Species = rep(sp, each = length(obs_yrs)),
             CPUE = as.vector(cp))
}))
d3 <- cp_all %>% group_by(Species, Year) %>%
  summarise(med = median(CPUE), lo = quantile(CPUE, .05), hi = quantile(CPUE, .95), .groups = "drop")
use3 <- if (PAPER_MODE == "fishers") c("2000 (reference)", "2010 (held out)", "2020 (fitted)") else
          c("2000 (reference)", "2010 (not fitted)", "2020 (not fitted)")
p3 <- data.frame(Species = rep(sp, 3), Year = rep(anchor_years, each = nsp),
                 CPUE = as.vector(cpue_rel_obs), Use = factor(rep(use3, each = nsp), use3))
d3$Group <- factor(lab_sp[d3$Species], lab_sp); p3$Group <- factor(lab_sp[p3$Species], lab_sp)
g3 <- ggplot(d3, aes(Year)) +
  geom_hline(yintercept = 1, colour = AXIS, linewidth = 0.3) +
  geom_ribbon(aes(ymin = lo, ymax = hi, fill = "Model, 5-95% of accepted models")) +
  geom_line(aes(y = med, colour = "Model, median"), linewidth = 0.7) +
  geom_point(data = p3, aes(y = CPUE, shape = Use), colour = INK, size = 1.8) +
  facet_wrap(~Group, scales = "free_y", ncol = 4) +
  scale_fill_manual(values = c("Model, 5-95% of accepted models" = "#cde2fb")) +
  scale_colour_manual(values = c("Model, median" = PAL[1])) +
  scale_shape_manual(values = c(1, 17, 16)) +
  scale_x_continuous(breaks = c(2000, 2010, 2020)) +
  expand_limits(y = 0) +
  labs(x = NULL, y = "CPUE per boat relative to 2000") +
  theme_paper() + theme(legend.box = "vertical", legend.spacing.y = unit(0, "pt")) +
  guides(shape = guide_legend(order = 1), colour = guide_legend(order = 2), fill = guide_legend(order = 3))
save_fig(g3, "Fig3_cpue_validation.png", 180, 190)

# ============================================================
# Figs 4 and S1. Biomass 2020-2050 by scenario group
# ============================================================
REF <- "Stable effort"
plot_proj <- function(scn, file, ind = "Biomass") {
  scn <- intersect(scn, scen$name)
  d <- proj[proj$Indicator == ind & proj$Scenario %in% c(REF, scn), ]
  d$Scenario <- factor(d$Scenario, c(REF, scn))
  d$Group <- factor(lab_all[d$Species], lab_all)
  cols <- setNames(c(INK2, PAL[seq_along(scn)]), c(REF, scn))
  ltys <- setNames(c("dashed", rep("solid", length(scn))), c(REF, scn))
  g <- ggplot(d, aes(Year, median, colour = Scenario, linetype = Scenario)) +
    geom_hline(yintercept = 1, colour = AXIS, linewidth = 0.3) +
    geom_vline(xintercept = MAIN_YEAR, colour = MUTED, linewidth = 0.3, linetype = "dotted") +
    geom_ribbon(data = d[d$Scenario != REF, ], inherit.aes = FALSE,
                aes(Year, ymin = lo5, ymax = hi95, fill = Scenario),
                alpha = 0.12, colour = NA, show.legend = FALSE) +
    geom_line(linewidth = 0.6) +
    facet_wrap(~Group, scales = "free_y", ncol = 4) +
    scale_colour_manual(values = cols, breaks = names(cols)) +
    scale_fill_manual(values = cols, breaks = names(cols)) +
    scale_linetype_manual(values = ltys, breaks = names(cols)) +
    scale_x_continuous(breaks = c(2020, 2035, 2050)) +
    expand_limits(y = 0) +
    labs(x = NULL, y = paste(ind, "relative to 2020")) +
    theme_paper()
  save_fig(g, file, 180, 200)
}
plot_proj(c("Business-as-usual", "Effort reduction", "Larger mesh"), "Fig4_biomass_fishery.png")
plot_proj(c("Longer closures", "Extended hilsa ban", "No bans (2000 season)"), "FigS1_biomass_closures.png")

# ============================================================
# Figs 5, S2, S3. Heatmaps of ratio to 2020, all scenarios
# ============================================================
heat <- function(yr, ind, file) {
  d <- proj[proj$Year == yr & proj$Indicator == ind, ]
  d$Group    <- factor(lab_all[d$Species], rev(lab_all))
  d$Scenario <- factor(d$Scenario, scen$name)
  d$l2  <- pmax(pmin(log2(d$median), 1.5), -1.5)
  d$txt <- ifelse(abs(d$l2) > 1, "#ffffff", INK)
  d$lab <- ifelse(d$median < 0.01, "<0.01", sprintf("%.2f", d$median))
  g <- ggplot(d, aes(Scenario, Group, fill = l2)) +
    geom_tile(colour = SURF, linewidth = 0.8) +
    geom_text(aes(label = lab, colour = txt), size = 2.4) +
    scale_colour_identity() +
    scale_fill_gradient2(low = "#b3261e", mid = MID, high = "#0d5bb5", midpoint = 0,
                         limits = c(-1.5, 1.5), breaks = log2(c(0.35, 0.5, 0.71, 1, 1.41, 2, 2.83)),
                         labels = c("0.35", "0.5", "0.71", "1", "1.41", "2", "2.83"),
                         name = paste(ind, yr, "/ 2020")) +
    scale_x_discrete(position = "top", labels = function(x) gsub(" \\(", "\n(", x)) +
    labs(x = NULL, y = NULL) +
    theme_paper() +
    theme(panel.grid.major = element_blank(), axis.line.x = element_blank(),
          axis.text.x.top = element_text(angle = 35, hjust = 0, vjust = 0, colour = INK2),
          plot.margin = margin(6, 40, 6, 6),
          legend.title = element_text(colour = INK2, size = 8),
          legend.key.width = unit(14, "mm"), legend.key.height = unit(3, "mm"))
  save_fig(g, file, 180, 130)
}
heat(MAIN_YEAR, "Biomass", sprintf("Fig5_heatmap_%d.png", MAIN_YEAR))
heat(SUPP_YEAR, "Biomass", sprintf("FigS2_heatmap_%d.png", SUPP_YEAR))
heat(MAIN_YEAR, "Yield",   sprintf("FigS3_heatmap_yield_%d.png", MAIN_YEAR))


# ============================================================
# Fig S4. Calibration fit: model vs target F/M, M, and 2000 landings
# ============================================================
fit_df <- bind_rows(
  data.frame(Panel = "a. F/M in 2020", Group = lab_sp[sp], target = tg$FM, model = r20[, "FM"]),
  data.frame(Panel = "b. M in 2020 (per year)", Group = lab_sp[sp], target = tg$M, model = r20[, "M"]),
  data.frame(Panel = "c. Landings in 2000 (log10 t)", Group = lab_sp[sp],
             target = log10(land_obs[, "2000"]), model = log10(cal$Y["2000", sp] / 1e6)))
fit_df$Panel <- factor(fit_df$Panel, unique(fit_df$Panel))
lab_layer <- if (requireNamespace("ggrepel", quietly = TRUE)) {
  ggrepel::geom_text_repel(aes(label = Group), size = 2.2, colour = INK2, min.segment.length = 0.2,
                           segment.colour = AXIS, segment.size = 0.2, max.overlaps = Inf, seed = 1)
} else geom_text(aes(label = Group), size = 2.2, colour = INK2, hjust = -0.12, check_overlap = TRUE)
gS4 <- ggplot(fit_df, aes(target, model)) +
  geom_abline(slope = 1, intercept = 0, colour = AXIS, linewidth = 0.4) +
  geom_point(colour = PAL[1], size = 1.8) +
  lab_layer +
  facet_wrap(~Panel, scales = "free", nrow = 1) +
  labs(x = "Target (published assessment, or FGD landings)", y = "Calibrated model") +
  theme_paper()
save_fig(gS4, "FigS4_calibration_fit.png", 190, 85)

# ============================================================
# Fig S5. Standard mizer diagnostic plot of the calibrated model
# ============================================================
png(file.path(PAP, "FigS5_calibrated_model.png"), width = 2400, height = 1800, res = 220)
plot(sim0)
invisible(dev.off())
cat("  wrote FigS5_calibrated_model.png\n")

cat("\nDone. Tables and figures are in", PAP, "\n")
