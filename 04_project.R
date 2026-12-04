# ============================================================
# 04_project.R: stage 4, scenario projections 2020-2050.
#
# Runs every accepted model from stage 3 under the seven fishing and
# closure scenarios in data/scenarios.csv (run_scenarios() in 00_setup.R).
# Results are relative to 2020 within each model.
# Output: output/stage4_projections.csv   (median and 5-95% by year)
#         output/stage4_2035_table.csv    (main horizon)
#         output/stage4_2050_table.csv
#         output/stage4_projections_<mode>.pdf
#         output/stage4_mode_comparison.pdf (only if two modes are run)
# ============================================================

source("00_setup.R")

scen <- read_scenarios()
cat("===== Scenarios =====\n"); print(scen, row.names = FALSE)

ens_by_mode <- lapply(setNames(MODES, MODES), function(m) readRDS(stage_file("stage3_ensemble", m)))
empty <- names(ens_by_mode)[sapply(ens_by_mode, length) == 0]
if (length(empty)) warning("Skipping mode(s) with no accepted models: ", paste(empty, collapse = ", "))
ens_by_mode <- ens_by_mode[sapply(ens_by_mode, length) > 0]
if (!length(ens_by_mode)) stop("No accepted models in any mode. Nothing to project.")
MODES <- names(ens_by_mode)
for (m in MODES) cat("\n", m, "mode:", length(ens_by_mode[[m]]), "accepted models x", nrow(scen), "scenarios")
cat("\n")

proj <- bind_rows(lapply(MODES, function(mode) {
  ens <- ens_by_mode[[mode]]
  bind_rows(lapply(seq_along(ens), function(k) {
    cat(sprintf("  %s model %d of %d\n", mode, k, length(ens)))
    tryCatch(mutate(run_scenarios(ens[[k]], scen), Mode = mode), error = function(e) {
      message(mode, " model ", ens[[k]]$i, " failed: ", conditionMessage(e)); NULL })
  }))
}))

proj_sum <- proj %>%
  pivot_longer(c(Biomass, SSB, Yield, CPUE), names_to = "Indicator") %>%
  group_by(Mode, Scenario, Species, Year, Indicator) %>%
  summarise(median = median(value), lo5 = quantile(value, 0.05),
            hi95 = quantile(value, 0.95), n_models = n(), .groups = "drop") %>%
  mutate(Scenario = factor(Scenario, levels = scen$name))
write.csv(proj_sum, file.path(OUT_DIR, "stage4_projections.csv"), row.names = FALSE)

REPORT_YEARS <- c(2035, 2050)   # 2035 = main horizon; 2050 = Appendix S1
for (yr in REPORT_YEARS) {
  tyr <- proj_sum %>% filter(Year == yr) %>%
    mutate(value = sprintf("%.2f [%.2f-%.2f]", median, lo5, hi95)) %>%
    select(Mode, Indicator, Species, Scenario, value) %>%
    pivot_wider(names_from = Scenario, values_from = value) %>%
    arrange(Indicator, Species, Mode)
  write.csv(tyr, file.path(OUT_DIR, sprintf("stage4_%d_table.csv", yr)), row.names = FALSE)
  cat(sprintf("\n===== %d biomass relative to 2020: median [5-95%%] =====\n", yr))
  print(as.data.frame(filter(tyr, Indicator == "Biomass")), row.names = FALSE)
}

plot_ind <- function(d, ind, n_models) {
  ggplot(filter(d, Indicator == ind), aes(Year, median, colour = Scenario, fill = Scenario)) +
    geom_hline(yintercept = 1, linetype = "dotted") +
    geom_ribbon(aes(ymin = lo5, ymax = hi95), alpha = 0.12, colour = NA) +
    geom_line(linewidth = 0.9) +
    facet_wrap(~Species, scales = "free_y") +
    labs(title = paste(ind, "2020-2050 relative to 2020"), y = paste(ind, "/ 2020"),
         caption = sprintf("Line = median, band = 5-95%% of %d models", n_models)) +
    theme_bw() + theme(legend.position = "bottom")
}
for (mode in MODES) {
  d <- filter(proj_sum, Mode == mode)
  pdf(stage_file("stage4_projections", mode, "pdf"), width = 13, height = 9)
  for (ind in c("Biomass", "SSB", "Yield", "CPUE"))
    print(plot_ind(d, ind, length(ens_by_mode[[mode]])) + labs(subtitle = paste(mode, "mode")))
  dev.off()
}

# ---------- only when two calibration modes are run ----------
if (length(MODES) > 1) {
  key <- intersect(c("Business-as-usual", "Stable effort", "Effort reduction", "Larger mesh"), scen$name)
  pdf(file.path(OUT_DIR, "stage4_mode_comparison.pdf"), width = 13, height = 9)
  for (ind in c("Biomass", "Yield")) {
    print(ggplot(filter(proj_sum, Indicator == ind, Scenario %in% key),
                 aes(Year, median, colour = Scenario, linetype = Mode)) +
            geom_hline(yintercept = 1, linetype = "dotted") +
            geom_line(linewidth = 0.8) +
            facet_wrap(~Species, scales = "free_y") +
            labs(title = paste(ind, "2020-2050: fishers-anchored vs assessment-anchored"),
                 y = paste(ind, "/ 2020")) +
            theme_bw() + theme(legend.position = "bottom"))
  }
  dev.off()
}
cat("\nDone. Go to 05_paper_outputs.R\n")
