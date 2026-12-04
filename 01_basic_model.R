# ============================================================
# 01_basic_model.R: stage 1, basic model from life-history data.
#
# Uses only data/species_lifehistory.csv (no catch, CPUE or effort) and
# applies the four ecological checks to every group.
# Output: output/stage1_basic_model.rds, stage1_checks.csv,
#         stage1_diagnostics.pdf
# ============================================================

source("00_setup.R")

cat("\n===== Building basic model:", nsp, "groups =====\n")
print(lh[, c("species", "rep_species", "w_inf", "w_mat", "k_vb",
             "beta", "guild", "habitat")], row.names = FALSE)

basic <- build_basic()
chk   <- check_model(basic)

cat("\n===== Ecological checks =====\n")
print(chk$table, row.names = FALSE)
write.csv(chk$table, file.path(OUT_DIR, "stage1_checks.csv"), row.names = FALSE)

# ---------- why did groups fail? ----------
failed <- chk$table$species[!chk$table$ok]
if (length(failed)) {
  cat("\n===== Mortality and growth below maturity for failing groups =====\n")
  for (s in failed) print(mortality_breakdown(basic, s), row.names = FALSE)
  cat("\nRead the table:\n",
      " predation >> fishing and background : eaten too heavily when small.\n",
      "   Check beta of the large planktivores (filter feeders need 1e4-1e5).\n",
      " growth very low                      : not enough food of the right size.\n",
      " fishing large at small sizes         : sel_frac too low for this group.\n")
}

cat("\nNotes:\n",
    " feeding_at_mat near 0.6 for all groups is expected: mizer tunes search\n",
    "   rates so feeding starts at f0 = 0.6. It only flags extremes.\n",
    " erepro near 0 is legal, but means recruitment barely limits the group.\n")

# ---------- diagnostic plots ----------
pdf(file.path(OUT_DIR, "stage1_diagnostics.pdf"), width = 11, height = 8)
print(plotSpectra(basic, power = 2, total = TRUE, resource = TRUE) +
        labs(title = "Basic model: biomass size spectra at steady state"))
print(plotGrowthCurves(basic, species_panel = TRUE) +
        labs(title = "Basic model: growth curves"))
print(plotFeedingLevel(basic) + labs(title = "Basic model: feeding level"))
print(plotPredMort(basic) + labs(title = "Basic model: predation mortality"))
for (s in sp) print(plotDiet(basic, species = s) + labs(title = paste("Diet:", s)))
dev.off()

saveRDS(basic, file.path(OUT_DIR, "stage1_basic_model.rds"))
if (chk$pass) {
  cat("\nALL CHECKS PASSED. Go to 02_calibrate.R\n")
} else {
  cat("\nFAILED:", failed, "\nFix species_lifehistory.csv and rerun this stage.\n")
}
