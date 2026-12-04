# ============================================================
# run_all.R: reproduces every table and figure in the paper.
#
# Open the repository folder as the working directory (for example,
# open bob-ssf-mizer.Rproj in RStudio, or setwd() to this folder),
# then run one stage at a time and check its output before the next.
# Total time: about 2-3 hours with 200 parameter sets.
# ============================================================

# install.packages(c("mizer", "dplyr", "tidyr", "ggplot2", "ggrepel"))
packageVersion("mizer")   # the paper used mizer 2.5.4

if (!file.exists(file.path("data", "fishers_fgd.csv")) || !file.exists("CITATION.cff"))
  stop("Working directory is not the repository folder. Open bob-ssf-mizer.Rproj, ",
       "or setwd() to the folder that holds run_all.R, then run again.")

unlink("output", recursive = TRUE)   # start clean; stage 3 reuses cached sets in output/

Sys.setenv(MODES = "assessment")     # main model: published F/M and M
Sys.setenv(N_ENS = "200")            # perturbed parameter sets

# Stage 1: basic model from life-history data (~15 s)
# Expect: all 13 groups pass the ecological checks
source("01_basic_model.R")

# Stage 2: calibration to published F/M and M (~30 s)
# Expect: RMS log error F 0.004, M 0.020 at iteration 4
source("02_calibrate.R")

# Stage 3: test against fishers' CPUE and FRSS; ensemble (~1-2 h)
# Expect: 95 of 200 sets accepted (96 models with the baseline);
#         FRSS direction agrees for 4 of 5 groups
source("03_validate.R")

# Stage 4: seven scenarios, 2020-2050 (~30-45 min)
source("04_project.R")

# Stage 5: manuscript tables and figures, written to output/paper/ (<1 min)
source("05_paper_outputs.R")

# Tables S10 and S11, written to output/sensitivity/ (~3-5 min)
source("06_sensitivity.R")

# Record the R and package versions used
writeLines(capture.output(sessionInfo()), file.path("output", "sessionInfo.txt"))
