# Size-spectrum model of the northern Bay of Bengal small-scale fishery

R code and data for a multispecies size-spectrum model (mizer) of 13 nearshore finfish groups in the small-scale fishery of Bangladesh. Fishing effort for 2000–2020 comes from fishers' focus group discussions (FGDs), and fishing and natural mortality are calibrated to published stock assessments. The model is tested against fishers' catch per boat and national landings, and projected under seven fishing and closure scenarios to 2035 and 2050 across an ensemble of 200 perturbed parameter sets.

The code reproduces every table and figure in the paper:

> Ullah, H. (2026). Fishers' knowledge drives a size-spectrum model of a data-poor tropical small-scale fishery: management options for the northern Bay of Bengal. \*Fisheries Management and Ecology\*. \[DOI]

## Requirements

* R 4.4.0 or later (the paper used R 4.4.0)
* mizer 2.5.4 (the version used in the paper)
* dplyr, tidyr, ggplot2; ggrepel is optional (used for labels in Figure S4)

```r
install.packages(c("mizer", "dplyr", "tidyr", "ggplot2", "ggrepel"))
```

## How to run

Open `bob-ssf-mizer.Rproj` in RStudio, or set the working directory to this folder, and run `run\_all.R` one stage at a time. Each stage writes its results to `output/`, and the next stage reads them.

|Script|Purpose|Time|
|-|-|-|
|`01\_basic\_model.R`|Basic model from life-history data; ecological checks|15 s|
|`02\_calibrate.R`|Calibration to published F/M and M in 2020|30 s|
|`03\_validate.R`|Test against fishers' CPUE and FRSS landings; ensemble of 200 parameter sets|1–2 h|
|`04\_project.R`|Seven scenarios, 2020–2050, for every accepted model|30–45 min|
|`05\_paper\_outputs.R`|Manuscript tables and figures (`output/paper/`)|< 1 min|
|`06\_sensitivity.R`|Tables S10 and S11 (`output/sensitivity/`)|3–5 min|

`00\_setup.R` holds shared settings, data processing and functions, and is sourced by every stage. Each ensemble member uses a fixed random seed, so results are reproducible. For a quick test, set `Sys.setenv(N\_ENS = "10")` before stage 3.

Expected results with `N\_ENS = 200`: calibration RMS log error 0.004 for *F* and 0.020 for *M*; 95 of 200 parameter sets accepted (96 models including the baseline).

## Repository structure

```
00\_setup.R ... 06\_sensitivity.R   model code
run\_all.R                         runs the stages in order
data/                             input data (see data/README.md)
output/                           created when the code runs (not tracked)
```

## Outputs

|File in `output/paper/`|Manuscript item|
|-|-|
|`Table1\_parameters.csv` to `Table5\_community\_2035.csv`|Tables 1–5|
|`TableS5\_biomass\_2035.csv` to `TableS9\_F\_by\_year.csv`|Tables S5–S9|
|`Fig1\_effort\_drivers.png` to `Fig5\_heatmap\_2035.png`|Figures 1–5|
|`FigS1\_biomass\_closures.png` to `FigS5\_calibrated\_model.png`|Figures S1–S5|

`output/sensitivity/` holds Tables S10 and S11.

## Licence

Code: MIT licence (`LICENSE`). Data in `data/`: CC BY 4.0 (`data/LICENSE`). Please cite the paper and Ullah et al. (2023) when using the fishers' data.

## Contact

Hadayet Ullah ([ORCID 0000-0002-3034-8089](https://orcid.org/0000-0002-3034-8089)), Adelaide University, mdhadayet.ullah@adelaide.edu.au 

