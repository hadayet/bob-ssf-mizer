# Data

All files are comma-separated. `fishers_fgd.csv` is Latin-1 encoded; the others are UTF-8. Full sources and derivations for every parameter are in Appendix S1 of the paper (Tables S1–S3).

## fishers_fgd.csv

Fishers' knowledge from 21 focus group discussions with 630 boat skippers at seven landing stations (Barguna, Bhola, Cox's Bazar, Maheshkhali, Patuakhali, Teknaf and Ukhiya) in 2020–2021. Each record is one species reported by one FGD group for one reference year (2000, 2010 or 2020), each representing a five-year period. Fleet values (boats, engine power per boat, months fished, boat size, crew) belong to the group's fleet and repeat on every species record of that group. Collection methods: Ullah et al. (2023). The answers are group consensus values and contain no personal information.

Columns used by the model:

| Column | Meaning |
|---|---|
| `Station`, `Area` | Landing station; south-west (SW) or south-east (SE) coast |
| `ScientificName`, `CommonName`, `LocalName` | Species reported |
| `MajorGroup` | Species group (13 groups in the model) |
| `Year` | Reference year: 2000, 2010 or 2020 |
| `TotalAnnualHarvestKg` | Annual harvest at the station (kg) |
| `CPUEPerBoatPerYear` | Catch per boat per year (t) |
| `NumberOfBoatED` | Number of boats in the FGD group's fleet |
| `TotalEngineHPEd` | Engine power per boat (hp) |
| `Month` | Months fished per year |

The other columns are recorded FGD variables (catch per trip and per day, trip length, gear size, fishing ground distance and depth) kept for completeness.

## species_lifehistory.csv

One row per model group: representative species, its share of group landings in the FGD data, asymptotic weight `w_inf` (g), weight at maturity `w_mat` (g), von Bertalanffy growth coefficient `k_vb` (per year), predator-to-prey mass ratio `beta`, feeding guild, habitat (pelagic or demersal), first capture as a fraction of `w_mat` (`sel_frac`), availability to modelled predators, egg size `w_min` (g), status of the growth values, sources, and the basis for `beta`.

## assessment_targets.csv

Calibration targets for 2020: published fishing to natural mortality ratio `FM` and natural mortality `M` (per year), with the assessed species and sources. Blank `FM` means no assessment exists (the model uses the median of the other groups); blank `M` means 1.5 × `k_vb`.

## hilsa_F_series.csv

Published estimates of hilsa fishing mortality `F`, natural mortality `M`, `K`, asymptotic length `Linf_cm` and length at first capture `Lc_cm`, 1992–2018. Estimates from 2000 onward define the trend of hilsa fishing effort.

## frss_landings.csv

National marine landings (t) by species group and fiscal year, 2001–02 to 2018–19, with the number of crafts and units in the gears that catch each group, from the Fisheries Resources Survey System (FRSS), Department of Fisheries, Bangladesh (Yearbooks of Fisheries Statistics). `Year` is the second calendar year of the fiscal year. The model uses Hilsa, BombayDuck, Pomfret, JewFish (croakers) and Catfish.

## scenarios.csv

The seven projection scenarios: effort path (`bau`, `stable`, `reduce`), reference season (`2020`, or `2000` for no bans), multipliers on season length for all gears and for the hilsa gear, and whether first capture moves to maturity size (`mesh`).

## Table1_parameters.csv

Table 1 of the paper (copied to `output/paper/` by stage 5).

## References

Ullah, H., Wahab, M. A., Rahman, M. J., Al Mamun, S. N., Kumar, U., Rahman, M. A., Souhardya, S. M., Kabir, I. E., Hussain, M., Rahman, M. B., & Chishty, S. M. S. U. H. (2023). Local ecological knowledge can support improved management of small-scale fisheries in the Bay of Bengal. *Frontiers in Marine Science*, 10, 974591. https://doi.org/10.3389/fmars.2023.974591

Archived code and data: Ullah, H. (2026). *Size-spectrum model of the northern Bay of Bengal small-scale fishery* (Version v1.0.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.24833401
