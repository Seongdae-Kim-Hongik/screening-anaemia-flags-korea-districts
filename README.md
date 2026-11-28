# Analysis code: district geography of anaemia flags from Korean national general health screening, 2011-2024

Code-only repository (version 1.0.0). Archived version: https://doi.org/10.5281/zenodo.24626447

This repository contains the data-processing and analysis code for an ecological spatio-temporal analysis of sex- and age-standardised anaemia flags from national general health screening in 229 districts of the Republic of Korea, 2011-2024. No data, results or manuscript files are included. All inputs are publicly released aggregate statistics.

## Software
Python 3.9 (pandas, numpy, geopandas, statsmodels, pymannkendall), R 4.x with INLA, sf and spdep.

## Environment variables

- `ST_REF_DATASET`: path to the reference SQLite dataset of district-year indicators (public statistics compiled by district and year)
- `ST_KOSIS_RAW`: folder with the KOSIS general health screening tables DT_35007_N098, N103 (district by sex), N099, N104 (national by sex and age) and N066 (haemoglobin distribution by province and sex), as downloaded
- `ST_FBDZIP`: folder with resident registration population by district, sex and 5-year age group, one CSV per year
- `ST_SHP`: district boundary shapefile (229 districts)
- `ST_GRAPH`: INLA graph file of the 593-edge contiguity graph
- `ST_DATA_ROOT`: folder holding auxiliary public files referenced by the shared scripts
- `ST_THREADS`: INLA threads (1 used)
- `SK_RSLOTS`: parallel R jobs (1 used)

## Order of execution

| Step | Script | Purpose |
|---|---|---|
| 1 | `01_스크립트/99L_build_Estd_anem.py` | Outcome counts (attendees flagged for suspected anaemia) and attendees with a screening judgement by district and sex, reconciliation with national totals, indirectly sex- and age-standardised expected counts (national proportions by sex and 16 age bands applied to the estimated attendee age structure) |
| 2 | `04_분석/ANEM/gate/code/13_anem_judgement_composition_gate.py` | Comparison of provincial flags with attendees below the flag threshold in the published haemoglobin distribution |
| 3 | `04_분석/ANEM/gate/code/06_village_corrections.py` | Corrections of village sports facility counts with verified source-table row errors |
| 4 | `04_분석/ANEM/build_pool_from_sqlite_anem.py, 04_분석/ANEM/build_pool_anem_additions.py` | District-year covariate pool from the reference dataset |
| 5 | `04_분석/ANEM/gate/code/10_anem_cell_gate.py` | Cell-level checks (year jumps, boundary changes, unit breaks) |
| 6 | `04_분석/ANEM/make_pool_sets_anem.py` | Model settings sets_ANEM_<version>.json and hypothesis tables, hashed before fitting |
| 7 | `ST_VER=<version> python3 01_스크립트/80_build_disease_panel_v.py ANEM, then 04_분석/ANEM/gate/code/14_soutl_na_cells.py` | Analytic panels; outlying district-years set to missing in one sensitivity version |
| 8 | `04_분석/ANEM/make_nco_perio.py` | Negative-control outcome panel used by 88g |
| 9 | `VER_MAIN=std3 bash 04_분석/ANEM/run_anem_chain.sh` | Main model, sensitivity versions, likelihoods, period models and maps, emerging hot spots, extra analyses, Knorr-Held models, multiverse, sensitivity suite, posterior predictive checks |
| 10 | `VER_MAIN=std3 python3 04_분석/ANEM/90_anem_summary_numbers.py` | Robustness verdicts, E-values, false discovery rates and the numbers file used for all reported values |
| 11 | `05_figures/figs_anem.py` | Figures 1-3 from the gate table, results and numbers files |

## Data sources
National Health Insurance Service general health screening statistics on KOSIS (tables DT_35007_N066, N098, N099, N103 and N104), Korea Community Health Survey district estimates, resident registration population (Statistics Korea, KOSIS) and other national district indicators.

## Korean identifiers
Folder names (`01_스크립트/` scripts, `02_패널/` panels created by the code, `04_분석/` analysis), some column and region names, variable labels and console messages are in Korean because the source tables and the shared pipeline are Korean; they are left unchanged so that the code runs on the original files. Comments are in English or were removed.

## Licence
MIT (see LICENSE).

## Citation
See CITATION.cff.
