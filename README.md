# Tumour dynamics, docetaxel-induced neutropenia and survival in second-line NSCLC

Monolix models and R scripts for a population joint modelling analysis of the docetaxel + placebo
comparator arm of the phase III VITAL trial (EFC10261, NCT00532155), using patient-level data from
[Project Data Sphere](https://www.projectdatasphere.org).

**Main findings.** In 453 docetaxel-treated patients, tumour growth rate, baseline tumour size, tumour
shrinkage rate and baseline neutrophil count independently predicted overall survival in a simultaneous
joint model (likelihood-ratio test for the tumour links: p ≈ 9 × 10⁻²⁵). Evidence that individual
sensitivity to docetaxel-induced myelosuppression adds to this was weak (HR 0.81 per doubling,
95% CI 0.59–1.12; likelihood-ratio p = 0.017, within Monte Carlo error and not supported by BICc). Two-stage analysis
underestimated the tumour growth rate effect because of η-shrinkage (43%).

Manuscript: *in preparation*.

## Data

**No trial data are included in this repository.** Under the Project Data Sphere Cancer Research
Platform Agreement, the data may not be redistributed. To reproduce the analysis:

1. Register at <https://www.projectdatasphere.org>.
2. Download the comparator-arm SDTM files of study `LungNo_SanofiU_2007_133`
   (doi:10.34949/h9b1-m296) and unzip them into one folder.
3. Point the scripts to that folder, either by setting an environment variable in R:
   `Sys.setenv(VITAL_DATA_DIR = "C:/path/to/folder")`, or by editing the `data_dir` line at the top of
   each script.

## Repository layout

| Folder | Contents |
| --- | --- |
| `R/` | Dataset construction, landmark analysis, Table 1 and Figure 2 scripts |
| `figures/` | Figure 1 (model schematic) and Figure 3 (hazard ratios); Figure 2 shows patient-level data and is not included |
| `models/` | Monolix structural models (Mlxtran) |
| `monolix/` | Monolix project files (`.mlxtran`) and aggregate results |
| `results/` | Run log with −2LL and BICc for every model |

## How to run

| Step | Script / action | Output |
| --- | --- | --- |
| 1 | `R/01_check_vital.R` | Feasibility counts (printed only) |
| 2 | `R/02_build_monolix_vital.R` | `vital_monolix.csv` (doses, SLD, ANC, OS) |
| 3 | `R/03_analysis_datasets.R`, section A | `vital_sld.csv`, `vital_anc.csv`, `vital_os.csv` |
| 4 | Monolix: run01 (`tgi_stein.txt`), run03 (`anc_friberg_kpd.txt`), run04 (`os_weibull.txt`) | Separate models |
| 5 | `R/04_make_os_cov.R`, then `R/03_analysis_datasets.R` again | `vital_os_cov.csv` and the joint datasets |
| 6 | Monolix: run05–06 (two-stage), run07–08 (`joint_stein_weibull.txt`), run09 (`joint_full_tgi_anc_os.txt`), run10 | Joint models |
| 7 | `R/05_landmark_wk8.R` | Day-56 landmark Cox model (printed) |
| 8 | `R/06_table1_characteristics.R` | Table 1 counts (printed) |
| 9 | Monolix: Export → Export charts data for run09, then `R/07_figure2_diagnostics.R` | Figure 2 PNG, saved outside the repository |

All CSVs are written next to the SAS files, outside this repository.

## Models

| File | Model |
| --- | --- |
| `tgi_stein.txt` | Bi-exponential (Stein) tumour growth inhibition |
| `tgi_claret_kpd.txt` | Claret TGI with K-PD docetaxel input (tested, rejected) |
| `anc_friberg_kpd.txt` | Friberg myelosuppression model with K-PD input |
| `os_weibull.txt` | Weibull overall survival |
| `joint_stein_weibull.txt` | Simultaneous TGI–OS joint model |
| `joint_full_tgi_anc_os.txt` | Full TGI–myelosuppression–OS joint model |
| `joint_loglinear_weibull.txt` | Week-8 sensitivity model (did not converge; kept for transparency) |

## Software

Monolix 2024R1 (Lixoft) · R 4.6.0 with haven, dplyr, tidyr, survival (Figure 2 uses base R graphics).

## Citation and licence

Cite with the metadata in `CITATION.cff` (a Zenodo DOI will be added on release).
Code is released under the MIT licence.

This repository is based on research using information obtained from www.projectdatasphere.org,
which is maintained by Project Data Sphere. Neither Project Data Sphere nor the owner(s) of any
information from the web site have contributed to, approved or are in any way responsible for the
contents of this repository.

Contact: Raksana Sivakumar, raksanasivakumar@gmail.com
