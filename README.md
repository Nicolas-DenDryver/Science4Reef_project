# Coral Metacommunity IPM Model

> An Integral Projection Model (IPM) for coral metacommunities simulating coral community dynamics under varying bleaching frequencies.

[![License: AGPL v3](https://img.shields.io/badge/License-AGPL_v3-blue.svg)](https://www.gnu.org/licenses/agpl-3.0)
[![Language: R](https://img.shields.io/badge/Language-R-blue.svg)](https://www.r-project.org/)

## About
This repository contains the source code for the scientific article entitled:  
> *[Title of the upcoming article]*  
> *[Nicolas Den Dryver, Julie Vercelloni and Serge Planes]*

The model implements an **Integral Projection Model (IPM)** to simulate the spatiotemporal dynamics of a coral metacommunity (*Acropora*, *Porites*, *Pocillopora* genera) under varying disturbance frequencies (constant or progressive coral bleaching), integrating spatial connectivity and competition.

---

## Repository Structure

The project is organized as follows:

```text
├── src/
│   ├── 1_Fonctions_modele.R                    # Fundamental functions (survival, growth, recruitment, projections)
│   ├── 2_Param_Scenarios_centralized.R         # Scenario parameterization and population initialization with a centralized connectivity architecture
│   ├── 2_Param_Scenarios_linear.R              # Scenario parameterization and population initialization with a linear connectivity architecture
│   ├── 2_Param_Scenarios_modular.R             # Scenario parameterization and population initialization with a modular connectivity architecture
│   ├── 3_Simulations_x100.R                    # Execution of serial stochastic simulations (x100 simulations)
│   └── 4_graphiques.R                          # Generation of plots (colorblind-friendly) and mixed models (lmer)
├── Resultats_Globaux/                          # Storage folder for global data tables
├── Resultats_Par_Frequence/                    # Graphical outputs and statistics by disturbance regime
├── Licence                                     # GNU Affero General Public License v3.0
└── README.md

```

## Prerequisites and Installation 

The project relies on R (v4.0 or higher). Required R packages can be installed using the following command:

```R
install.packages(c("dplyr", "tidyr", "stringr", "ggplot2", "patchwork", "cowplot", "viridis", "truncnorm",
  "lmerTest", "emmeans", "performance"))
```

> **Note on Parallelization:** `3_Simulations_x100.R` leverages `parallel::mclapply` for multi-core computation (defaulted to 16 cores). If running on Windows, adapt this script to use socket-based parallel processing (e.g., `parallel::makeCluster`).

---

## Usage Guide

To reproduce the study's simulations and figures, execute the script "codes_exe" with the connectivity architecture wanted uncommented.

---

## Outputs and Data Generated

Execution of the pipeline will genrate two main directories:
1. **`Resultats_Globaux/`**
   * **Tableau_Global_Tous_Scenarios.csv:** Dataset containing time series across all stochastic runs and scenario grids.
2. **`Resultats_Par_Frequence/`** (Organized into subfolders per disturbance frequency):
   * **Figures 1A & 1B:** Grid faceted time-series (rows 1-5, cols a-d) of abundance and total percent cover (mean $\pm$ 90% quantile ribbons).
   * **Figure 2:** Genus-specific percent cover dynamics (Acropora, Porites, Pocillopora) across scenarios.
   * **Figure 3:** Standard deviation of surface cover (inter-run dispersion).
   * **Figures 4 & 5:** Mean and median abundance/surface dynamics across connectivity levels.
   * **Graphique_Tendances_Seul.png:** Estimated slope coefficients derived from lmer models with 95% confidence intervals.

---

## Citation

If you use this model or code in your research, please cite the associated article:

### Formatted Citation
**Nicolas Den Dryver, Julie Vercelloni and Serge Planes** (2026). Modelling spatial metapopulation dynamics of coral communities under thermal stress regimes. *Journal Name* [In Press / DOI].

### BibTeX
```bibtex
@article{dendryver2026coral,
  author    = {Den Dryver, Nicolas}, {Julie Vercelloni} and {Serge Planes},
  title     = {Modelling spatial metapopulation dynamics of coral communities under thermal stress regimes},
  journal   = {Journal Name},
  year      = {2026},
  doi       = {10.xxxx/xxxxxx}
}
