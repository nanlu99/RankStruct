# RankStruct

R code for the NeurIPS 2025 paper

> **Preference-Based Dynamic Ranking Structure Recognition**
> Nan Lu, Jian Shi, Xin-Yu Tian
> [arXiv:2509.24493](https://arxiv.org/abs/2509.24493) · [OpenReview](https://openreview.net/forum?id=w1yccSuVtg)

## Overview

The input is a set of pairwise comparison outcomes observed over time: who was compared with whom, who won, and when. Under a dynamic Bradley–Terry model, the method answers two questions.

1. **Which items belong to the same ranking group?** Items whose abilities evolve alike are merged into groups by adding temporal penalties to a spectral estimator of the Bradley–Terry scores (Section 2.2 of the paper).
2. **When does the group structure change?** A dynamic programming algorithm selects the change points from a set of candidate time points (Section 2.3, Algorithm 1).

This repository reproduces the simulation studies and the NBA analysis of the paper.

## Repository layout

| Folder | Paper | Produces |
| --- | --- | --- |
| `simulation--grouping/` | Section 4.1, Appendix B.1 | Table 1, Figure 4 |
| `simulation--structure/` | Section 4.2, Appendix B.2–B.3 | Table 2, Figures 5–6, Tables 4–5 |
| `nba/` | Section 5, Appendix B.4 | Figures 2–3 |

## Setup

The code was run with R 4.1.1. Install the packages the scripts load:

```r
install.packages(c("tidyverse", "Rsolnp", "pracma", "glmnet",
                   "sparsegl", "gridExtra", "janitor"))
```

`renv.lock` records the exact package versions used for the paper (for example `sparsegl` 1.0.1, `glmnet` 4.1-6, `Rsolnp` 1.16, `pracma` 2.3.6). To recreate that library, start R in the repository root and run `renv::restore()`.

## Reproducing the results

Run every script **from inside its own folder**: the scripts read their helper files, data and results by relative path. The folders for results, plots and logs are not part of the repository, so create them first as shown below.

The simulations use 500 replications (`B` in each script; 50 in the sensitivity scripts). Lower `B` for a quick check.

### Ranking group recognition (Table 1, Figure 4)

```bash
cd simulation--grouping
mkdir -p res plt runout

Rscript simu1.R > runout/output-simu1.log 2> runout/error-simu1.log   # Setting 1
Rscript simu2.R > runout/output-simu2.log 2> runout/error-simu2.log   # Setting 2
Rscript simuPlot.R                                                    # Figure 4
```

Results are written to `res/para1.csv` and `res/para2.csv`, the true score curves to `plt/simu1.pdf` and `plt/simu2.pdf`. In the result files, `GKRC` is the proposed method (“Ours” in the paper), `(rf)` marks the refitted estimate, and `GRC` and `KRC` are the two baselines.

| File | Content |
| --- | --- |
| `simu1.R`, `simu2.R` | the two simulation settings |
| `simuFunc.R` | data generation, the proposed estimator, the baselines and the evaluation metrics |
| `simuPlot.R` | true score curves of the two settings |

### Group change recognition (Table 2, Figures 5–6, Tables 4–5)

```bash
cd simulation--structure
mkdir -p res runout

Rscript Para1.R > runout/output-Para1.log 2> runout/error-Para1.log   # Setting 1
Rscript Para2.R > runout/output-Para2.log 2> runout/error-Para2.log   # Setting 2
Rscript simuPlot.R                                                    # Figures 5-6

# Sensitivity to the tuning parameters (Tables 4-5)
Rscript parameter_sensitivity.R       > runout/output-sen1.log 2> runout/error-sen1.log
Rscript parameter_sensitivity_para2.R > runout/output-sen2.log 2> runout/error-sen2.log
```

One run of `Para1.R` or `Para2.R` gives one row of Table 2. The row is set by `TT`, the number of observation times per phase (*M* in the paper), near the top of the script; the bandwidth is `h = 0.02`.

| Script | `TT` values for Table 2 | *Mh* |
| --- | --- | --- |
| `Para1.R` (Setting 1) | 100, 200, 500 | 2, 4, 10 |
| `Para2.R` (Setting 2) | 200, 500, 1000 | 4, 10, 20 |

Each run overwrites `res/Para1.csv` or `res/Para2.csv`, so copy the file before changing `TT`. The first four columns are the proposed method and the last four the naive baseline: Hausdorff distance, then the share of runs that find fewer, exactly as many, or more change points than the truth. The sensitivity scripts write `res/mean_re_sensitivity_para1.csv` and `res/mean_re_sensitivity_para2.csv`. `simuPlot.R` draws to the default graphics device (`Rplots.pdf` when run with `Rscript`).

| File | Content |
| --- | --- |
| `Para1.R`, `Para2.R` | the two simulation settings |
| `parameter_sensitivity.R`, `parameter_sensitivity_para2.R` | sensitivity analysis for the two settings |
| `dpFunc.R`, `dpFuncContinue.R` | dynamic programming for change points, refit and cross-validation loss |
| `gpFunc.R` | the naive baseline that groups items separately on each candidate interval |
| `simuPlot.R` | true score curves of the two settings |

### NBA analysis (Figures 2–3)

```bash
cd nba
mkdir -p output plt runout

Rscript NBAmain.R > runout/output-nba.log 2> runout/error-nba.log
Rscript nbaPlot.R       # Figure 2
Rscript noPanelPlot.R   # Figure 3, left: KRC
Rscript PanelPlot.R     # Figure 3, right: proposed method
```

`NBAmain.R` selects the tuning parameters by 10-fold cross-validation, detects the change points and saves the workspace to `output/nba1519.RData`; the three plotting scripts read that file and write PDFs to `plt/`.

| File | Content |
| --- | --- |
| `NBAmain.R` | main analysis |
| `nbaPlot.R` | win-percentage heatmaps for each detected phase |
| `noPanelPlot.R`, `PanelPlot.R` | team strength estimates without and with the grouping penalty |
| `Func.R`, `FuncContinue.R`, `PFunc.R` | supporting functions |

## Data

`nba/data/0919nba.csv` holds 13,289 NBA regular-season games of the 30 teams from 2008-10-28 to 2019-04-10, collected from <https://www.nba.com/games>. The analysis uses four columns:

| Column | Meaning |
| --- | --- |
| `A`, `B` | indices (1–30) of the two teams; `teamA` and `teamB` give the abbreviations |
| `AisWin` | `TRUE` if team A won |
| `time` | game date rescaled so that 2008-07-20 is 0 and 2019-07-19 is 1 |

The paper analyses the 2014–15 to 2018–19 seasons (6,150 games). Season transitions and trade deadlines are the candidate change points.

## Citation

```bibtex
@inproceedings{lu2025preference,
  title     = {Preference-Based Dynamic Ranking Structure Recognition},
  author    = {Lu, Nan and Shi, Jian and Tian, Xin-Yu},
  booktitle = {Advances in Neural Information Processing Systems},
  year      = {2025}
}
```
