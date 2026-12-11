# G×E and Stability Analysis for Sorghum Hybrid Trials (R)

[![Run G x E analysis](https://github.com/diribac/gxe-stability-analysis/actions/workflows/run-analysis.yml/badge.svg)](https://github.com/diribac/gxe-stability-analysis/actions/workflows/run-analysis.yml)

A complete **genotype × environment (G×E)** toolkit for multi-environment trials (METs), the analyses a breeder needs to decide **which hybrids to advance and where to recommend them**. It covers AMMI, GGE biplots, classic stability statistics, a mixed model, and a factor-analytic (FA) model, all written out in base R so every formula is visible.

> **Note:** the data are **simulated** to resemble a Kansas sorghum hybrid trial network. No real breeding-program data are used.

---

## 🌾 The trial

| | |
|---|---|
| Hybrids | 30 (H01–H30) |
| Environments | 6 Kansas locations × 2 years = 12 (Manhattan, Hutchinson, Hays, Garden City, Colby, Tribune; 2025 wet, 2026 dry) |
| Design | RCBD, 3 replications per environment (1,080 plots) |
| Trait | Grain yield (t/ha) |
| Environmental covariates | Season rainfall (182–635 mm) and disease pressure |
| Built-in G×E | Hybrids differ in response to moisture (drought tolerant vs responsive) and in disease susceptibility, which creates crossover interactions |

## 🔬 Analyses

| Step | Method | Question it answers |
|---|---|---|
| 1 | Single-environment ANOVA | Which trials were reliable (CV, heritability)? |
| 2 | Combined ANOVA | How much variation is E, G and G×E? |
| 3 | **AMMI** (Gollob F-tests, AMMI1 and AMMI2 biplots) | What is the structure of the G×E? |
| 4 | **GGE biplot**, which-won-where | Which hybrid wins where? |
| 5 | **Stability statistics**: Finlay–Wilkinson, Eberhart–Russell, Wricke's ecovalence, ASV, **WAAS/WAASY** | Which hybrids are high-yielding *and* stable? |
| 6 | **Linear mixed model** (lme4) | Variance components, heritability across environments, BLUPs |
| 7 | **Factor-analytic model**, FA(2) + FAST | Genetic correlations between environments, mega-environments, overall performance vs stability |
| 8 | Environmental covariates | What drives the G×E? |

## 📊 Key results

**Sources of variation.** The environment explains 55.2% of the (E + G + G×E) sum of squares, genotype 22.6% and **G×E 22.2%**. G×E is as large as the genetic main effect.

**AMMI.** IPCA1 captures **62.2%** of the G×E, and 5 IPCAs are significant (Gollob F-test). The environment IPCA1 scores correlate almost perfectly with season rainfall (**r = 0.997**), so the main G×E pattern is a moisture response. It is this strong because the simulation was built that way; real data are noisier.

**Mega-environments** (environments clustered by FA genetic correlation) **and their best hybrids**

| Mega-environment | Environments | Mean rainfall | Best hybrid | Runners-up |
|---|---|---|---|---|
| Wet | Manh_2025, Hutc_2025, Hays_2025 | 547 mm | **H14** (7.95 t/ha) | H13, H29 |
| Intermediate | Manh_2026, Hutc_2026, Hays_2026, Gard_2025, Colb_2025 | 356 mm | **H18** (6.80 t/ha) | H08, H11 |
| Dry | Gard_2026, Colb_2026, Trib_2025, Trib_2026 | 240 mm | **H27** (6.12 t/ha) | H08, H30 |

The FA model shows **negative genetic correlations** between the wettest and driest environments (Manh_2025 vs Trib_2026, r = −0.26). The ranking of hybrids reverses, so one hybrid can't be recommended across all of Kansas.

**Stability ranking** (top 5 by WAASY, a 50:50 weighting of yield and stability)

| Rank | Hybrid | Mean yield | FW slope | Ecovalence (%) | WAAS | WAASY |
|---|---|---|---|---|---|---|
| 1 | **H11** | 6.46 | 0.99 | 0.9 | 0.06 | 98.4 |
| 2 | H18 | 6.53 | 0.80 | 2.3 | 0.27 | 86.8 |
| 3 | H05 | 6.06 | 0.81 | 1.0 | 0.20 | 79.9 |
| 4 | H03 | 5.80 | 0.97 | 1.9 | 0.13 | 78.0 |
| 5 | H17 | 5.77 | 0.89 | 1.3 | 0.14 | 76.9 |

- **H11** is the safest broad recommendation: near-top yield, an average response (slope 0.99) and the lowest WAAS of all 30 hybrids.
- **H13** (slope 2.05) and **H14** (slope 1.77) are *responsive*. They are excellent under good moisture and poor under drought, so they suit the wet east.
- **H22** (slope 0.20) barely responds to better conditions. It is stable, but it gives up yield where conditions are good.

**Mixed model.** var(G) = 0.220, var(G×E) = 0.190, var(error) = 0.209. Heritability of hybrid means across the 12 environments is H² = 0.91.

![GGE which-won-where](figures/gge_which_won_where.png)
![AMMI1 biplot](figures/ammi1_biplot.png)
![AMMI2 biplot](figures/ammi2_biplot.png)
![Mean vs WAAS](figures/mean_vs_waas.png)
![Finlay-Wilkinson](figures/finlay_wilkinson.png)
![FA genetic correlations](figures/fa_genetic_correlations.png)
![FAST selection](figures/fa_fast_selection.png)

## ▶️ How to run

```r
install.packages(c("ggplot2", "lme4"))   # one time only
```
```bash
Rscript R/simulate_met_data.R    # creates data/ (already included in this repository)
Rscript R/gxe_analysis.R         # writes results/ and figures/
```

Run from the main project folder. To analyse your own trials, replace `data/met_trial.csv` (columns: `environment, location, year, rep, plot, hybrid, grain_yield_t_ha`) and `data/environment_info.csv`. The script assumes a balanced RCBD in every environment.

### ⚙️ Automated with GitHub Actions

Every change to the code triggers [`.github/workflows/run-analysis.yml`](.github/workflows/run-analysis.yml). On GitHub's servers it simulates the trial, runs the analysis, and commits the updated `data/`, `results/` and `figures/` back to the repository.

## 📁 Repository structure

```
gxe-stability-analysis/
├── .github/workflows/run-analysis.yml
├── R/
│   ├── simulate_met_data.R     # how the trial was simulated
│   └── gxe_analysis.R          # all analyses
├── data/                       # plot data and environment covariates
├── results/                    # ANOVA, AMMI tests, stability table, mega-environments, FA loadings
└── figures/                    # biplots, stability and FA plots
```

## 🧠 Notes for learners

- **AMMI vs GGE:** AMMI separates the main effects from the interaction, so it is good for *understanding* G×E. GGE keeps genotype + G×E together, which is exactly what matters for *choosing* a genotype in an environment, so it is good for which-won-where.
- **Stability is not the same as good.** A hybrid can be perfectly stable and consistently poor (H22). Indices such as WAASY, or the FAST plot, weigh yield and stability together.
- **Why FA models?** With many environments, an unstructured G×E covariance has too many parameters. FA models capture it with a few factors. This is the standard approach in modern breeding programs, usually fitted in one stage with ASReml-R. Here a two-stage version (FA on the environment means, with the known error variance removed) shows the same ideas using base R.
- **Correct F-tests:** with environments random, the genotype effect is tested against G×E, not against the plot residual.

## 🔗 Related projects

- [sorghum-breeding-data-analysis](https://github.com/diribac/sorghum-breeding-data-analysis): single-trial and 3-location analysis, heritability
- [gwas-pipeline](https://github.com/diribac/gwas-pipeline) · [genomic-selection-toolkit](https://github.com/diribac/genomic-selection-toolkit)

## 👤 Author

**Diriba Chere**, Plant Breeder & Quantitative Geneticist, Kansas State University
[GitHub profile](https://github.com/diribac) · [Google Scholar](https://scholar.google.com/citations?user=E4BavlcAAAAJ&hl=en) · [ORCID](https://orcid.org/0000-0002-3040-284X)
