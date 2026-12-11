# The Diversification Question: Copula-Based Aggregation of Operational Risk Losses

Author: Patrick Lefler </br>
Published: 2026-06-25 </br>
Rendered: https://patrick-lefler.github.io/rQuarto_0perational_risk-copula_based_loss_aggregation_2026-06-24/

## Project Introduction
> Tests whether operational risk capital built from a silo sum overstates the true number, and whether that answer depends on which dependence model you trust.

## Overview
This project models operational losses across five categories for NexaCore Financial Technologies using a compound Poisson-lognormal framework, then fits copulas to the one category pair carrying a deliberately engineered dependence (ICT disruption feeding process failures). A Monte Carlo simulation of 1,000,000 years of the joint loss distribution produces a diversified 99.9% Value-at-Risk and Expected Shortfall, compared against the additive sum of standalone category risk measures. Because the data are synthetic, the model is also checked against the known truth, and its uncertainty is measured with a parameter bootstrap and a cross-category dependence stress test. The headline is that the diversification benefit is real but poorly pinned down, and that the copula is the least important decision in the stack. The exercise is an internal economic capital study (ICAAP, risk appetite), explicitly not a regulatory submission.

## Tech Stack
* **Language:** R
* **Framework:** [Quarto](https://quarto.org/)
* **Primary Libraries:** tidyverse, copula, fitdistrplus, VineCopula, kableExtra, scales, showtext, sysfonts, sessioninfo
* **Reproducibility:** `renv` (pinned in `renv.lock`), `params.yaml`, `testthat` tests
* **Deployment/Output:** Five-page rQuarto website, rendered to `docs/`

## Repository Structure
```
copula-operational-risk/
├── R/
│   ├── 00_setup.R              # Libraries, fonts, theme, palettes, helpers (sourced by every page)
│   ├── 01_data.R               # Loads the pipeline CSVs
│   ├── 02_key_numbers.R        # Derives every number quoted in the prose
│   ├── params.R                # Reads and validates params.yaml
│   ├── repro_env.R             # Environment table for the Reproducibility page
│   └── sim_helpers.R           # Shared simulation helpers
├── data/                       # CSV outputs from the pipeline (generated)
├── scripts/                    # Run in this order (or use run_all.R)
│   ├── generate_losses.R       # Synthetic frequency-severity history
│   ├── fit_copulas.R           # Marginal fits, dependence tests, copula AIC
│   ├── joint_simulation.R      # Joint VaR/ES by family, Monte Carlo error
│   ├── common_shock_model.R    # Structural (monthly-mechanism) dependence model
│   ├── ground_truth.R          # True VaR/ES from the known generating process
│   ├── parameter_bootstrap.R   # Parameter-uncertainty bootstrap
│   ├── dependence_stress.R     # Cross-category dependence stress test
│   └── tail_sensitivity.R      # Heavier-tail scenario
├── models/                     # Saved reference copula fit (.rds)
├── docs/                       # Rendered site
├── tests/testthat/             # Unit and pipeline-output tests
├── params.yaml                 # All assumptions and run sizes
├── renv.lock                   # Pinned package versions
├── run_all.R                   # Full pipeline + render
├── _brand.yml
├── _quarto.yml
├── INSTRUCTIONS.md
├── index.qmd                   # Overview: results, scope, conclusion
├── data.qmd                    # Synthetic Data
├── dependence.qmd              # Dependence and Capital
├── uncertainty.qmd             # Uncertainty and Truth
├── reproducibility.qmd         # Reproducibility
└── license.qmd
```

## Key Findings

Figures are from the 2026-12-11 revision; the rendered report computes every number from the pipeline outputs.

1. Under a reference Student-t copula, diversified 99.9% VaR is €17.5 million against an additive €25.5 million, a 31.3% reduction. Ten years of data leave that figure very uncertain: a parameter bootstrap puts diversified VaR between €13.1 million and €26.1 million (90% interval) and the reduction between 22% and 37%.

2. The data are synthetic, so the truth is known: true diversified VaR is €27.0 million and the true reduction is 24.9%. The model understates VaR by 35%, almost entirely because the fitted severity tail of Clients & Business Practices is lighter than the true one (a difference within ordinary sampling error). The bootstrap interval does not cover the truth, because it is centred on the fitted model.

3. With ten annual observations, dependence between ICT and Execution cannot be told from independence (Kendall's tau 0.16, p = 0.60; the independence copula has the lowest AIC). The choice of copula family moves diversified VaR by about €0.03 million, less than the Monte Carlo noise of €0.10 million a single family would show with separate random draws.

4. The assumption that matters is never modeled: allowing dependence across all five categories lowers the reduction from 31% to 17% at a Gaussian copula parameter of 0.5. Raising severity sigma for the two heaviest categories to the upper 95% bound lifts diversified VaR by 73%.

5. An automated search that found a better-fitting Tawn copula is reported as a multiple-comparison artifact (40 families on 10 points), not a refinement. Clayton's negative parameter means negative dependence, not "tail dependence in the opposite direction".

## License
This project is licensed under the MIT License. See the LICENSE file for details.

## Contact
Patrick Lefler [https://www.linkedin.com/in/patricklefler/] | [patrick-lefler.github.io] | [https://substack.com/@pflefler]
