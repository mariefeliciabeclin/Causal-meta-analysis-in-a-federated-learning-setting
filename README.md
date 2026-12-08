# Causal meta-analysis and heterogeneity assessment in a federated learning setting

## Overview

This repository contains the R code used to reproduce the simulation study presented in Section 4 of the manuscript *Causal meta-analysis and heterogeneity assessment in a federated learning setting*.

The simulations evaluate the finite-sample performance of the proposed federated estimation methods for transporting causal effects from multiple source populations to an external target population.

## Simulation design

The simulation study considers five source populations and one target population, with a total sample size of 12,000 individuals and 2,000 Monte Carlo repetitions per scenario.

Two scenarios are investigated:

- Scenario 1: absence of treatment-version heterogeneity.
- Scenario 2: strong treatment-version heterogeneity.

## Estimation methods

Two analytical approaches are implemented:

- **One-stage approach:** pooling source populations before transporting the treatment effect to the target population.
- **Two-stage approach:** transporting source-specific treatment effects to the target population before aggregating them.

Both approaches rely on One-Step (OS) and Targeted Maximum Likelihood Estimation (TMLE), using generalized random forests (GRF) for nuisance estimation. Oracle estimators are also included as benchmarks.

The two-stage approach considers both uniform and sample-size-based aggregation weights.

## Performance measures

Estimator performance is assessed using:

- Signed and absolute bias;
- Empirical variance;
- Mean estimated variance;
- Empirical coverage of nominal 95% Wald confidence intervals;
- Between-source treatment-version heterogeneity variance;
- Generalized I² statistic.

## Simulation results

The file `all_performance_including_oracle_and_statistical_functional.csv` contains the simulation results for all scenarios, estimators and weighting schemes, together with additional diagnostic measures.

Under treatment-version heterogeneity, the one-stage estimator is evaluated against its corresponding statistical functional rather than a causal estimand defined in the manuscript.

## Reference

Béclin, M.-F., Baleke-Aganze, J., Khellaf, R., and Vo, T.-T. (2026). *Causal meta-analysis and heterogeneity assessment in a federated learning setting*.
