# Statistical Inference: Simulation Studies in R

My part of a group project for **MS6051 Statistical Inference** (2026), done with Cormac Molyneaux. I worked on Questions 3 and 4, which use Monte Carlo simulation in base R to compare estimators and confidence intervals, and check the simulated results against hand-derived theory.

Every result is reproducible: the script sets the seed before each simulation, so rerunning it gives the same numbers and figures as the report.

## Question 3: Maximum likelihood vs method of moments

For the density f(x) = c·x^(θ−1) on [0, x_max]:

- Derived the MLE and method-of-moments (MoM) estimators of θ by hand.
- Simulated the distribution by **inverse transform sampling** (X = x_max·U^(1/θ)) and checked its shape with histograms for several values of θ.
- Plotted the log-likelihood for n = 10, 100 and 1000, and built **Wilks (likelihood-ratio)** intervals with `uniroot` and **Wald** intervals using `nlm` and its Hessian (the observed information).
- Repeated the study over 1,000 replicates per sample size.

**Findings:** the MLE had a lower variance and MSE than the MoM estimator at every sample size. Wald coverage was 95.8%, 94.9% and 95.4%, all within Monte Carlo error of 95%. Wilks and Wald intervals differ at n = 10, where the log-likelihood is skewed, and agree for large n.

## Question 4: Bootstrap vs Wald intervals for a median

For exponential data with λ = 1 (true median log 2):

- Built **percentile bootstrap** intervals for the median from 1,000 resamples.
- Derived a **Wald-type** interval for λ and transformed it to an interval for the median.
- Compared coverage and width over 1,000 simulated datasets at n = 10, 50 and 100.

**Findings:** the bootstrap under-covered at n = 10 (93.0%) but was fine for larger samples. The Wald interval stayed close to 95% at every n and was narrower for n = 50 and 100, because it uses the exponential model. As an extra, I showed that both Wald intervals reduce to the same Gamma-distributed quantity, which gives their **exact coverage** and confirms the simulations.

## Methods and skills

- Maximum likelihood, method of moments, Fisher information
- Wilks and Wald confidence intervals, coverage and Monte Carlo error
- Inverse transform sampling, non-parametric bootstrap
- Numerical optimisation (`nlm`) and root finding (`uniroot`)
- Reproducible simulation studies (`set.seed`), base R graphics, LaTeX

## Repository contents

```
q3_q4_simulations.R        Code for Questions 3 and 4 (base R, no packages)
MS6051_Q3_Q4_Report.pdf    Report sections for Questions 3 and 4: derivations, figures, discussion
```

## Running the code

From the repository folder in R:

```r
source("q3_q4_simulations.R")
```

The figures are saved to a `figures/` folder. The bootstrap study computes a million medians for each sample size, so the full script takes several minutes.
