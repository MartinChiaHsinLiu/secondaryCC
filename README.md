# secondaryCC

**Robust secondary regression for case–control omics data**

English · [繁體中文](README.zh-TW.md)

A case–control study is often reused to ask a question that is not about the disease itself, for example *how does each lipid change with age, sex or BMI?* A regression on the case–control sample then gives biased answers whenever the measurement itself predicts the disease, because the cases were sampled on purpose. **secondaryCC** estimates the population regression of a continuous *secondary outcome* (a lipid, a metabolite or any other quantitative omics feature) on covariates, using both cases and controls and without assuming a distribution for the regression errors.

It implements the estimator of Wei, Carroll, Müller, Van Keilegom and Chatterjee (2013, *Journal of the Royal Statistical Society B*) and adds covariates that enter the disease model only, a wrapper that fits every feature of a `SummarizedExperiment`, and asymptotic and bootstrap standard errors.

```r
library(secondaryCC)
fit <- secondaryFit(y, x, d, prevalence = 0.01)    # one secondary outcome
res <- secondaryFitSE(se, case = "status",         # every feature of a
    covariates = c("age", "sex"))                  # SummarizedExperiment
```

**Status.** Development version 0.99.0. It is not on Bioconductor or CRAN yet; see [Installation](#installation).

[When to use](#when-to-use-secondarycc) · [Installation](#installation) · [Quick start](#quick-start) · [Usage](#usage) · [Assumptions and limitations](#assumptions-and-limitations) · [Validation](#validation) · [Citation](#citation)

## When to use secondaryCC

### The situation

You have a case–control sample, say 400 people with a disease and 400 without, and an omics measurement for each participant. The study was built to compare cases with controls. Now you want to describe the *population* the sample came from: how a lipid depends on age, sex, BMI or a genotype. That lipid is the secondary outcome.

The sample is not a random draw from the population. Cases are over-represented, and when the lipid itself predicts the disease, its relationship with the covariates inside the sample differs from the one in the population. The usual analyses each have a cost:

| Analysis | Data used | Issue |
|---|---|---|
| Ordinary regression on all samples ("pooled") | cases and controls | biased whenever the outcome itself predicts the disease |
| Ordinary regression on the controls only | controls | roughly valid when the disease is rare, but the cases are thrown away, so estimates are less precise |
| **secondaryCC** | cases and controls, re-weighted | corrects for the sampling and uses every sample |

### Typical uses

| You want to know | `y` | `x` | Function |
|---|---|---|---|
| How a lipid depends on age, sex or BMI in the population behind a case–control study | the lipid, on a log scale | age, sex, BMI | `secondaryFit()` |
| Which of hundreds of lipids or metabolites are associated with a covariate | every row of the assay | covariates in `colData` | `secondaryFitSE()` |
| Whether a genetic variant shifts a molecular trait | the trait | genotype dosage, plus age and sex | either |

Risk factors that raise the risk of disease but do not act on the outcome itself can be added to the disease model through `z` (`secondaryFit()`) or `diseaseCovariates` (`secondaryFitSE()`).

You need:

- one row per participant with the case status (0 or 1), the secondary outcome (numeric, with no missing values among the rows used) and the covariates;
- cases and controls drawn separately from a source population, as in a case–control or nested case–control study;
- either the disease prevalence in that source population (a registry, the parent cohort or published statistics) or a rare disease.

### Which version?

| What you know | Version | Call |
|---|---|---|
| The disease prevalence in the source population | known-prevalence (general) version, valid whatever the disease frequency | `secondaryFit(y, x, d, prevalence = 0.05)` |
| No prevalence, but the disease is rare (about 1% or less) | rare-disease approximation | `secondaryFit(y, x, d)` |
| No prevalence, and the disease is not rare | neither version is guaranteed; run the known-prevalence version over plausible prevalences and report how far the estimate moves ([example](#sensitivity-to-the-prevalence)) | `secondaryFit(y, x, d, prevalence = p)` |

The prevalence is the proportion of cases in the *source population*. It is not the proportion of cases in your sample, which the design fixes (50% in a 1:1 study).

### How much does it help?

Each row is a resampling or simulation study in which the truth is known (details in [Validation](#validation)).

| Setting | Result |
|---|---|
| Simulation as in the paper: rare disease (about 1%), 150 or 500 cases and as many controls, normal errors, slope 1 | mean estimate 0.97–1.00; 95% interval coverage 0.91–0.98; mean squared error 1.7–2.1 times smaller than controls-only |
| Simulation with a disease-only covariate `z` (prevalence 7.8%, 400 + 400) | with `z`: mean 0.987, coverage 0.945. Pooled regression: mean 1.146, coverage 0.81 |
| NHANES, real data: log HDL on BMI, age and sex, with curvature terms; diabetes 13.9%; 400 + 400 resampled from 10,481 adults, truth = fit in all adults | known-prevalence version: relative bias at most about 10%, coverage 0.945–0.98, mean squared error 1.21–1.84 times smaller than inverse-probability weighting. Pooled regression: age coefficient biased by 35%, coverage 0.81 |
| PROMIS lipidomics, real data: 365 lipids on age and sex; diabetes 38.2%; one sample of 400 + 400 | root mean squared error over the lipids for the female coefficient: 0.035 (known prevalence), 0.063 (controls only). With this common disease and 1:1 sampling the cases are only mildly over-sampled, so the pooled regression is also close (0.035) |

The quick start below runs a comparison of the same kind on your own machine.

### When it is not the right tool

- The sample was not selected on disease status (a cohort or a random sample): use ordinary regression.
- The question is about the disease itself, for example whether a lipid predicts disease: use logistic regression. secondaryCC answers the secondary question.
- The outcome is binary, a count or a survival time, or its mean is not linear in the covariates: only a continuous outcome with a linear mean is supported.
- The spread of the outcome changes with the covariates: the method assumes errors that are independent of the covariates. Ma and Carroll (2016) give estimators that need neither this assumption, nor a known prevalence, nor a rare disease; they are not implemented here.
- The design is matched: individually matched sets and the frequency-matched weighting of section 4.2 of the paper are not implemented.

### Decision flow

1. Were cases and controls sampled separately? If not, use ordinary regression.
2. Is the outcome continuous, with a linear mean and errors whose spread does not depend on the covariates? If not, see the list above.
3. Do you know the prevalence in the source population? Then use the known-prevalence version.
4. If not, is the disease rare (about 1% or less)? Then use the rare-disease approximation.
5. Otherwise run the known-prevalence version over a range of plausible prevalences.
6. Compare with the controls-only regression, `lm(y ~ x, subset = d == 0)`. For a rare disease the two should agree within sampling error; secondaryCC typically has the smaller standard error.

## Installation

secondaryCC needs R 4.3.0 or later. The Bioconductor dependencies (SummarizedExperiment, BiocParallel and S4Vectors) are installed with it.

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}
BiocManager::install("MartinChiaHsinLiu/secondaryCC")
```

To build the vignette as well, add `build_vignettes = TRUE, dependencies = TRUE`. From a local copy, clone the repository and run `R CMD INSTALL secondaryCC` after installing the three Bioconductor packages.

## Quick start

The code below simulates a cohort in which the risk of disease depends on the lipid `y` and on a covariate `x`, draws 200 cases and 200 controls from it, and fits the regression of `y` on `x`. The true slope is 1. The random numbers are seeded, so you should see the same output.

```r
library(secondaryCC)

## Simulate a cohort in which the disease risk depends on the lipid y and on
## a covariate x, and draw a case-control sample from it. The true slope of
## y on x is 1.
simulateStudy <- function(N = 1e5, nCases = 200, nControls = 200) {
    x <- runif(N)
    y <- x + rnorm(N)
    d <- rbinom(N, 1, plogis(-5.5 + x + 0.5 * y))
    keep <- c(sample(which(d == 1), nCases), sample(which(d == 0), nControls))
    list(y = y[keep], x = cbind(x = x[keep]), d = d[keep],
        prevalence = mean(d))
}

set.seed(2024)
cc <- simulateStudy()
cc$prevalence                       # disease prevalence in the cohort
#> [1] 0.01045
fit <- secondaryFit(cc$y, cc$x, cc$d, prevalence = cc$prevalence)
fit
#> Secondary regression from case-control data (known prevalence 0.01045)
#> Controls: 200  Cases: 200 
#>                Estimate        SE
#> (Intercept) -0.02133902        NA
#> x            1.13500778 0.1620465
```

The slope estimate is 1.14 with a standard error of 0.16. One sample is noisy, so the code below repeats the study on 200 fresh cohorts and compares three analyses of the same case–control samples.

```r
set.seed(1)
slopes <- vapply(seq_len(200), function(i) {
    cc <- simulateStudy()
    c(pooled = unname(coef(lm(cc$y ~ cc$x))[2]),
        controls = unname(coef(lm(cc$y[cc$d == 0] ~ cc$x[cc$d == 0, ]))[2]),
        secondaryCC = secondaryFit(cc$y, cc$x, cc$d,
            prevalence = cc$prevalence)$coefficients[["x"]])
}, numeric(3))
round(rbind(mean = rowMeans(slopes), sd = apply(slopes, 1, sd),
    rmse = sqrt(rowMeans((slopes - 1)^2))), 3)
#>      pooled controls secondaryCC
#> mean  1.180    0.987       1.012
#> sd    0.187    0.262       0.187
#> rmse  0.259    0.262       0.186
```

The pooled regression is biased upward (mean 1.18). The controls-only regression is unbiased but variable (standard deviation 0.26). secondaryCC is unbiased (mean 1.01) with a standard deviation of 0.19, so it has the smallest root mean squared error.

## Usage

### One secondary outcome: `secondaryFit()`

```r
secondaryFit(y, x, d, z = NULL, prevalence = NULL, B = 0L,
    tol = 1e-8, maxit = 50L)
```

| Argument | Meaning |
|---|---|
| `y` | Numeric vector, the secondary outcome (for example a log-transformed lipid abundance). |
| `x` | Numeric vector or matrix of covariates, without an intercept column. Column names become coefficient names; unnamed columns are called `x1`, `x2`, and so on. Expand factors into indicator columns first. |
| `d` | Case status, 0 for controls and 1 for cases. Both groups must be present. |
| `z` | Optional numeric vector or matrix of covariates that enter the disease model only. See [Disease-only covariates](#disease-only-covariates-z). |
| `prevalence` | `NULL` for the rare-disease approximation, or the disease prevalence in the source population (a number between 0 and 1) for the known-prevalence version. |
| `B` | Number of stratified bootstrap samples; 0 for none. |
| `tol`, `maxit` | Convergence tolerance and maximum number of Newton iterations. |

Missing values are not allowed in `y`, `x`, `d` or `z`; remove incomplete rows first. The function returns an object of class `secondaryFit`, a list with these elements:

| Element | Content |
|---|---|
| `coefficients` | Intercept and slopes of the secondary regression. |
| `vcov` | Asymptotic covariance matrix of the slopes (Theorem 1 of the paper). |
| `disease` | Estimates of the disease model: `kappa`, `theta0` (`NA` for the rare-disease version), `thetaY` and the effect of each covariate. |
| `converged`, `iterations` | Whether the Newton iterations converged, and how many were used. |
| `n`, `prevalence` | Numbers of controls and cases, and the prevalence supplied. |
| `bootstrap`, `vcovBoot` | Bootstrap replicates and their covariance matrix, only when `B > 0`. |

#### Reading the result

The slopes are the regression of `y` on `x` in the population. The intercept has no asymptotic standard error because Theorem 1 covers the slopes only; use the bootstrap if you need one. In `fit$disease`, `thetaY` is the log odds ratio of disease per unit of `y`. When it is clearly different from zero, as here (true value 0.5), the case–control sampling distorts the naive regression and the correction matters. When it is close to zero, the outcome carries no information about the disease beyond the covariates, and the different analyses agree. Check `fit$converged` before using an estimate.

#### Confidence intervals

There is no `confint()` method; build Wald intervals from the coefficients and `vcov`:

```r
beta <- fit$coefficients[-1]
seBeta <- sqrt(diag(fit$vcov))
cbind(estimate = beta, lower = beta - 1.96 * seBeta,
    upper = beta + 1.96 * seBeta)
#>   estimate     lower    upper
#> x 1.135008 0.8173967 1.452619
fit$disease
#>      kappa     theta0     thetaY          x 
#> -0.6319978 -5.1890209  0.4436911  0.5102042
```

#### Bootstrap

Set `B` to resample cases and controls separately and refit. The result gains a `Boot SE` column that includes the intercept, and the replicates are kept in `fit$bootstrap`. The bootstrap runs in a single process and costs `B` refits; see [Computational cost](#computational-cost).

```r
set.seed(1)
fitBoot <- secondaryFit(cc$y, cc$x, cc$d, prevalence = cc$prevalence, B = 200)
fitBoot
#> Secondary regression from case-control data (known prevalence 0.01045)
#> Controls: 200  Cases: 200 
#>                Estimate        SE    Boot SE
#> (Intercept) -0.02133902        NA 0.09459294
#> x            1.13500778 0.1620465 0.15665382
```

#### Disease-only covariates (`z`)

Some covariates raise the risk of disease without acting on the outcome itself, for example a genetic risk score or a clinical risk factor that is unrelated to the lipid once `x` is given. Put them in `z`: they enter the disease model, which describes how the sampling distorts the data, but not the regression of `y`. A covariate that is related to `y` belongs in `x`.

```r
set.seed(1)
N <- 2e5
x <- runif(N)
z <- 0.8 * x + rnorm(N, sd = 0.5)       # raises the disease risk, not y
y <- x + rnorm(N)
d <- rbinom(N, 1, plogis(-4 + x + 0.5 * y + z))
keep <- c(sample(which(d == 1), 400), sample(which(d == 0), 400))
fitZ <- secondaryFit(y[keep], cbind(x = x[keep]), d[keep],
    z = cbind(z = z[keep]), prevalence = mean(d))
fitZ
#> Secondary regression from case-control data (known prevalence 0.078035)
#> Controls: 400  Cases: 400 
#>               Estimate        SE
#> (Intercept) 0.08920631        NA
#> x           0.95949249 0.1246234
round(fitZ$disease, 2)
#>  kappa theta0 thetaY      x      z 
#>  -1.53  -4.00   0.49   0.89   1.15
```

In the simulation summarised in [How much does it help?](#how-much-does-it-help), leaving `z` out changed the mean estimate only slightly (0.981 instead of 0.987), while the pooled regression gave 1.146.

#### Sensitivity to the prevalence

When the prevalence is uncertain, run the known-prevalence version over a plausible range and compare it with the rare-disease approximation. The true prevalence in this simulated cohort is 0.010.

```r
sens <- data.frame(prevalence = c(0.005, 0.01, 0.02, 0.05))
sens$slope <- vapply(sens$prevalence, function(p) {
    secondaryFit(cc$y, cc$x, cc$d, prevalence = p)$coefficients[["x"]]
}, numeric(1))
sens$slope <- round(sens$slope, 3)
sens
#>   prevalence slope
#> 1      0.005 1.132
#> 2      0.010 1.135
#> 3      0.020 1.140
#> 4      0.050 1.156
rare <- secondaryFit(cc$y, cc$x, cc$d)$coefficients[["x"]]
round(rare, 3)                      # rare-disease approximation
#> [1] 1.129
```

Across this ten-fold range of prevalences the slope moves by 0.024, against a standard error of 0.16. If your conclusions survive such a range, the uncertainty about the prevalence does not matter for them.

### Many features: `secondaryFitSE()`

```r
secondaryFitSE(se, case, covariates, diseaseCovariates = NULL, assay = 1L,
    prevalence = NULL, BPPARAM = BiocParallel::bpparam())
```

| Argument | Meaning |
|---|---|
| `se` | A `SummarizedExperiment`; features (lipids) in rows, samples in columns. |
| `case` | Name of the `colData` column with the case status, coded 0/1 or `FALSE`/`TRUE`. |
| `covariates` | Names of the `colData` columns used as `x`. Factors are expanded with `model.matrix()`, so a factor `sex` gives a column `sexM`. |
| `diseaseCovariates` | Optional names of `colData` columns that enter the disease model only (`z`). |
| `assay` | Assay name or index. |
| `prevalence` | As in `secondaryFit()`. |
| `BPPARAM` | A `BiocParallelParam` object, for example `MulticoreParam(4)` or `SerialParam()`. |

Every row of the assay is analysed in turn as the secondary outcome. The result is a `DataFrame` with one row per feature and covariate term, with columns `feature`, `term`, `estimate`, `se` (asymptotic), `statistic` (Wald z), `pvalue`, `nControls`, `nCases` and `converged`. The p-values are not adjusted for the number of features.

```r
library(SummarizedExperiment)
set.seed(1)
N <- 1e5
bmi <- runif(N)
sex <- factor(sample(c("F", "M"), N, replace = TRUE))
lipids <- rbind(
    "PC 34:1" = bmi + 0.3 * (sex == "M") + rnorm(N),
    "PE 36:2" = 0.5 * bmi + rnorm(N),
    "TG 52:2" = rnorm(N))
status <- rbinom(N, 1, plogis(-5 + bmi + 0.5 * lipids["PC 34:1", ]))
idx <- c(sample(which(status == 1), 150), sample(which(status == 0), 150))
se <- SummarizedExperiment(
    assays = list(lipid = lipids[, idx]),
    colData = DataFrame(status = status[idx], bmi = bmi[idx], sex = sex[idx]))

res <- secondaryFitSE(se, case = "status", covariates = c("bmi", "sex"),
    BPPARAM = BiocParallel::SerialParam())
res <- as.data.frame(res)
res$padj <- p.adjust(res$pvalue, method = "BH")
res[, c("feature", "term", "estimate", "se", "pvalue", "padj", "nCases")]
#>   feature term   estimate        se       pvalue         padj nCases
#> 1 PC 34:1  bmi 1.31827622 0.1932618 9.028753e-12 5.417252e-11    150
#> 2 PC 34:1 sexM 0.19619982 0.1109494 7.699870e-02 1.539974e-01    150
#> 3 PE 36:2  bmi 0.55872006 0.1915367 3.533706e-03 1.060112e-02    150
#> 4 PE 36:2 sexM 0.02378292 0.1096618 8.283057e-01 8.283057e-01    150
#> 5 TG 52:2  bmi 0.16135363 0.1998045 4.193454e-01 6.290180e-01    150
#> 6 TG 52:2 sexM 0.02538529 0.1119951 8.206848e-01 8.283057e-01    150
```

Samples with a missing value in the feature, the case status or a covariate are dropped for that feature only, and `nControls` and `nCases` report the numbers actually used. A feature that cannot be fitted gets `NA` estimates and `converged = FALSE` instead of stopping the run. `secondaryFitSE()` reports asymptotic standard errors only; run `secondaryFit(..., B = 200)` on the features you select if you want bootstrap standard errors.

Put the abundances on a log scale before the analysis (the PROMIS validation used the natural log of the signal divided by the total signal): the model needs errors whose spread does not depend on the covariates, which is more plausible on the log scale than for raw intensities.

### Computational cost

The method compares every sample with every other sample, so it builds an n × n weight matrix: time grows a little faster than the square of the sample size n (cases plus controls), and for larger samples memory quadruples each time n doubles. The table shows one fit with its asymptotic standard error, one covariate and equal numbers of cases and controls, measured on a 2-core cloud machine with R 4.3.3. Timings vary from run to run and between machines.

| Samples (n) | Known prevalence | Rare disease | Extra memory |
|---|---|---|---|
| 200 | 0.08 s | 0.05 s | 33 MB |
| 400 | 0.27 s | 0.18 s | 40 MB |
| 800 | 1.4 s | 0.9 s | 71 MB |
| 1,600 | 5.3 s | 3.6 s | 271 MB |
| 3,200 | 26 s | 17 s | 1.0 GB |
| 6,400 | 117 s | 88 s | 3.9 GB |

More covariates cost more: at n = 800 a fit with three covariates took about 1.7 times as long as one with a single covariate, and a fit with five covariates about 2.4 times. A bootstrap replicate takes about 0.14 s at n = 400 and 0.6 s at n = 800, so `B = 200` takes roughly 30 s and 2 minutes.

`secondaryFitSE()` fits one feature after another, so 365 lipids on 800 samples with three covariates take roughly 10–15 minutes in a single process. Spread the features over several processes with `BPPARAM`; the fits use no random numbers, so the back end does not change the results.

## Assumptions and limitations

| Assumption | In practice | How to look |
|---|---|---|
| Sampling on disease status | Cases and controls were drawn separately from the same source population. | The study design. |
| Linear mean, independent errors | `y = α + xβ + ε`, with `ε` independent of `x` and `z` and otherwise of any distribution. The spread of `y` around the regression line does not change with the covariates. | Plot the residuals of a controls-only fit against each covariate. |
| Logistic disease model | The log odds of disease are linear in `y`, `x` and `z`. | Fit `glm(d ~ y + x)` and add terms to `x` or `z` where there is curvature. |
| `z` unrelated to `y` given `x` | Covariates in `z` act on disease risk only. | Regress `y` on `x` and `z` in the controls; `z` should add nothing. |
| Rare disease or known prevalence | The rare-disease version needs about 1% or less; the known-prevalence version needs the right prevalence. | [Sensitivity to the prevalence](#sensitivity-to-the-prevalence). |

What the validation showed, beyond the assumptions above:

- **Skewed errors and strong dependence of disease on the outcome.** With right-skewed (gamma) errors and `thetaY` of 0.25 or more, we did not reproduce the efficiency gain reported in the paper: with 500 cases and 500 controls the mean squared error was about the same as for the controls-only regression at `thetaY` = 0.25, and larger at `thetaY` = 0.5 (2.3 to 3.6 times larger, depending on the version). The rare-disease version was also biased there (mean 0.835 for a true slope of 1), because the approximation fails when some cases have a high risk; the known-prevalence version was not (mean 0.979). We could not find the cause of the difference with the paper.
- **A misspecified model.** In an NHANES run with a linear specification that ignored curvature in BMI and age, the known-prevalence version was biased by 13.9% for BMI and its intervals covered 0.78 of the time, while inverse-probability weighting, which needs less modelling, was off by 2.0% with coverage 0.955. Check the model, and compare with the controls-only regression.
- **Small samples.** With 150 cases and 150 controls and normal errors, the nominal 95% intervals covered 0.91–0.94 of the time in the paper's design, a little below the nominal level.

Not implemented: the frequency-matched (stratified) weighting of section 4.2 of the paper, individually matched designs, non-linear mean models, binary or censored outcomes, the M-estimator score of remark 1 of the paper, and an asymptotic standard error for the intercept. The asymptotic standard error is this package's own plug-in of Theorem 1 of the paper; it was checked against the bootstrap and the Monte Carlo standard deviation.

## Validation

Scripts, logs and the full tables are in [`dev/`](dev); [`dev/validation.md`](dev/validation.md) holds the commands. In short:

1. **Replication of the paper's simulations** (Tables 1 and 2 of Wei et al., rare disease, 150 or 500 cases and as many controls). With normal errors, and with skewed errors when the disease does not depend on the outcome, the means, standard deviations, coverage and efficiency agree with the paper, using 150–200 data sets instead of 1,000. In those settings the asymptotic standard error matches the Monte Carlo standard deviation within about 10%. The exception is described under [limitations](#assumptions-and-limitations).
2. **Disease-only covariates**, an extension of the paper's setting that this package adds: a simulation with 200 data sets showed an estimate with no visible bias and an asymptotic standard error that matches the Monte Carlo standard deviation (see [How much does it help?](#how-much-does-it-help)).
3. **Real data with a known truth.** The whole study population is taken as the truth, and 400 cases and 400 controls are drawn from it repeatedly: NHANES adults (HDL cholesterol, diabetes) and the PROMIS lipidomics study (MetaboLights MTBLS4461, 365 lipids, diabetes). The scripts are in `dev/examples/`.

## Documentation

- Function help: `?secondaryFit` and `?secondaryFitSE`.
- Vignette: `vignette("secondaryCC")` after installing with `build_vignettes = TRUE`.
- [`dev/method_spec.md`](dev/method_spec.md): the method, equation by equation, as implemented.
- [`dev/explainer/`](dev/explainer): an illustrated explainer in Traditional Chinese (HTML; download it and open it in a browser).

Further reading: Ma Y, Carroll RJ (2016), Semiparametric estimation in the secondary analysis of case–control studies, *J R Stat Soc B* 78:127–151; Tchetgen Tchetgen EJ (2014), A general regression framework for a secondary outcome in case–control studies, *Biostatistics* 15:117–128; Prentice RL, Pyke R (1979), Logistic disease incidence models and case–control studies, *Biometrika* 66:403–411.

## Citation

If you use secondaryCC, please cite the paper that introduced the method and state the package version (`packageVersion("secondaryCC")`):

> Wei J, Carroll RJ, Müller UU, Van Keilegom I, Chatterjee N (2013). Robust estimation for homoscedastic regression in the secondary analysis of case–control data. *Journal of the Royal Statistical Society: Series B* 75(1):185–206. doi:[10.1111/j.1467-9868.2012.01052.x](https://doi.org/10.1111/j.1467-9868.2012.01052.x)

## License and feedback

Artistic License 2.0. Please report bugs and questions as [GitHub issues](https://github.com/MartinChiaHsinLiu/secondaryCC/issues).
