# secondaryCC

**Robust secondary regression for case–control omics data**

English · [繁體中文](https://github.com/MartinChiaHsinLiu/secondaryCC/blob/dev-materials/README.zh-TW.md)

A case–control study is often reused to ask a question that is not about the disease itself, for example *how does each lipid change with age, sex or BMI?* A regression on the case–control sample then gives biased answers when the measurement still predicts the disease after accounting for the covariates and cases and controls differ in those covariates, because the cases were sampled on purpose. **secondaryCC** estimates the population regression of a continuous *secondary outcome* (a lipid, a metabolite or any other quantitative omics feature) on covariates, using both cases and controls and without assuming a distribution for the regression errors.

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

You have a case–control sample, say 400 people with a disease and 400 without, and an omics measurement for each participant. The study was built to compare cases with controls. Now you want to describe the *population* the sample came from: how a lipid depends on age, sex, BMI or a genotype. That lipid is the secondary outcome. Throughout, D denotes the disease status (`d`: 1 for cases, 0 for controls), Y the secondary outcome (`y`) and X the covariates (`x`), as in the paper and in the function arguments.

The sample is not a random draw from the population. Cases are over-represented, and when the lipid still predicts the disease after accounting for the covariates and cases and controls differ in those covariates, its relationship with the covariates inside the sample differs from the one in the population. The usual analyses each have a cost:

| Analysis | Data used | Issue |
|---|---|---|
| Ordinary regression on all samples ("pooled") | cases and controls | biased when the outcome still predicts the disease after accounting for the covariates and cases and controls differ in the covariates |
| Ordinary regression on the controls only | controls | roughly valid when the disease is rare, but the cases are thrown away, so estimates are less precise |
| **secondaryCC** | cases and controls, re-weighted | corrects for the sampling and uses every sample |

### Why a correction is needed

**The study and the question.** Wei et al. (2013) illustrate the method with a case–control study of prostate cancer (749 cases and 781 controls). The study was designed to test whether vitamin D biomarkers and genetic variants in the vitamin D pathway are associated with the risk of prostate cancer. The authors used the same participants to ask a different question: do variants in the vitamin D receptor (*VDR*) gene influence the serum level of 25(OH)D?

In the notation of the paper and of this package, D is the case status (prostate cancer, the disease status the study sampled on), Y is serum 25(OH)D (a continuous outcome), and X is one SNP (0, 1 or 2 copies of the variant allele) together with age groups.

**In one sentence.** To collect enough cases, a case–control study includes cases at a much higher proportion than they have in the population. If the cases differ from the controls in both Y and X, a regression of Y on X in the sample is distorted by this excess of cases. secondaryCC first estimates how the disease depends on Y and X, uses that to give each participant the weight that person would carry in the population, and then estimates the regression of Y on X in the re-weighted sample. The rest of this section follows the example step by step.

**How the people were sampled.** A case–control study samples on D: cases are found first, and the controls are drawn from people without prostate cancer. The paper does not give the size of the source population or the prevalence, so here is a made-up example: the source population has 1,000,000 men, 1% of whom (10,000) have prostate cancer.

| | Population (assumed) | Sampled | Fraction sampled | Each sampled person stands for |
|---|---|---|---|---|
| Cases | 10,000 | 749 | about 7.5% | about 13 people |
| Controls | 990,000 | 781 | about 0.08% | about 1,270 people |
| Share of cases | 1% | 49% | — | back to 1% after weighting |

A case is about 95 times as likely to be sampled as a control, so cases make up almost half of the sample but only 1% of the population. The size of the population is there only to make the arithmetic easy; what matters is how many cases and controls were sampled, and that cases are 1% of the population.

**Why the pooled analysis is biased.** The bias arises because the cases are related to both Y and X, and the sampling multiplies their share in the sample. The numbers below are made up, and exaggerated to make the mechanism visible; they are not the data of the paper:

- Suppose the SNP has no effect at all on 25(OH)D, so the true slope is 0. (The paper cites earlier work that considers an effect of *VDR* variants on 25(OH)D unlikely, so this is not far-fetched.)
- Carriers of the variant are more likely to have prostate cancer: 30% of the controls and 45% of the cases carry it.
- People with a lower 25(OH)D are also more likely to have prostate cancer: on the log scale the cases average 0.3 below the controls, whatever their genotype.

In a sample of 749 cases and 781 controls:

1. Among carriers, 59% are cases; among non-carriers, only 43% are.
2. Cases have lower 25(OH)D, so the cases pull the average of the carriers down more: by about 0.3 × (0.59 − 0.43) ≈ 0.05.
3. A pooled regression therefore finds lower 25(OH)D in carriers, as if the SNP lowered it. The cases cause this, not the SNP.

In the real population the cases are only 1%: 1.5% of the carriers and 0.8% of the non-carriers are cases, and the averages of the two groups differ by only about 0.3 × (0.015 − 0.008) ≈ 0.002, practically 0. So the sampling causes the bias: it raises the share of cases from 1% to almost half, which magnifies the association of cases with Y and X more than twentyfold and mixes it into the relationship between Y and X. (This is a simplified calculation to show the mechanism, not an exact derivation.)

**When the problem does not arise.** The bias needs two conditions at once: (1) among people with the same X, Y still predicts the disease (`thetaY` is not 0), and (2) cases and controls differ in X. The two questions the original study wanted to answer, whether 25(OH)D is associated with prostate cancer and whether the genetic variants are, correspond to these two conditions, and one does not know beforehand whether they hold. If one condition fails (for example `thetaY` = 0), the pooled analysis is roughly fine; the simulations in the paper agree: with `thetaY` = 0 the pooled analysis has no problem (Table 1 of the paper).

**What about the controls only?** The controls are drawn from people without the disease; when the disease is rare, their relationship between Y and X is close to the population's, so a regression on the 781 controls is valid. But it discards the 749 cases, almost half of the participants.

**What secondaryCC corrects, and how.** It corrects the part of the sample that counts the cases too much: each participant gets back the weight he or she has in the population. In concept there are three steps, shown with the example above:

1. Estimate the disease model. A logistic regression of D on Y and X in the sample describes how the disease depends on Y and X (`thetaY` and so on). Case–control sampling distorts only the intercept of this regression, not the slopes; the intercept is restored with the prevalence in the source population (which can be skipped when the disease is rare). This step tells the method why cases and controls differ in Y and X.
2. Give each participant a weight that is roughly the inverse of the chance of being sampled. Cases had a high chance, so their weight is small; controls had a low chance, so their weight is large. In the made-up numbers above each case stands for about 13 people of the population and each control for about 1,270; after weighting, the cases are 1% again and the controls 99%.
3. Under these weights, solve the estimating equation of the paper (which uses the assumption that the error is independent of X) to obtain the population regression of Y on X.

Back to the SNP: after weighting, the cases are 1% and the averages of carriers and non-carriers differ by only about 0.002, so the estimate returns to the true value 0. The actual method is more involved than this description: the estimating equation of the paper weights every pair of participants (this is why an n × n weight matrix is needed, see [Computational cost](#computational-cost)), and the weights also use the disease model, so they differ from person to person. This is only the idea.

**Who chooses `thetaY`?** Nobody does: it is not set by the user. `thetaY` is a property of the data: among people with the same X, each unit increase in Y multiplies the odds of disease by some factor, and `thetaY` is the logarithm of that factor. `thetaY` = 0 means that Y is unrelated to the disease; `thetaY` = 0.5 means that each unit increase in Y multiplies the odds by about 1.65. secondaryCC estimates it from the data, and you find it in `fit$disease["thetaY"]`. The simulations of the paper set it to 0, 0.25 and 0.5 because in a simulation the authors choose the truth, to see how the methods behave at different strengths; it is not a parameter for the user to choose.

You do not need to know `thetaY` beforehand, nor to run the analysis with several values and compare. That is the reason to use the method: with normal errors it has little bias at `thetaY` = 0 and 0.5 (Table 1 of the paper: mean estimates of 1.001 and 0.989 for a true value of 1; for the limits with skewed errors and larger `thetaY` see [Assumptions and limitations](#assumptions-and-limitations)), whereas the pooled analysis is reliable only when `thetaY` is close to 0. It is still a good idea to compare the secondaryCC result with a regression on the controls only, as a check.

**A simulation of the three approaches.** To see the difference described above, we turned the example into a simulation. The numbers used in the simulation are assumed and are not the data of the paper; the script is [`dev/snp_simulation.R`](https://github.com/MartinChiaHsinLiu/secondaryCC/blob/dev-materials/dev/snp_simulation.R) and the result of every study is in [`dev/snp_simulation.csv`](https://github.com/MartinChiaHsinLiu/secondaryCC/blob/dev-materials/dev/snp_simulation.csv), both on the `dev-materials` branch.

- The population: 1,000,000 men with a disease prevalence of 1%; 30% of them carry the variant allele. The standard deviation of log 25(OH)D is 0.3.
- The truth: the SNP has no effect on 25(OH)D at all, so the difference between the mean log 25(OH)D of carriers and of non-carriers is 0. This is what we want to estimate.
- How the disease depends on them: carriers have 1.91 times the odds of disease of non-carriers, and each additional standard deviation (0.3) of log 25(OH)D multiplies the odds by 0.37, that is `thetaY` = −1 / 0.3 ≈ −3.33 per unit. This is close to the made-up numbers above: about 44% of the cases carry the variant (45% above), and the log 25(OH)D of the cases averages about 0.29 below that of the controls (0.3 above).
- Each study: sample 749 cases and 781 controls on D (the numbers of the example in the paper), estimate that difference in three ways and test at the 5% level whether it is 0: pooled (an ordinary regression on all 1,530 people), controls only (an ordinary regression on the 781 controls), and secondaryCC (`prevalence = 0.01`).
- Repeat this 200 times, each time generating the population and drawing the sample anew.

| Method | Estimated difference, mean of 200 studies (truth 0) | SD over the 200 studies | Share with p < 0.05 (the truth is no effect, so about 5% is expected) |
|---|---|---|---|
| Pooled | −0.0434 | 0.0174 | 67.0% |
| Controls only | 0.0034 | 0.0229 | 7.5% |
| secondaryCC | 0.0001 | 0.0156 | 6.0% |

On average the pooled analysis estimates −0.0434: carriers seem to have about 4% lower 25(OH)D, and 67% of the studies claim that the SNP has an effect, although it has none. This is the bias described above, and its size is close to that of the simplified calculation (about 0.05). The controls only and secondaryCC both average close to the true 0, and both claim an effect in a share of studies close to 5% (these are proportions over 200 studies, with a sampling error of about ±3 percentage points). The 0.0034 of the controls only is slightly above 0 because a prevalence of 1% is not zero: the controls lack the cases, which leaves a small bias of about 0.002 (like the 0.002 in the calculation above, it comes from the 1% of cases), far below the standard deviation of 0.0229.

Of these two, secondaryCC is the more precise: its standard deviation is about 32% smaller than that of the controls only, because it also uses the 749 cases, and its average standard error (0.0160) is close to the actual standard deviation (0.0156). `thetaY` and the disease coefficient of the SNP, `thetaG`, are estimated by secondaryCC from the data; over the 200 studies they average −3.34 (truth −3.33) and 0.651 (truth 0.647), so you do not need to know them beforehand.

This is a small simulation designed to illustrate the point, not a formal validation of the package (see [Validation](#validation)). Its setting is also simple: 25(OH)D is normal, the disease model has exactly the form that secondaryCC assumes, and the prevalence is known and correct. It shows where the bias comes from and what the correction achieves under ideal conditions; it does not cover every situation. For the effect of a wrong prevalence see [Sensitivity to the prevalence](#sensitivity-to-the-prevalence), and for other limits see [Assumptions and limitations](#assumptions-and-limitations).

**The results reported in the paper.** None of the three SNPs is significant, and both methods reach the same conclusion; but the 95% confidence intervals of the method of the paper (the method that secondaryCC implements) are 23% to 35% shorter than those from the controls only (computed from the intervals in Table 3 of the paper). The paper takes the square of the ratio of the interval lengths as the efficiency: 1.68, 2.36 and 2.25 for the three SNPs, which it reads as gains in efficiency of 68%, 136% and 125%. These are the results reported in the paper; this package does not have the data and cannot reproduce them.

### The sampling assumption

The method makes one assumption about **how the data were sampled**:

> Cases and controls were drawn separately and at random from the same source population, according to the disease status D only. Whether a person was sampled depends on D and not on Y or X.

This is the sampling design of the paper (Section 2.2). It matters because the method works out each person's chance of being sampled and re-weights accordingly; if the sampling was different, those chances are wrong and the correction does not hold. The assumption cannot be verified from the data alone; it has to come from the design of the study. Common ways in which it is violated:

- **Matching.** The controls were chosen to match the cases on age, sex or other variables. Individual matching and the frequency matching of Section 4.2 of the paper are not implemented.
- **Controls from a different population.** For example, the cases come from a hospital and the controls are healthy volunteers recruited separately, so the two groups have different source populations.
- **Sampling that depends on Y or X.** For example, only the controls taking lipid-lowering drugs were excluded and the cases were not, or samples below the detection limit (and therefore without a Y value) were dropped.

To check, read the Methods of the original study: how the participants were recruited, where they came from, the inclusion and exclusion criteria, and whether there was matching. For your own or a collaborator's study you already know this; for public data see [Using public case-control data](#using-public-case-control-data).

### Two scenarios

The method and its assumptions are the same in both scenarios. What differs is whether you can confirm the sampling assumption directly, and where the prevalence and the variables come from.

| | Scenario 1: your own (or a collaborator's) case–control data | Scenario 2: someone else's public case–control data |
|---|---|---|
| Sampling design | you can confirm it directly | you can only infer it from the publication; if it is not stated, you cannot confirm it |
| Prevalence | you know the source population, so you know where to look for the number | first work out the source population from the publication; if you cannot find a number, do a sensitivity analysis |
| Variables | D, Y and X are what the study collected | only what was released; X happens to be there, and Y may have been processed by the authors |
| Who the result describes | the source population you know | the source population of the original study; be cautious if the controls were recruited separately |
| What needs most attention | whether the model fits (linear, constant spread), not using the proportion of cases in the sample as the prevalence, and X not almost determining D | first verify the premise (sampling on D only, no matching, cases and controls from the same source), and only then do the checks in the left column |

The example of the paper (see [Why a correction is needed](#why-a-correction-is-needed)) and the validation of this package both belong to scenario 1. Scenario 2 uses the same method, but whether the sampling design meets the assumption (cases and controls drawn separately and at random from the same source population, according to the disease status only) is for you to verify; the next section shows how.

### Using public case-control data

This is scenario 2: you want to study the relationship between **Y and X**, but your data come from a public case–control study that investigated **Y and D**, and the dataset happens to record the clinical factor **X** as well.

| Your question | In secondaryCC | Example |
|---|---|---|
| Y: what you want to study; continuous, the outcome of the regression | `y` (usually log-transformed) | the abundance of a lipid |
| D: the disease status the original study sampled on, 0 or 1 | `d` | 1 for patients, 0 for controls |
| X: the clinical factors whose relationship with Y you want to know | `x` (one or several) | age, BMI, sex |

secondaryCC answers this question: in the source population of the original study, how does Y change with X (Y ~ X)?

Why not simply regress Y on X in the whole dataset? The original study examined the relationship between Y and D, and its sample was drawn on D. If Y still predicts D after accounting for X (`thetaY` in `fit$disease` is not 0) and cases and controls differ in X (for example the cases are older), a regression on the whole sample is distorted by the sampling. secondaryCC uses cases and controls together and re-weights them to correct the distortion; for a worked example see [Why a correction is needed](#why-a-correction-is-needed).

#### First confirm how the original study sampled

| Your situation | What to do |
|---|---|
| The original study sampled on D: cases and controls drawn separately | Applicable; use secondaryCC. |
| What you want to study is the disease status itself (D and X) | This is an ordinary case–control analysis; use logistic regression (D on X); the odds ratios remain valid in a case–control design. |
| A cohort or a random sample: nobody was selected on D | Ordinary regression is enough. |
| Individual matching, or frequency matching on age, sex and so on | Not implemented yet. |
| Only summary statistics were released, with no participant-level data | It cannot be analysed. |

#### If it applies, check each of these

1. **The original study sampled on D only.** The method assumes that cases and controls were drawn separately and at random from the same source population, according to D only, so that being sampled has nothing to do with Y or X. Read the Methods of the original study to confirm this; pay particular attention to matching, to whether the controls were recruited separately, and to whether the inclusion and exclusion criteria relate to Y or X.
2. **Participant-level data.** Every participant needs Y, D and X, with no missing values in the rows used. Before taking the logarithm of Y, deal with zeros and NAs yourself (for example values below the detection limit).
3. **Y suits a linear regression.** Y (usually after a log transformation) is roughly linear in X, and the spread of the residuals does not change with X. Fit `lm()` on the controls and plot the residuals against each X to check.
4. **You know the prevalence of D, or D is rare.** The number to enter is the proportion of D in the *source population* of the original study, not the proportion of cases in the public dataset (a 1:1 study has 50%). When D is rare (about 1% or less) you can omit `prevalence`. If you cannot find a prevalence and D is not rare, take a plausible value from the original paper, a disease registry or public health statistics, and run a [sensitivity analysis](#sensitivity-to-the-prevalence).
5. **X must not almost determine D.** It is normal for X to be related to D, and the method puts X into the disease model; the problem arises only when X almost determines D, for example D is diabetes and X is the fasting glucose used to diagnose it. The disease model cannot then be estimated: you may see warnings, `fit$converged` may be `FALSE`, the coefficients in `fit$disease` may be implausibly large, or, with a known prevalence, you may get an error (for example `f() values at end points not of opposite sign`). The method does not apply in that case.

#### Interpreting the result

- The estimate describes the association between Y and X in the *source population* of the original study, not in the general population.
- The method assumes that cases and controls come from the same source population. If the controls were healthy volunteers recruited separately, this assumption does not hold and the result should be interpreted with caution.

#### Example

```r
library(secondaryCC)
## dat: one row per participant, with columns lipid (Y), status (D, 0 or 1),
## and age, bmi, sex (X)
x <- model.matrix(~ age + bmi + sex, data = dat)[, -1]    # factors become indicator columns
fit <- secondaryFit(y = log(dat$lipid), x = x, d = dat$status,
    prevalence = 0.05)    # illustrative value; omit this argument when D is rare
fit
## For comparison: a regression on the controls only (when D is rare the two
## should agree within sampling error)
coef(lm(log(lipid) ~ age + bmi + sex, data = dat, subset = status == 0))
```

How to read the output, confidence intervals and the bootstrap are described in [Usage](#usage); if you have many Y (for example every lipid of a lipidomics dataset), that section also shows how to analyse them one by one with `secondaryFitSE()`.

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

Missing values are not allowed in `y`, `x`, `d` or `z`; remove incomplete rows first. The function returns an S4 object of class `SecondaryFit` with these slots. Read them with `coef(fit)` (intercept and slopes), `vcov(fit)` (`type = "bootstrap"` for the bootstrap covariance matrix) or `fit$name`, for example `fit$disease`:

| Slot | Content |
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
| Sampling on disease status | Cases and controls were drawn separately from the same source population. | The study design; see [The sampling assumption](#the-sampling-assumption). |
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

Scripts, logs and the full tables are in [`dev/`](https://github.com/MartinChiaHsinLiu/secondaryCC/tree/dev-materials/dev) on the `dev-materials` branch; [`dev/validation.md`](https://github.com/MartinChiaHsinLiu/secondaryCC/blob/dev-materials/dev/validation.md) holds the commands. In short:

1. **Replication of the paper's simulations** (Tables 1 and 2 of Wei et al., rare disease, 150 or 500 cases and as many controls). With normal errors, and with skewed errors when the disease does not depend on the outcome, the means, standard deviations, coverage and efficiency agree with the paper, using 150–200 data sets instead of 1,000. In those settings the asymptotic standard error matches the Monte Carlo standard deviation within about 10%. The exception is described under [limitations](#assumptions-and-limitations).
2. **Disease-only covariates**, an extension of the paper's setting that this package adds: a simulation with 200 data sets showed an estimate with no visible bias and an asymptotic standard error that matches the Monte Carlo standard deviation (see [How much does it help?](#how-much-does-it-help)).
3. **Real data with a known truth.** The whole study population is taken as the truth, and 400 cases and 400 controls are drawn from it repeatedly: NHANES adults (HDL cholesterol, diabetes) and the PROMIS lipidomics study (MetaboLights MTBLS4461, 365 lipids, diabetes). The scripts are in `dev/examples/` on the `dev-materials` branch. One sample of the PROMIS data is in the package as `promisLipids`, and the vignette analyses it.

## Documentation

- Function help: `?secondaryFit`, `?secondaryFitSE` and `?SecondaryFit` (the result class); example data: `?promisLipids`.
- Vignette: `vignette("secondaryCC")` after installing with `build_vignettes = TRUE`.
- [`dev/method_spec.md`](https://github.com/MartinChiaHsinLiu/secondaryCC/blob/dev-materials/dev/method_spec.md) (`dev-materials` branch): the method, equation by equation, as implemented.
- [`dev/explainer/`](https://github.com/MartinChiaHsinLiu/secondaryCC/tree/dev-materials/dev/explainer) (`dev-materials` branch): an illustrated explainer in Traditional Chinese (HTML; download it and open it in a browser).

Further reading: Ma Y, Carroll RJ (2016), Semiparametric estimation in the secondary analysis of case–control studies, *J R Stat Soc B* 78:127–151; Tchetgen Tchetgen EJ (2014), A general regression framework for a secondary outcome in case–control studies, *Biostatistics* 15:117–128; Prentice RL, Pyke R (1979), Logistic disease incidence models and case–control studies, *Biometrika* 66:403–411.

## Citation

If you use secondaryCC, please cite the paper that introduced the method and state the package version (`packageVersion("secondaryCC")`):

> Wei J, Carroll RJ, Müller UU, Van Keilegom I, Chatterjee N (2013). Robust estimation for homoscedastic regression in the secondary analysis of case–control data. *Journal of the Royal Statistical Society: Series B* 75(1):185–206. doi:[10.1111/j.1467-9868.2012.01052.x](https://doi.org/10.1111/j.1467-9868.2012.01052.x)

## License and feedback

Artistic License 2.0. Please report bugs and questions as [GitHub issues](https://github.com/MartinChiaHsinLiu/secondaryCC/issues).
