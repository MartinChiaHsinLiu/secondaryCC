# secondaryCC: validation log

## 1. Replication of Tables 1 and 2 of the paper (2026-12-04)

Design as in section 5 of Wei et al. (2013); see dev/method_spec.md. Errors
are N(0, 1) or a centred and scaled gamma with shape 0.4 (right-skewed).
Commands (run from the package folder, RNG L'Ecuyer-CMRG, seed 20261204):

    Rscript dev/simulation.R 200 150 2            # dev/simulation_n150.csv
    Rscript dev/simulation.R 150 500 2 1,2        # Table 1, settings 1-2
    Rscript dev/simulation.R 150 500 2 3,4,5,6    # Table 1, settings 3-6

The two Table 1 chunks were merged into dev/simulation_n500.csv. The paper
used 1000 data sets; we used 150 (n = 500 per group) and 200 (n = 150).

Rare-disease estimator (the paper's "Robust", asymptotic SE). Each cell:
mean / sd / mean estimated SE / 95% coverage / MSE efficiency vs controls.

| n per group | error | thetaY | secondaryCC | paper |
|---|---|---|---|---|
| 500 | normal | 0 | 1.001 / .107 / .111 / .973 / 1.76 | 1.001 / .119 / .121 / .965 / 1.54 |
| 500 | normal | 0.25 | 0.992 / .101 / .112 / .980 / 2.06 | 0.990 / .117 / .119 / .958 / 1.72 |
| 500 | normal | 0.5 | 0.981 / .111 / .113 / .967 / 1.78 | 0.989 / .117 / .120 / .948 / 1.70 |
| 500 | gamma | 0 | 0.996 / .119 / .111 / .920 / 1.79 | 1.003 / .120 / .121 / .944 / 1.67 |
| 500 | gamma | 0.25 | 0.997 / .154 / .146 / .940 / 1.08 | 0.993 / .120 / .123 / .947 / 1.64 |
| 500 | gamma | 0.5 | 0.835 / .207 / .196 / .853 / 0.27 | 1.024 / .147 / .149 / .957 / 0.94 |
| 150 | normal | 0 | 0.983 / .220 / .201 / .910 / 1.81 | 1.005 / .233 / .230 / .965 / 1.51 |
| 150 | normal | 0.25 | 0.975 / .215 / .203 / .935 / 1.80 | 0.983 / .220 / .227 / .968 / 1.86 |
| 150 | normal | 0.5 | 0.991 / .208 / .204 / .940 / 1.70 | 0.974 / .222 / .235 / .973 / 1.60 |
| 150 | gamma | 0 | 0.984 / .206 / .199 / .940 / 1.81 | 1.019 / .236 / .230 / .959 / 1.53 |
| 150 | gamma | 0.25 | 1.022 / .274 / .259 / .945 / 1.04 | 0.974 / .223 / .232 / .968 / 1.55 |
| 150 | gamma | 0.5 | 0.862 / .372 / .353 / .940 / 0.45 | 1.006 / .295 / .311 / .969 / 0.81 |

Known-prevalence estimator, gamma errors, thetaY = 0.5: mean 0.979 (n =
500) and 1.024 (n = 150), i.e. unbiased, but with the same large SD.

Controls-only and pooled ("All") least squares agree with the paper in every
setting, e.g. pooled OLS for gamma errors, thetaY = 0.5, n = 500: 1.301 in
300 extra data sets vs 1.297 in the paper (left-skewed errors would give
1.103), so the data-generating process matches.

## 2. Findings

- Normal errors, and gamma errors with thetaY = 0: means agree with the
  paper; the asymptotic SE (Theorem 1, our plug-in) matches the Monte Carlo
  SD within about 10% and coverage is close to nominal. Our SDs are slightly
  smaller than the paper's.
- Gamma errors with thetaY >= 0.25: not reproduced. Our SD is larger (no
  efficiency gain over controls-only least squares), and at thetaY = 0.5 the
  rare-disease version is biased (0.835 at n = 500).
- Diagnostics for these settings: with a right-skewed error the cases come
  from the long right tail. At thetaY = 0.5, 10% of cases have
  pr(D = 1 | Y, X) > 0.1 (mean 0.046), so the rare-disease approximation is
  violated; the known-prevalence version removes the bias. The residual
  variance among cases is about 2.7 (thetaY = 0.25) and 23 (thetaY = 0.5)
  times that of the controls, so the least-squares score gains little from
  the cases. Every replicate converged to a unique root of Q on [-1, 3], so
  the root-finder is not the cause.
- We could not find why the paper's Robust column is better in these
  settings. Possibilities: an unreported detail of their implementation
  (for example an M-estimator score, Remark 1) or of their simulation.

## 3. Asymptotic vs bootstrap SE on one data set

n = 500 per group, normal errors, thetaY = 0.5, B = 200: slope SE 0.108
(asymptotic) vs 0.113 (bootstrap) for the rare-disease version, 0.108 vs
0.110 for the known-prevalence version. One fit with the asymptotic SE takes
about 1.2 s at n = 1000; the bootstrap with B = 200 about 2.7 min.

## 4. Superseded first run

The first run (dev/simulation.R before 2026-12-04 09:30) used Exp(1) - 1
errors instead of the paper's shape-0.4 gamma. Its output files
(dev/simulation_results.csv, dev/simulation_150.log) are obsolete and can
be deleted.

## 5. Disease-only covariates z (2026-12-05)

`Rscript dev/z_simulation.R 200 2` (seed 20261205; output
dev/z_simulation.rds). Population of 10^6: x ~ U(0, 1), z = 0.8 x +
N(0, 0.5^2), y = x + N(0, 1), logit pr(D = 1) = -4 + x + 0.5 y + z
(prevalence 7.8%). 400 cases + 400 controls, 200 draws, known-prevalence
version. Truth: slope 1.

| method | mean | bias (MC SE) | SD | mean SE | 95% coverage |
|---|---|---|---|---|---|
| secondaryCC with z | 0.987 | -0.013 (0.009) | 0.124 | 0.125 | 0.945 |
| secondaryCC without z | 0.981 | -0.019 (0.009) | 0.124 | 0.124 | 0.940 |
| pooled least squares | 1.146 | 0.146 (0.009) | 0.126 | 0.125 | 0.810 |

With z the estimator is unbiased and its asymptotic SE matches the SD.

## 6. Real-data example: NHANES (2026-12-05)

`Rscript dev/examples/nhanes_example.R <quadratic|linear> 200 2` (seed
20261205). Source population: NHANESraw adults >= 20 y with diabetes, HDL
and BMI (n = 10,481; 1,458 with diabetes, 13.9%); y = log HDL; truth =
least squares in the whole population; 400 cases + 400 controls, 200
draws, no failures. Methods: pooled, controls-only, IPW (weights pi_d/n_d,
stratified sandwich SE), rare-disease and known-prevalence secondaryCC.

- Quadratic specification (x: centred log BMI and its square, female, age;
  z = centred age^2): known-prevalence version relative bias -10% (age),
  +3.2% (log BMI), +8.7% (log BMI^2), -1.9% (female), all below 0.34 of
  the SD, coverage 0.945-0.98; MSE 1.21-1.84 times smaller than IPW.
  Pooled: age -35%, coverage 0.81. Rare-disease version: log BMI +8.5%,
  coverage 0.875. IPW: |relative bias| <= 4.7%, coverage 0.92-0.965.
- Linear specification (x: BMI, female, age; no z): known-prevalence
  version BMI +13.9% with coverage 0.78; IPW BMI -2.0%, coverage 0.955.
- Population checks: extra disease-model terms (log HDL^2, female x age,
  log BMI x age) not needed (LRT p = 0.43); age^2 barely affects log HDL
  given x (R^2 +0.0003); |residual| rises with age (about +0.022 over
  20-80 y; mean 0.20), i.e. homoscedasticity holds only approximately.

## 7. Real-data example: PROMIS lipidomics (2026-12-05)

Data: MetaboLights MTBLS4461 (s_, a_, i_ and m_ files in
~/Git/case/JRSSB/data/). `Rscript dev/examples/promis_example.R <data dir>
part1 2` and `... part2 200 2` (seed 20261205). Source population: 4,212
PROMIS participants (controls of the MI study) with sex, age, diabetes and
lipid data; diabetes 1,609 (38.2%); 365 lipid features (<= 5% missing,
identical peaks merged). y = lipid (ln of signal / total signal); x = age
(decades from 54), age^2, female; truth = population least squares; 400
with and 400 without diabetes per sample.

- Part 1 (one sample, 365 lipids): RMSE over lipids, female coefficient:
  known-prevalence 0.035, pooled 0.035, rare 0.034, IPW 0.038,
  controls-only 0.063 (age: 0.026, 0.026, 0.027, 0.029, 0.041). Median SE
  ratio to known-prevalence: controls 1.33-1.45, IPW 1.00-1.06, pooled
  about 1.02-1.07.
- Part 2 (200 draws; TG 54:2, TG 52:2, SM 42:4, PC O-34:3 / PE P-37:2,
  the lipids most associated with diabetes): bias / SD for the female
  coefficient: controls-only -0.76 to +0.74, pooled and known-prevalence
  -0.31 to +0.22, IPW -0.06 to +0.14; age: rare-disease -0.44 to +0.43.
  Coverage 94-99.5% for all methods; every method's mean SE exceeds the
  Monte Carlo SD (ratio 1.00-1.34), probably partly because each draw
  takes a large share of a finite population.
- Interpretation: with a common disease and 1:1 sampling the cases are only
  mildly oversampled, so the pooled analysis is nearly unbiased and IPW
  nearly as efficient; secondaryCC mainly gains over controls-only.

