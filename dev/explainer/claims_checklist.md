# Claims used in the explainer, with their source

Paper: Wei J, Carroll RJ, Müller UU, Van Keilegom I, Chatterjee N (2013).
JRSS-B 75(1):185-206, doi:10.1111/j.1467-9868.2012.01052.x (journal pages).
Supplement: "Supplemental material ..." sections S.1-S.4.
Status column: OK = re-read in the PDF on 2026-12-05.

| # | Claim | Source | Status |
|---|---|---|---|
| C1 | Primary analysis relates D to (Y, X); secondary analysis studies the covariates among themselves; case-control sampling changes the regression of Y on X | Summary, p. 185 | OK |
| C2 | Motivation: SNP effects on secondary traits such as smoking in genetic epidemiology | p. 186 | OK |
| C3 | Controls-only is regarded as model robust when the disease is rare; adding cases can raise efficiency if the sampling is adjusted for | p. 186 | OK |
| C4 | If Y predicts D, model (1) does not hold in the case-control sample | p. 186 | OK |
| C5 | Model (1): Y = alpha + mu(X, beta) + eps, eps mean 0, independent of X, distribution unspecified | eq. (1), p. 186 | OK |
| C6 | Disease model (2) logistic with m(Y, X, theta1) a known function | eq. (2), p. 187 | OK |
| C7 | kappa = theta0 + log(n1/n0) - log(pi1/pi0); logistic regression of D on (Y, X) estimates kappa and theta1 but not theta0 | p. 187; step (a) p. 188-189 | OK |
| C8 | Population-based case-control: separate random samples within D = 1 and D = 0; frequency matching handled by strata (section 4) | p. 187 | OK |
| C9 | f_X = pi1 f_case + pi0 f_cont | eq. (3), p. 187 | OK |
| C10 | Earlier semiparametric efficient (profile likelihood) methods specify f_eps; their score has mean 0 only if f_eps is right | section 2.3, p. 188 | OK |
| C11 | Steps (a)-(e): logistic fit, theta0 from (6) with known pi1 (registry or underlying cohort), least-squares score (7), adjust to mean 0, alpha via auxiliary equation, start from controls-only least squares | section 3.1, p. 188-189 | OK |
| C12 | Remark 1: score (7) could be an M-estimator score for outlier robustness | p. 189 | OK |
| C13 | Estimating equation (9) with weights Ktilde = (n pi_d / n_d) K; K = [1+exp(kappa+m)]/[1+exp(theta0+m)] | eq. (8)-(9), p. 189-190 | OK |
| C14 | Adjusted score (10)/(12): subtract the K-weighted conditional mean over x; f_eps replaced by NPMLE on observed residuals (11); f_X by sample average | sections 3.3-3.4, p. 190-191 | OK |
| C15 | K is proportional to the ratio of the case-control sampling density of (R, X) to the population density | derived from appendix A.2, eq. (17), p. 199-200 | OK (derivation checked by hand) |
| C16 | The intercept row of the score is identically 0, so alpha comes from (14)/(8) | section 3.5, p. 192 | OK |
| C17 | Theorem 1: asymptotic normality; Sigma by plug-in or bootstrap | section 3.6, p. 192 | OK |
| C18 | Plug-in is slow, they chose the bootstrap; bootstrap resamples controls and cases separately | sections 3.7, 3.7.1, p. 192-193 | OK |
| C19 | Section 5 reports SEs from asymptotic formulae, and both SPMLE and the robust method used the rare-disease approximation | p. 196 | OK |
| C20 | "Rare" has no precise definition but is certainly 1% or less; alternatives: nominal pi1 <= 1% in section 3, or K* with controls only; not compared | section 4.1, p. 193-194 | OK |
| C21 | Rare version needs no pi1 and no theta0; f_X approximated by controls | p. 194 | OK |
| C22 | Frequency matching: matching variables in X, per-stratum estimating functions, weighted sum | section 4.2, p. 194-195 | OK |
| C23 | Simulation design: X ~ U(0,1), theta0 = -5.5, theta_x = 1, theta_y in {0, .25, .5}, alpha = 0, beta = 1, disease rate about .007-.010, n0 = n1 = 500 or 150, 1000 data sets | section 5, p. 196 | OK |
| C24 | Table 1, theta_y = 0.5: All 1.177 (95% cov .641) normal, 1.297 (.719) gamma; SPMLE .994 (.947) normal, .848 (.884) gamma; Robust .989 (.948), 1.024 (.957); Controls .995 (.957), .986 (.953) | Table 1, p. 195 | OK |
| C25 | MSE efficiency vs controls: SPMLE 13% more than robust (normal, theta_y .25); robust 43% more than SPMLE (gamma); robust ~70% more than controls; theta_y .5 normal: SPMLE 7% more than robust, 82% more than controls; gamma: robust and controls roughly equal | p. 196-197 | OK |
| C26 | theta_y = 0: Y independent of D given X, all methods valid | p. 196 | OK |
| C27 | Empirical example: prostate cancer case-control (Ahn et al. 2009, PLCO), 749 cases, 781 controls, Y = 25(OH)D, X = 3 age dummies + 1 VDR SNP; nothing significant; CI-based efficiency 1.68, 2.36, 2.25 | section 6, Table 3, p. 197-198 | OK |
| C28 | Discussion: weighting via (3) is simpler when pr(D=1) is known; results specific to diseases <= 1%; rare approximations get biased as prevalence rises and coverage worsens with n; trouble with rare X values away from the centre of the support | section 7, p. 198 | OK |
| C29 | Assumptions: eps independent of X; F_eps twice and F_X once continuously differentiable; n0/n -> c* in (0,1); smoothness; theta0-hat asymptotically linear | appendix B.1, p. 202 | OK |
| C30 | Q* numerator on p. 194 prints S*; the supplement (S.4) shows K* | p. 194; supplement S.4 | OK |

Claims about other papers (checked against their abstracts on 2026-12-05):

| # | Claim | Source |
|---|---|---|
| R1 | Ma & Carroll (2016) JRSS-B 78(1):127-151 give semiparametric estimators that need neither a parametric or homoscedastic error, nor a known disease rate, nor a rare-disease approximation | abstract, doi:10.1111/rssb.12107 |
| R2 | Tchetgen Tchetgen (2014) Biostatistics 15(1):117-128: general regression framework for a secondary outcome | doi:10.1093/biostatistics/kxt041 |
| R3 | Sofer et al. (2017) Statistica Sinica 27:785-804: IPW needs the mean model and the prevalence; it can be inefficient | abstract |

Package-only statements (not from the paper; must be labelled as such):

| # | Statement | Evidence |
|---|---|---|
| P1 | Function names and arguments of secondaryFit() / secondaryFitSE() | R/secondaryFit.R, R/secondaryFitSE.R |
| P2 | Disease-only covariates z: special case of the paper with X* = (X, Z) and mu not depending on Z; needs eps independent of (X, Z) | R/estimate.R; tests |
| P3 | Asymptotic SE is our own plug-in of Theorem 1, checked against bootstrap and Monte Carlo SD | dev/validation.md |
| P4 | Replication: matches the paper for normal errors and gamma with theta_y = 0; not for gamma with theta_y >= 0.25 | dev/validation.md |
| P5 | Timing: n = 1000, one fit about 1.2 s; B = 200 about 2.7 min | dev/validation.md section 3 |
| P6 | Frequency-matched (stratified) weighting of section 4.2 is not implemented | package code |

Data facts used in the two examples (checked 2026-12-05):

| # | Fact | Source |
|---|---|---|
| D1 | NHANESraw: 2009-10 and 2011-12; DirectChol is HDL (mean 1.36 mmol/L, women 1.47 vs men 1.24, diabetes 1.26 vs 1.38); Diabetes = told by a doctor | NHANES package 2.1.4 documentation and data |
| D2 | NHANES population: 10,481 adults >= 20 y, 1,458 with diabetes (13.9%) | dev/examples/nhanes_example.R |
| D3 | PROMIS: case-control study of first-ever acute MI, 9 centres in urban Pakistan; lipid data from controls (no self-reported CVD, no ECG signs of previous MI, same hospitals); non-fasting serum; DIHRMS positive and negative mode; signal / total signal, natural log; values > 10 SD from the mean excluded | MTBLS4461 i_Investigation.txt protocols |
| D4 | Harshfield et al. 2019 J Proteome Res 18(6):2397-2410, doi:10.1021/acs.jproteome.8b00786; 5,662 samples; 360 lipids | i_Investigation.txt; abstract (Imperial/Cambridge repositories) |
| D5 | PROMIS population: 5,662 MAF samples, 3 without sample information, 1,447 without diabetes status, 4,212 used, 1,609 with diabetes (38.2%); 365 features after QC and merging identical peaks, 91 without annotation | dev/examples/promis_example.R; independent recount |
| D6 | TG 54:2 population truth (age, age^2, female) = (-0.00268, -0.0319, -0.0325) | recomputed independently with lm() |

