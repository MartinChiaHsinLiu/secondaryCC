# secondaryCC 0.99.0

- Initial version: robust secondary regression for case-control data
  (Wei et al., 2013) with rare-disease and known-prevalence versions,
  asymptotic and stratified bootstrap standard errors, and per-feature
  analysis of a SummarizedExperiment.
- Covariates that enter the disease model only: argument `z` of
  `secondaryFit()` and `diseaseCovariates` of `secondaryFitSE()`.
- The result of `secondaryFit()` is an S4 object of class `SecondaryFit`
  with `show()`, `coef()` and `vcov()` methods; `fit$coefficients`,
  `fit$vcov` and the other names of the earlier list result still work.
- Example data `promisLipids`: 365 serum lipids in a case-control sample
  of 400 participants with diabetes and 400 without, drawn from the PROMIS
  study (MetaboLights MTBLS4461), with the population estimates in
  `rowData`; built by `inst/scripts/make-promisLipids.R`.
