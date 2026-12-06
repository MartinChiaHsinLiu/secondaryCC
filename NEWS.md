# secondaryCC 0.99.0

- Initial version: robust secondary regression for case-control data
  (Wei et al., 2013) with rare-disease and known-prevalence versions,
  asymptotic and stratified bootstrap standard errors, and per-feature
  analysis of a SummarizedExperiment.
- Covariates that enter the disease model only: argument `z` of
  `secondaryFit()` and `diseaseCovariates` of `secondaryFitSE()`.
