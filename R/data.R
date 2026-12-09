# Assisted-by: Claude Sonnet 5.5 (Anthropic). The documentation below was
# written with this model to meet the Bioconductor requirement that package
# data are documented; the data themselves are made by
# inst/scripts/make-promisLipids.R.

#' Serum lipidomics of a diabetes case-control sample from the PROMIS study
#'
#' A \code{SummarizedExperiment} with the log signal of 365 serum lipids in
#' 800 participants of the Pakistan Risk of Myocardial Infarction Study
#' (PROMIS): 400 with diabetes (the "cases" of the case-control sample) and
#' 400 without ("controls"). They were drawn at random, separately by
#' diabetes status, from the 4,212 PROMIS participants who have sex, age,
#' diabetes status and lipid data (1,609 with diabetes, 38.2\%). The
#' sampling is therefore the case-control sampling of Wei et al. (2013), with
#' the 4,212 participants as the source population.
#'
#' The 4,212 participants are a source population made for this example, not
#' a sample of a general population: PROMIS is a hospital-based case-control
#' study of myocardial infarction, and MetaboLights describes the profiled
#' serum samples as coming from healthy PROMIS participants. Results from
#' these data show how the methods behave; they are not estimates for a
#' general population.
#'
#' The least squares fit of every lipid on age and sex in the 4,212
#' participants is stored in \code{rowData} as the "truth" that estimates
#' from the case-control sample can be compared with. The estimates of five
#' analyses of this sample, for all 365 lipids, are in the file
#' \code{system.file("extdata", "promisResults.rds", package =
#' "secondaryCC")}, made by \code{inst/scripts/make-promisResults.R} and
#' used in the vignette.
#'
#' @usage data(promisLipids)
#'
#' @format A \code{\link[SummarizedExperiment]{SummarizedExperiment}} of 365
#'   rows (lipids) and 800 columns (participants).
#'   \describe{
#'     \item{assay \code{logSignal}}{Natural log of the lipid signal divided
#'       by the participant's total signal, as deposited in MetaboLights;
#'       about 3.6\% of the values are missing.}
#'     \item{\code{colData}}{\code{diabetes} (1 = diabetes, 0 = none),
#'       \code{age} (years) and \code{female} (1 = female, 0 = male). The
#'       column names are the MetaboLights sample names.}
#'     \item{\code{rowData}}{\code{truthAge10}, \code{truthAge10Squared} and
#'       \code{truthFemale}: coefficients of \code{(age - 54) / 10}, its
#'       square and \code{female} in the least squares fit in the 4,212
#'       participants. The row names are the lipid annotations. A peak with
#'       several annotations appears once, with its annotations joined by
#'       " / "; when two peaks have the same annotation, the second has
#'       " #1" appended, so the row names are unique.}
#'     \item{\code{metadata}}{\code{prevalence} (0.382), \code{populationSize}
#'       (4,212), \code{populationCases} (1,609) and \code{source}.}
#'   }
#'
#' @source MetaboLights study MTBLS4461,
#'   \url{https://www.ebi.ac.uk/metabolights/MTBLS4461}, made available under
#'   the EMBL-EBI Terms of Use. The script that builds the object from the
#'   MetaboLights files is \code{inst/scripts/make-promisLipids.R}; its path
#'   is given by \code{system.file("scripts", "make-promisLipids.R", package
#'   = "secondaryCC")}.
#'
#' @references
#' Harshfield EL, Koulman A, Ziemek D, et al. (2019). An unbiased lipid
#' phenotyping approach to study the genetic determinants of lipids and
#' their association with coronary heart disease risk factors. Journal of
#' Proteome Research 18(6):2397-2410. \doi{10.1021/acs.jproteome.8b00786}
#'
#' Wei J, Carroll RJ, Mueller UU, Van Keilegom I, Chatterjee N (2013).
#' Robust estimation for homoscedastic regression in the secondary analysis
#' of case-control data. Journal of the Royal Statistical Society B,
#' 75:185-206. \doi{10.1111/j.1467-9868.2012.01052.x}
#'
#' @examples
#' library(SummarizedExperiment)
#' data(promisLipids)
#' promisLipids
#' table(promisLipids$diabetes)
#' metadata(promisLipids)$prevalence
"promisLipids"
