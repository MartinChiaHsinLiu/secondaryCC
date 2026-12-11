# Assisted-by: Claude Opus 5.5 (Anthropic), which wrote this file, and Claude
# Sonnet 5.5 (Anthropic). The code format of this file was cleaned up with
# Sonnet 5.5 to meet the Bioconductor package requirements, and the imports
# for the S4 classes were added with it.

#' secondaryCC: robust secondary regression for case-control omics data
#'
#' Main functions: \code{\link{secondaryFit}} for one secondary outcome, which
#' returns a \code{\linkS4class{SecondaryFit}} object, and
#' \code{\link{secondaryFitSE}} for every feature of a
#' \code{SummarizedExperiment}.
#'
#' @keywords internal
#' @importFrom methods setClass setClassUnion setMethod setValidity prototype
#'     show
#' @importFrom stats coef vcov
"_PACKAGE"
