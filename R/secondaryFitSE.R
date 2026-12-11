# Assisted-by: Claude Opus 5.5 (Anthropic), which wrote the code in this file,
# and Claude Sonnet 5.5 (Anthropic), used for code format cleanup to meet the
# Bioconductor package requirements and to change this file for the S4 result
# class.

#' Per-feature secondary regression for a SummarizedExperiment
#'
#' Runs \code{\link{secondaryFit}} on every feature (row) of an assay: each
#' feature, for example a lipid, is the secondary outcome \eqn{Y}, and the
#' case status and covariates come from \code{colData}. Samples with a
#' missing value in the feature, the case status or a covariate are dropped
#' for that feature only, and the numbers used are reported.
#'
#' @param se A \code{SummarizedExperiment}; features in rows, samples in
#'     columns.
#' @param case Name of the \code{colData} column with the case status,
#'     coded 0 (control) / 1 (case) or \code{FALSE} / \code{TRUE}.
#' @param covariates Names of the \code{colData} columns used as covariates
#'     \eqn{X}; factors are expanded with \code{model.matrix}.
#' @param diseaseCovariates Optional names of \code{colData} columns that
#'     enter the disease model only (argument \code{z} of
#'     \code{\link{secondaryFit}}), for example age or sex.
#' @param assay Assay name or index.
#' @param prevalence \code{NULL} for the rare-disease approximation, or the
#'     disease prevalence in the population for the general version.
#' @param BPPARAM A \code{BiocParallelParam} object.
#'
#' @return A \code{DataFrame} with one row per feature and covariate term:
#'     \code{feature}, \code{term}, \code{estimate}, \code{se} (asymptotic),
#'     \code{statistic} (Wald z), \code{pvalue}, \code{nControls},
#'     \code{nCases} and \code{converged}. Features that cannot be fitted
#'     have \code{NA} estimates.
#'
#' @seealso \code{\link{secondaryFit}}
#' @examples
#' library(SummarizedExperiment)
#' ## a case-control sample of 150 cases and 150 controls from a population
#' ## in which the risk depends on the first lipid
#' set.seed(1)
#' N <- 50000
#' bmi <- runif(N)
#' lipids <- rbind(bmi + rnorm(N), 0.5 * bmi + rnorm(N), rnorm(N))
#' status <- rbinom(N, 1, plogis(-5 + bmi + 0.5 * lipids[1, ]))
#' keep <- c(sample(which(status == 1), 150), sample(which(status == 0), 150))
#' se <- SummarizedExperiment(
#'     assays = list(lipid = lipids[, keep]),
#'     colData = DataFrame(status = status[keep], bmi = bmi[keep]))
#' rownames(se) <- c("PC 34:1", "PE 36:2", "TG 52:2")
#' secondaryFitSE(se, case = "status", covariates = "bmi",
#'     BPPARAM = BiocParallel::SerialParam())
#' @export
secondaryFitSE <- function(se, case, covariates, diseaseCovariates = NULL,
    assay = 1L, prevalence = NULL, BPPARAM = BiocParallel::bpparam()) {
    if (!methods::is(se, "SummarizedExperiment")) {
        stop("'se' must be a SummarizedExperiment")
    }
    cd <- as.data.frame(SummarizedExperiment::colData(se))
    missingCols <- setdiff(c(case, covariates, diseaseCovariates),
        colnames(cd))
    if (length(missingCols) > 0L || length(covariates) == 0L) {
        stop("'case', 'covariates' and 'diseaseCovariates' must name ",
            "colData columns")
    }
    d <- .caseStatus(cd[[case]])
    x <- .designMatrix(cd, covariates)
    z <- if (is.null(diseaseCovariates)) NULL else
        .designMatrix(cd, diseaseCovariates)
    mat <- SummarizedExperiment::assay(se, assay)
    res <- BiocParallel::bplapply(seq_len(nrow(mat)), function(k) {
        .fitFeature(mat[k, ], x, d, prevalence, z)
    }, BPPARAM = BPPARAM)
    features <- rownames(se)
    if (is.null(features)) features <- as.character(seq_len(nrow(se)))
    out <- do.call(rbind, res)
    out <- cbind(feature = rep(features, each = ncol(x)), out)
    S4Vectors::DataFrame(out, check.names = FALSE)
}

.caseStatus <- function(status) {
    if (is.logical(status)) status <- as.integer(status)
    if (!is.numeric(status) || !all(status %in% c(0, 1, NA))) {
        stop("the case status must be coded 0/1 or FALSE/TRUE")
    }
    status
}

# Covariate columns of colData as a numeric design matrix; factors become
# indicator columns and missing values are kept as NA.
.designMatrix <- function(cd, cols) {
    mf <- stats::model.frame(~ ., cd[, cols, drop = FALSE],
        na.action = stats::na.pass)
    stats::model.matrix(~ ., mf)[, -1L, drop = FALSE]
}

# Complete-case fit of one feature; NA results when it cannot be fitted.
.fitFeature <- function(y, x, d, prevalence, z = NULL) {
    ok <- !is.na(y) & !is.na(d) & stats::complete.cases(x)
    if (!is.null(z)) ok <- ok & stats::complete.cases(z)
    zk <- if (is.null(z)) NULL else z[ok, , drop = FALSE]
    fit <- tryCatch(secondaryFit(y[ok], x[ok, , drop = FALSE], d[ok],
        z = zk, prevalence = prevalence), error = function(e) NULL)
    good <- !is.null(fit) && isTRUE(fit$converged)
    est <- if (good) coef(fit)[colnames(x)] else NA_real_
    se <- if (good) sqrt(diag(vcov(fit)))[colnames(x)] else NA_real_
    z <- est / se
    data.frame(term = colnames(x), estimate = unname(est),
        se = unname(se), statistic = unname(z),
        pvalue = unname(2 * stats::pnorm(-abs(z))),
        nControls = sum(d[ok] == 0), nCases = sum(d[ok] == 1),
        converged = good, row.names = NULL)
}
