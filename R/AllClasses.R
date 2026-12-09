# Assisted-by: Claude Sonnet 5.5 (Anthropic). The S4 class below was written
# with this model when the result object was converted from S3 to S4 to meet
# the Bioconductor package requirements.

setClassUnion("numericOrNULL", c("numeric", "NULL"))
setClassUnion("matrixOrNULL", c("matrix", "NULL"))

#' Result of a secondary regression
#'
#' An S4 class that holds the result of \code{\link{secondaryFit}}, the
#' regression of a secondary outcome \eqn{Y} on covariates \eqn{X},
#' \eqn{Y = \alpha + X\beta + \epsilon}, estimated from a case-control sample.
#' Objects are created by \code{\link{secondaryFit}}.
#'
#' @slot coefficients Named numeric vector: the intercept and the slopes.
#' @slot vcov Asymptotic covariance matrix of the slopes (Theorem 1 of Wei et
#'     al., 2013). The theorem covers the slopes only, so the intercept has no
#'     asymptotic variance.
#' @slot disease Named numeric vector with the estimates of the disease model:
#'     \code{kappa}, \code{theta0} (\code{NA} for the rare-disease version),
#'     \code{thetaY}, then one value for each column of \code{x} and of
#'     \code{z}.
#' @slot converged \code{TRUE} if both the logistic regression of the disease
#'     model and the estimating equation converged.
#' @slot iterations Number of Newton iterations of the estimating equation.
#' @slot n Named integer vector with the number of controls and cases.
#' @slot prevalence The disease prevalence that was given, or \code{NULL} for
#'     the rare-disease approximation.
#' @slot bootstrap \code{NULL}, or a matrix with the stratified bootstrap
#'     estimates, one row for each replicate and one column for each
#'     coefficient (intercept included).
#' @slot vcovBoot \code{NULL}, or the bootstrap covariance matrix of the
#'     coefficients (intercept included).
#'
#' @return \code{show} prints the object and returns \code{NULL}
#'     invisibly. \code{coef} returns the named numeric vector of
#'     coefficients, \code{vcov} a covariance matrix, and \code{$} the
#'     content of a slot.
#'
#' @section Methods:
#' \describe{
#'     \item{\code{show(object)}}{Prints the sample sizes, the coefficients
#'         and their standard errors.}
#'     \item{\code{coef(object)}}{The coefficients (slot \code{coefficients}).}
#'     \item{\code{vcov(object, type = c("asymptotic", "bootstrap"))}}{The
#'         asymptotic covariance of the slopes, or the bootstrap covariance of
#'         all coefficients (only when \code{B > 0} was used).}
#'     \item{\code{object$name}}{The slot called \code{name}, for example
#'         \code{fit$disease}.}
#' }
#'
#' @seealso \code{\link{secondaryFit}}
#' @examples
#' set.seed(1)
#' N <- 20000
#' x <- runif(N)
#' y <- x + rnorm(N)
#' d <- rbinom(N, 1, plogis(-5 + x + 0.5 * y))
#' keep <- c(sample(which(d == 1), 100), sample(which(d == 0), 100))
#' fit <- secondaryFit(y[keep], x[keep], d[keep])
#' is(fit, "SecondaryFit")
#' coef(fit)
#' sqrt(diag(vcov(fit)))
#' fit$disease
#' @name SecondaryFit-class
#' @exportClass SecondaryFit
setClass("SecondaryFit",
    slots = c(coefficients = "numeric", vcov = "matrix", disease = "numeric",
        converged = "logical", iterations = "numeric", n = "numeric",
        prevalence = "numericOrNULL", bootstrap = "matrixOrNULL",
        vcovBoot = "matrixOrNULL"),
    prototype = prototype(converged = NA)
)

.validPrevalence <- function(prevalence) {
    if (is.null(prevalence)) {
        return(character())
    }
    ok <- length(prevalence) == 1L && !is.na(prevalence) &&
        prevalence > 0 && prevalence < 1
    if (ok) character() else "'prevalence' must be NULL or a number in (0, 1)"
}

.validBootstrap <- function(object, p) {
    boot <- object@bootstrap
    vcBoot <- object@vcovBoot
    if (is.null(boot) && is.null(vcBoot)) {
        return(character())
    }
    if (is.null(boot) || is.null(vcBoot) || ncol(boot) != p + 1L ||
        !identical(dim(vcBoot), c(p + 1L, p + 1L))) {
        return("'bootstrap' and 'vcovBoot' must be given together, with one
            column or row for each coefficient")
    }
    character()
}

.validSecondaryFit <- function(object) {
    p <- length(object@coefficients) - 1L
    msg <- character()
    if (p < 1L) {
        msg <- "'coefficients' must hold an intercept and at least one slope"
    } else if (!identical(dim(object@vcov), c(p, p))) {
        msg <- "'vcov' must be a square matrix with one row for each slope"
    }
    if (length(object@converged) != 1L || is.na(object@converged)) {
        msg <- c(msg, "'converged' must be TRUE or FALSE")
    }
    if (!identical(names(object@n), c("controls", "cases"))) {
        msg <- c(msg, "'n' must be named 'controls' and 'cases'")
    }
    msg <- c(msg, .validPrevalence(object@prevalence))
    if (p >= 1L) {
        msg <- c(msg, .validBootstrap(object, p))
    }
    if (length(msg) > 0L) msg else TRUE
}

setValidity("SecondaryFit", .validSecondaryFit)
