#' Robust secondary regression from case-control data
#'
#' Estimates the regression of a secondary outcome \eqn{Y} on covariates
#' \eqn{X}, \eqn{Y = \alpha + X\beta + \epsilon}, from a case-control
#' sample, without assuming a distribution for \eqn{\epsilon} (only that it
#' is independent of \eqn{X} and \eqn{Z}). The disease model is
#' \eqn{logit\,pr(D = 1 | Y, X, Z) = \theta_0 + \theta_Y Y + X\theta_X +
#' Z\theta_Z}. This is the estimator of Wei et al. (2013); the covariates
#' \eqn{Z} of the disease model only are an extension in which the
#' paper's covariate distribution \eqn{f_X} becomes the joint distribution of
#' \eqn{(X, Z)}.
#'
#' @param y Numeric vector, the secondary outcome (for example a lipid).
#' @param x Numeric vector or matrix of covariates; no intercept column.
#' @param d Case status, coded 0 (control) / 1 (case).
#' @param z Optional numeric vector or matrix of covariates that enter the
#'     disease model only (for example age or sex). They must not be related
#'     to \code{y} once \code{x} is given; a covariate that is should go in
#'     \code{x}.
#' @param prevalence \code{NULL} for the rare-disease approximation (section
#'     4.1 of the paper), or the disease prevalence in the population, which
#'     gives the general estimator (section 3). The rare-disease version can
#'     be biased when the disease risk of some cases is not small.
#' @param B Number of stratified bootstrap samples (cases and controls are
#'     resampled separately); 0 for none.
#' @param tol,maxit Convergence tolerance and maximum number of Newton
#'     iterations.
#'
#' @return An object of class \code{secondaryFit}: \code{coefficients}
#'     (intercept and slopes), \code{vcov} (asymptotic covariance of the
#'     slopes, Theorem 1 of the paper), \code{disease} (disease-model
#'     estimates), \code{converged}, \code{iterations}, \code{n},
#'     \code{prevalence}, and with \code{B > 0} also \code{bootstrap} and
#'     \code{vcovBoot}.
#'
#' @references Wei J, Carroll RJ, Mueller UU, Van Keilegom I, Chatterjee N
#'     (2013). Robust estimation for homoscedastic regression in the
#'     secondary analysis of case-control data. Journal of the Royal
#'     Statistical Society B, 75, 185-206.
#'     \doi{10.1111/j.1467-9868.2012.01052.x}
#' @seealso \code{\link{secondaryFitSE}}
#' @examples
#' ## population with a rare disease whose risk depends on y and x
#' set.seed(1)
#' N <- 50000
#' x <- runif(N)
#' y <- x + rnorm(N)
#' d <- rbinom(N, 1, plogis(-5.5 + x + 0.5 * y))
#' keep <- c(sample(which(d == 1), 200), sample(which(d == 0), 200))
#' fit <- secondaryFit(y[keep], x[keep], d[keep])
#' fit
#' ## naive least squares on the case-control sample is biased
#' coef(lm(y[keep] ~ x[keep]))
#' @export
secondaryFit <- function(y, x, d, z = NULL, prevalence = NULL, B = 0L,
    tol = 1e-8, maxit = 50L) {
    inputs <- .checkInputs(y, x, d, prevalence, z)
    x <- .nameColumns(inputs$x, "x")
    z <- if (is.null(inputs$z)) NULL else .nameColumns(inputs$z, "z")
    fit <- .estimate(y, x, d, prevalence, tol, maxit, z)
    fit$vcov <- .asymptoticVcov(fit$coefficients[-1L], y, x, d, fit$par,
        prevalence)
    if (B > 0L) {
        boot <- .bootstrap(y, x, d, prevalence, B, tol, maxit, z)
        fit$bootstrap <- boot
        fit$vcovBoot <- stats::cov(boot, use = "complete.obs")
    }
    fit$par <- NULL
    fit$n <- c(controls = sum(d == 0), cases = sum(d == 1))
    fit$prevalence <- prevalence
    class(fit) <- "secondaryFit"
    fit
}

.nameColumns <- function(m, prefix) {
    if (is.null(colnames(m))) {
        colnames(m) <- paste0(prefix, seq_len(ncol(m)))
    }
    m
}

.estimate <- function(y, x, d, prevalence, tol, maxit, z = NULL) {
    par <- .fitDisease(y, x, d, z)
    if (!is.null(prevalence)) {
        par$theta0 <- .solveTheta0(.diseaseLinear(y, x, par), d, prevalence)
    }
    par$logColWeight <- .logColWeight(d, prevalence)
    sol <- .newton(function(b) .score(b, y, x, par)$q,
        .controlsOLS(y, x, d), tol, maxit)
    coef <- c(.score(sol$par, y, x, par)$alpha, sol$par)
    names(coef) <- c("(Intercept)", colnames(x))
    theta0 <- if (is.null(par$theta0)) NA_real_ else par$theta0
    disease <- c(kappa = par$kappa, theta0 = theta0, thetaY = par$thetaY,
        stats::setNames(par$thetaX, colnames(x)),
        stats::setNames(par$thetaZ, colnames(z)))
    list(coefficients = coef, disease = disease, par = par,
        converged = sol$converged && par$converged, iterations = sol$iter)
}

.bootstrap <- function(y, x, d, prevalence, B, tol, maxit, z = NULL) {
    ctrls <- which(d == 0)
    cases <- which(d == 1)
    boot <- vapply(seq_len(B), function(b) {
        idx <- c(ctrls[sample.int(length(ctrls), replace = TRUE)],
            cases[sample.int(length(cases), replace = TRUE)])
        zb <- if (is.null(z)) NULL else z[idx, , drop = FALSE]
        est <- .estimate(y[idx], x[idx, , drop = FALSE], d[idx],
            prevalence, tol, maxit, zb)
        if (est$converged) est$coefficients else NA_real_ * est$coefficients
    }, numeric(ncol(x) + 1L))
    boot <- t(matrix(boot, nrow = ncol(x) + 1L))
    colnames(boot) <- c("(Intercept)", colnames(x))
    boot
}

#' Print a secondaryFit object
#'
#' @param x A \code{secondaryFit} object.
#' @param ... Not used.
#' @return \code{x}, invisibly.
#' @export
print.secondaryFit <- function(x, ...) {
    type <- if (is.null(x$prevalence)) "rare-disease approximation" else
        paste0("known prevalence ", format(x$prevalence))
    cat("Secondary regression from case-control data (", type, ")\n",
        sep = "")
    cat("Controls:", x$n[["controls"]], " Cases:", x$n[["cases"]], "\n")
    est <- cbind(Estimate = x$coefficients,
        SE = c(NA_real_, sqrt(diag(x$vcov))))
    if (!is.null(x$vcovBoot)) {
        est <- cbind(est, `Boot SE` = sqrt(diag(x$vcovBoot)))
    }
    print(est)
    if (!isTRUE(x$converged)) cat("Warning: the fit did not converge\n")
    invisible(x)
}
