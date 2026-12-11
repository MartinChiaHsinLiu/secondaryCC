# Assisted-by: Claude Opus 5.5 (Anthropic), which wrote the code in this file,
# and Claude Sonnet 5.5 (Anthropic), used for code format cleanup to meet the
# Bioconductor package requirements.

# Core estimator of Wei, Carroll, Mueller, Van Keilegom and Chatterjee (2013),
# JRSS-B, doi:10.1111/j.1467-9868.2012.01052.x. Equation numbers refer to the
# paper; see dev/method_spec.md on the dev-materials branch of the GitHub
# repository. Secondary model: Y = alpha + X beta + eps.
# Disease model: logit pr(D = 1 | Y, X, Z) = theta0 + thetaY Y + X thetaX +
# Z thetaZ, where Z are covariates of the disease model only. The paper's
# derivation holds with X replaced by (X, Z) in f_X, provided eps is
# independent of (X, Z).

# Numerically stable log(1 + exp(z)).
.log1pexp <- function(z) {
    ifelse(z > 0, z + log1p(exp(-z)), log1p(exp(z)))
}

# log(sum(exp(a[i, ]))) for every row i.
.logsumexpRows <- function(a) {
    mx <- apply(a, 1L, max)
    mx + log(rowSums(exp(a - mx)))
}

.checkInputs <- function(y, x, d, prevalence, z = NULL) {
    x <- as.matrix(x)
    if (!is.null(z)) z <- as.matrix(z)
    if (!is.numeric(y) || !is.numeric(x) || !(is.null(z) || is.numeric(z))) {
        stop("'y', 'x' and 'z' must be numeric")
    }
    n <- length(y)
    if (nrow(x) != n || length(d) != n || !(is.null(z) || nrow(z) == n)) {
        stop("'y', 'x', 'd' and 'z' must have the same number of ",
            "observations")
    }
    if (anyNA(y) || anyNA(x) || anyNA(d) || anyNA(z)) {
        stop("missing values are not allowed")
    }
    if (!all(d %in% c(0, 1)) || length(unique(d)) != 2L) {
        stop("'d' must be coded 0 (control) / 1 (case) and contain both")
    }
    ok <- is.null(prevalence) || (is.numeric(prevalence) &&
        length(prevalence) == 1L && prevalence > 0 && prevalence < 1)
    if (!ok) {
        stop("'prevalence' must be NULL or a single number in (0, 1)")
    }
    list(x = x, z = z)
}

# Step 1: logistic regression of D on (Y, X, Z) gives kappa and theta1
# (eq. 2). Z (or NULL) is kept in 'par' because the weights need Z_j.
.fitDisease <- function(y, x, d, z = NULL) {
    fit <- stats::glm.fit(cbind(1, y, x, z), d, family = stats::binomial())
    cf <- unname(fit$coefficients)
    p <- ncol(x)
    list(kappa = cf[1L], thetaY = cf[2L], thetaX = cf[2L + seq_len(p)],
        thetaZ = cf[-seq_len(2L + p)], z = z, converged = fit$converged)
}

# m(Y_i, X_i, Z_i, theta1) without the intercept.
.diseaseLinear <- function(y, x, par) {
    lin <- par$thetaY * y + drop(x %*% par$thetaX)
    if (!is.null(par$z)) lin <- lin + drop(par$z %*% par$thetaZ)
    lin
}

# Step 2 (known prevalence): solve equation (6) for theta0. 'lin' is
# m(Y_i, X_i, theta1_hat), the fitted linear predictor without intercept.
.solveTheta0 <- function(lin, d, prevalence) {
    n1 <- sum(d)
    n0 <- length(d) - n1
    eq6 <- function(t0) {
        h <- stats::plogis(t0 + lin)
        prevalence * sum(h[d == 1]) / n1 +
            (1 - prevalence) * sum(h[d == 0]) / n0 - prevalence
    }
    stats::uniroot(eq6, c(-50, 50), tol = 1e-10)$root
}

# log of the column factors of Ktilde: n pi_d / n_d (general version), or
# controls only (rare-disease version, f_X approximated by the controls).
.logColWeight <- function(d, prevalence) {
    if (is.null(prevalence)) {
        return(ifelse(d == 1, -Inf, 0))
    }
    n <- length(d)
    n1 <- sum(d)
    pd <- ifelse(d == 1, prevalence, 1 - prevalence)
    nd <- ifelse(d == 1, n1, n - n1)
    log(n * pd / nd)
}

# log Ktilde_ij: residual R_i paired with covariates X_j (section 3).
.logWeights <- function(r, x, beta, par) {
    xb <- drop(x %*% beta)
    xt <- drop(x %*% par$thetaX)
    if (!is.null(par$z)) xt <- xt + drop(par$z %*% par$thetaZ)
    m <- outer(par$thetaY * r, par$thetaY * xb + xt, "+")
    lk <- .log1pexp(par$kappa + m)
    if (!is.null(par$theta0)) {
        lk <- lk - .log1pexp(par$theta0 + m)
    }
    sweep(lk, 2L, par$logColWeight, "+")
}

# Estimating function Q(beta) (eq. 9) and the intercept alpha_hat (eq. 8).
.score <- function(beta, y, x, par) {
    r <- y - drop(x %*% beta)
    lw <- .logWeights(r, x, beta, par)
    ls <- .logsumexpRows(lw)
    inv <- exp(min(ls) - ls)
    alpha <- sum(r * inv) / sum(inv)
    xbar <- exp(lw - ls) %*% x
    list(q = colSums((r - alpha) * (x - xbar)), alpha = alpha)
}

.controlsOLS <- function(y, x, d) {
    ctrl <- d == 0
    fit <- stats::lm.fit(cbind(1, x[ctrl, , drop = FALSE]), y[ctrl])
    unname(fit$coefficients[-1L])
}

.numJacobian <- function(fn, b, f0) {
    h <- 1e-6 * pmax(abs(b), 1)
    jac <- vapply(seq_along(b), function(k) {
        bk <- b
        bk[k] <- bk[k] + h[k]
        (fn(bk) - f0) / h[k]
    }, numeric(length(f0)))
    matrix(jac, nrow = length(f0))
}

# Damped Newton iterations with a numerical Jacobian.
.newton <- function(fn, start, tol = 1e-8, maxit = 50L) {
    b <- start
    f <- fn(b)
    for (it in seq_len(maxit)) {
        step <- tryCatch(solve(.numJacobian(fn, b, f), f),
            error = function(e) NULL)
        if (is.null(step)) {
            return(list(par = b, converged = FALSE, iter = it))
        }
        lambda <- 1
        repeat {
            bNew <- b - lambda * step
            fNew <- fn(bNew)
            if (sum(fNew^2) < sum(f^2) || lambda < 1e-4) break
            lambda <- lambda / 2
        }
        b <- bNew
        f <- fNew
        if (max(abs(lambda * step)) < tol * (1 + max(abs(b)))) {
            return(list(par = b, converged = TRUE, iter = it))
        }
    }
    list(par = b, converged = FALSE, iter = maxit)
}
