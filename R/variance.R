# Assisted-by: Claude Opus 5.5 (Anthropic), which wrote the code in this file,
# and Claude Sonnet 5.5 (Anthropic), used for code format cleanup to meet the
# Bioconductor package requirements.

# Plug-in asymptotic covariance of beta_hat (Theorem 1 and Appendix B of the
# paper). With Q(beta) = sum_i q_i the estimating function of equation (9):
#     beta_hat - beta = -M_beta^-1 n^-1 sum_i Lambda_i,
#     Lambda_i = T_i - h2_i + M_Omega IF_i,
# T_i the i-th summand of Q, h2_i the projection of the double sum in Q onto
# observation i (Lemma 1), IF_i the influence of Omega_hat (logistic
# regression, and equation (6) for theta0). Cases and controls are separate
# random samples, so Lambda is centred within each group.

# Summands T_i and projections h2_i at beta. With linear mu,
# L(R_i, X_k) = X_k (R_i - alpha), so
#     T_i  = (R_i - alpha) (X_i - Xbar_i),
#     h2_k = sum_i w_ik (R_i - alpha) (X_k - Xbar_i),
# where w_ik are the row-normalised weights Ktilde_ik / sum_j Ktilde_ij.
.scoreParts <- function(beta, y, x, par) {
    r <- y - drop(x %*% beta)
    lw <- .logWeights(r, x, beta, par)
    ls <- .logsumexpRows(lw)
    inv <- exp(min(ls) - ls)
    alpha <- sum(r * inv) / sum(inv)
    w <- exp(lw - ls)
    xbar <- w %*% x
    u <- r - alpha
    s <- drop(crossprod(w, u))
    list(t = u * (x - xbar), h2 = s * x - crossprod(w, u * xbar))
}

.omegaVector <- function(par) {
    c(par$kappa, par$thetaY, par$thetaX, par$thetaZ, par$theta0)
}

.setOmega <- function(par, omega) {
    k <- length(par$thetaX)
    q <- length(par$thetaZ)
    par$kappa <- omega[1L]
    par$thetaY <- omega[2L]
    par$thetaX <- omega[2L + seq_len(k)]
    par$thetaZ <- omega[2L + k + seq_len(q)]
    if (!is.null(par$theta0)) {
        par$theta0 <- omega[3L + k + q]
    }
    par
}

# Influence functions of (kappa, thetaY, thetaX, thetaZ) and, when the
# prevalence is given, of theta0 from equation (6) (assumption 4). One row
# per subject.
.omegaInfluence <- function(y, x, d, par, prevalence) {
    design <- cbind(1, y, x, par$z)
    h <- stats::plogis(par$kappa + .diseaseLinear(y, x, par))
    info <- crossprod(design * (h * (1 - h)), design) / length(y)
    ifLogit <- (design * (d - h)) %*% solve(info)
    if (is.null(prevalence)) {
        return(ifLogit)
    }
    cbind(ifLogit, .theta0Influence(y, x, d, par, prevalence, ifLogit))
}

# theta0_hat solves g(theta0, theta1_hat) = 0, equation (6); linearising,
# Psi_i = -{psi_i + dg/dtheta1 IF_theta1,i} / (dg/dtheta0).
.theta0Influence <- function(y, x, d, par, prevalence, ifLogit) {
    n <- length(d)
    wt <- ifelse(d == 1, prevalence / sum(d), (1 - prevalence) / sum(d == 0))
    h0 <- stats::plogis(par$theta0 + .diseaseLinear(y, x, par))
    dh <- h0 * (1 - h0)
    g0 <- sum(wt * dh)
    g1 <- colSums(wt * dh * cbind(y, x, par$z))
    psi <- n * wt * (h0 - stats::ave(h0, d))
    -(psi + drop(ifLogit[, -1L, drop = FALSE] %*% g1)) / g0
}

.asymptoticVcov <- function(beta, y, x, d, par, prevalence) {
    n <- length(y)
    parts <- .scoreParts(beta, y, x, par)
    q0 <- colSums(parts$t)
    mBeta <- .numJacobian(function(b) .score(b, y, x, par)$q, beta, q0) / n
    mOmega <- .numJacobian(function(o) .score(beta, y, x,
        .setOmega(par, o))$q, .omegaVector(par), q0) / n
    lambda <- parts$t - parts$h2 +
        .omegaInfluence(y, x, d, par, prevalence) %*% t(mOmega)
    groupMean <- rowsum(lambda, d) / as.vector(table(d))
    centred <- lambda - groupMean[as.character(d), , drop = FALSE]
    mInv <- solve(mBeta)
    vc <- mInv %*% (crossprod(centred) / n^2) %*% t(mInv)
    dimnames(vc) <- list(colnames(x), colnames(x))
    vc
}
