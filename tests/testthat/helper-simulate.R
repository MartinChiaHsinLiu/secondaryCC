# Assisted-by: Claude Opus 5.5 (Anthropic), which wrote the code in this file,
# and Claude Sonnet 5.5 (Anthropic), used for code format cleanup to meet the
# Bioconductor package requirements.

# Case-control sample from the simulation design of Wei et al. (2013),
# section 5: X ~ U(0, 1), Y = X + eps (alpha = 0, beta = 1),
# logit pr(D = 1 | Y, X) = theta0 + X + thetaY * Y. 'gamma' errors are a
# centred and scaled gamma variable with shape 0.4 (Table 1 footnote).
simulateCaseControl <- function(n1, n0, thetaY = 0.5, theta0 = -5.5,
    error = c("normal", "gamma"), popSize = 2e5) {
    error <- match.arg(error)
    x <- stats::runif(popSize)
    eps <- if (error == "normal") stats::rnorm(popSize) else
        (stats::rgamma(popSize, shape = 0.4) - 0.4) / sqrt(0.4)
    y <- x + eps
    d <- stats::rbinom(popSize, 1L, stats::plogis(theta0 + x + thetaY * y))
    keep <- c(sample(which(d == 1), n1), sample(which(d == 0), n0))
    list(y = y[keep], x = matrix(x[keep], ncol = 1L,
        dimnames = list(NULL, "x")), d = d[keep], prevalence = mean(d))
}
