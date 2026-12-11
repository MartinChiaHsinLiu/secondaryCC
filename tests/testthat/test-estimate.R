# Assisted-by: Claude Opus 5.5 (Anthropic), which wrote the tests in this file,
# and Claude Sonnet 5.5 (Anthropic), used for code format cleanup to meet the
# Bioconductor package requirements.

test_that("with thetaY = 0 the estimating equation gives pooled OLS", {
    set.seed(1)
    n <- 200L
    x <- matrix(stats::runif(n), ncol = 1L)
    d <- rep(c(0, 1), each = n / 2L)
    y <- drop(x) + d + stats::rnorm(n)
    par <- list(kappa = -1, thetaY = 0, thetaX = 2, theta0 = NULL,
        logColWeight = .logColWeight(d, NULL))
    sol <- .newton(function(b) .score(b, y, x, par)$q, 0)
    ols <- unname(stats::lm.fit(cbind(1, x), y)$coefficients[2L])
    expect_true(sol$converged)
    expect_equal(sol$par, ols, tolerance = 1e-6)
    expect_equal(.score(sol$par, y, x, par)$alpha,
        mean(y - drop(x) * sol$par), tolerance = 1e-8)
})

test_that("equation (6) recovers theta0 from the disease rate", {
    set.seed(2)
    sim <- simulateCaseControl(400L, 400L, thetaY = 0.5)
    par <- .fitDisease(sim$y, sim$x, sim$d)
    lin <- par$thetaY * sim$y + drop(sim$x %*% par$thetaX)
    theta0 <- .solveTheta0(lin, sim$d, sim$prevalence)
    expect_equal(theta0, -5.5, tolerance = 0.1)
})

test_that("the rare-disease estimator is close to the truth", {
    set.seed(3)
    est <- vapply(seq_len(8L), function(k) {
        sim <- simulateCaseControl(300L, 300L, thetaY = 0.5)
        secondaryFit(sim$y, sim$x, sim$d)$coefficients
    }, numeric(2L))
    expect_lt(abs(mean(est[2L, ]) - 1), 0.12)
    expect_lt(abs(mean(est[1L, ])), 0.12)
})

test_that("known prevalence and rare-disease versions agree for a rare
    disease", {
    set.seed(4)
    sim <- simulateCaseControl(300L, 300L, thetaY = 0.5)
    rare <- secondaryFit(sim$y, sim$x, sim$d)
    gen <- secondaryFit(sim$y, sim$x, sim$d, prevalence = sim$prevalence)
    expect_true(rare$converged && gen$converged)
    expect_equal(gen$coefficients, rare$coefficients, tolerance = 0.05)
})

test_that("the stratified bootstrap keeps group sizes and is reproducible", {
    sim <- simulateCaseControl(100L, 150L, thetaY = 0.5)
    set.seed(5)
    a <- secondaryFit(sim$y, sim$x, sim$d, B = 5L)
    set.seed(5)
    b <- secondaryFit(sim$y, sim$x, sim$d, B = 5L)
    expect_identical(a$bootstrap, b$bootstrap)
    expect_identical(dim(a$bootstrap), c(5L, 2L))
    expect_identical(a$n, c(controls = 150L, cases = 100L))
})

test_that("invalid input is rejected", {
    y <- seq_len(4)
    d <- c(0, 1, 0, 1)
    expect_error(secondaryFit(y, y, c(0, 0, 0, 0)), "both")
    expect_error(secondaryFit(y, seq_len(3), d), "same number")
    expect_error(secondaryFit(c(1, NA, 3, 4), y, d), "missing")
    expect_error(secondaryFit(y, y, d, prevalence = 2), "prevalence")
})

test_that("asymptotic and bootstrap standard errors agree", {
    set.seed(6)
    sim <- simulateCaseControl(300L, 300L, thetaY = 0.5)
    for (prev in list(NULL, sim$prevalence)) {
        fit <- secondaryFit(sim$y, sim$x, sim$d, prevalence = prev,
            B = 60L)
        ratio <- sqrt(fit$vcov[1L, 1L] / fit$vcovBoot[2L, 2L])
        expect_gt(ratio, 0.7)
        expect_lt(ratio, 1.4)
    }
})

test_that("the influence function of theta0 matches the bootstrap", {
    set.seed(7)
    sim <- simulateCaseControl(300L, 300L, thetaY = 0.5)
    theta0Hat <- function(y, x, d) {
        par <- .fitDisease(y, x, d)
        lin <- par$thetaY * y + drop(x %*% par$thetaX)
        par$theta0 <- .solveTheta0(lin, d, sim$prevalence)
        par
    }
    par <- theta0Hat(sim$y, sim$x, sim$d)
    psi <- .omegaInfluence(sim$y, sim$x, sim$d, par, sim$prevalence)[, 4L]
    psi <- psi - stats::ave(psi, sim$d)
    seIf <- sqrt(sum(psi^2)) / length(psi)
    ctrls <- which(sim$d == 0)
    cases <- which(sim$d == 1)
    boot <- vapply(seq_len(300L), function(b) {
        idx <- c(sample(ctrls, replace = TRUE), sample(cases, replace = TRUE))
        theta0Hat(sim$y[idx], sim$x[idx, , drop = FALSE], sim$d[idx])$theta0
    }, numeric(1L))
    expect_gt(seIf / stats::sd(boot), 0.8)
    expect_lt(seIf / stats::sd(boot), 1.25)
})

test_that("disease-only covariates z are handled", {
    set.seed(9)
    N <- 3e5
    x <- stats::runif(N)
    z <- 0.8 * x + stats::rnorm(N, sd = 0.5)
    y <- x + stats::rnorm(N)
    d <- stats::rbinom(N, 1L, stats::plogis(-6 + x + 0.5 * y + z))
    k <- c(sample(which(d == 1), 250), sample(which(d == 0), 250))
    zk <- matrix(z[k], ncol = 1L, dimnames = list(NULL, "age"))
    fit <- secondaryFit(y[k], x[k], d[k], z = zk, prevalence = mean(d),
        B = 40L)
    expect_true(fit$converged)
    expect_identical(names(fit$disease),
        c("kappa", "theta0", "thetaY", "x1", "age"))
    expect_equal(unname(fit$disease["age"]), 1, tolerance = 0.5)
    ratio <- sqrt(fit$vcov[1L, 1L] / fit$vcovBoot[2L, 2L])
    expect_gt(ratio, 0.7)
    expect_lt(ratio, 1.4)
    expect_error(secondaryFit(y[k], x[k], d[k], z = zk[-1L, ]), "same")
})
