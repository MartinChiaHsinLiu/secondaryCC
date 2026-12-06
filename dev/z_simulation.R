#!/usr/bin/env Rscript
# Simulation check of the disease-only covariates z (a package extension).
# Population in which the model holds exactly: y = x + eps, eps ~ N(0, 1)
# independent of (x, z); z depends on x but not on y given x; disease
# logit = theta0 + x + 0.5 y + z with a prevalence of about 8% (not rare).
# Methods: known-prevalence secondaryCC with z, the same without z (disease
# model misspecified) and pooled least squares. Truth: slope 1.
# Run from the package folder:
#     Rscript dev/z_simulation.R [draws] [cores]
# Output: dev/z_simulation.rds and a printed summary.

for (f in list.files("R", full.names = TRUE)) source(f)
args <- commandArgs(trailingOnly = TRUE)
DRAWS <- if (length(args) >= 1L) as.integer(args[1L]) else 200L
CORES <- if (length(args) >= 2L) as.integer(args[2L]) else 2L
N_GROUP <- 400L

makePopulation <- function(n = 1e6L, theta0 = -4) {
    x <- stats::runif(n)
    z <- 0.8 * x + stats::rnorm(n, sd = 0.5)
    y <- x + stats::rnorm(n)
    d <- stats::rbinom(n, 1L, stats::plogis(theta0 + x + 0.5 * y + z))
    data.frame(y = y, x = x, z = z, d = d)
}

oneDraw <- function(pop, prevalence) {
    k <- c(sample(which(pop$d == 1L), N_GROUP),
        sample(which(pop$d == 0L), N_GROUP))
    s <- pop[k, ]
    withZ <- secondaryFit(s$y, s$x, s$d, z = s$z, prevalence = prevalence)
    noZ <- secondaryFit(s$y, s$x, s$d, prevalence = prevalence)
    pooled <- summary(stats::lm(y ~ x, data = s))$coefficients["x", ]
    c(withZ = withZ$coefficients[[2L]], withZ.se = sqrt(withZ$vcov[1L, 1L]),
        noZ = noZ$coefficients[[2L]], noZ.se = sqrt(noZ$vcov[1L, 1L]),
        pooled = pooled[["Estimate"]], pooled.se = pooled[["Std. Error"]])
}

summariseDraws <- function(draws, truth = 1) {
    out <- lapply(c("withZ", "noZ", "pooled"), function(m) {
        est <- draws[, m]
        se <- draws[, paste0(m, ".se")]
        data.frame(method = m, mean = mean(est), bias = mean(est) - truth,
            mcse = stats::sd(est) / sqrt(length(est)), sd = stats::sd(est),
            meanSE = mean(se), cover95 = mean(abs(est - truth) <= 1.96 * se))
    })
    do.call(rbind, out)
}

main <- function() {
    RNGkind("L'Ecuyer-CMRG")
    set.seed(20261205)
    pop <- makePopulation()
    prevalence <- mean(pop$d)
    cat("prevalence:", prevalence, "\n")
    draws <- parallel::mclapply(seq_len(DRAWS), function(r) {
        tryCatch(oneDraw(pop, prevalence), error = function(e) NULL)
    }, mc.cores = CORES, mc.set.seed = TRUE)
    failed <- sum(vapply(draws, is.null, logical(1L)))
    draws <- do.call(rbind, draws)
    smry <- summariseDraws(draws)
    print(smry, digits = 3)
    cat("failed draws:", failed, "\n")
    saveRDS(list(prevalence = prevalence, draws = draws, summary = smry,
        failed = failed), file.path("dev", "z_simulation.rds"))
}

main()
