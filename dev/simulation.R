#!/usr/bin/env Rscript
# Replicates the simulation of Wei et al. (2013), section 5, Tables 1 and 2:
# X ~ U(0, 1), Y = X + eps, logit pr(D = 1 | Y, X) = -5.5 + thetaY Y + X,
# thetaY in {0, 0.25, 0.5}; eps standard normal or a centred and scaled
# gamma variable with shape 0.4. Methods: controls-only OLS, pooled OLS
# ("All" in the paper), the rare-disease estimator ("Robust" in the paper)
# and the known-prevalence estimator; model-based or asymptotic SEs.
# Run from the package folder:
#     Rscript dev/simulation.R [reps] [n per group] [cores] [settings]
# [settings]: optional comma-separated row numbers of SETTINGS, so that a
# long run can be split into chunks.
# Output: dev/simulation_n<n per group>[_s<settings>].csv

for (f in list.files("R", full.names = TRUE)) source(f)
source(file.path("tests", "testthat", "helper-simulate.R"))

args <- commandArgs(trailingOnly = TRUE)
REPS <- if (length(args) >= 1L) as.integer(args[1L]) else 200L
N_GROUP <- if (length(args) >= 2L) as.integer(args[2L]) else 500L
CORES <- if (length(args) >= 3L) as.integer(args[3L]) else 2L
SETTINGS <- expand.grid(thetaY = c(0, 0.25, 0.5),
    error = c("normal", "gamma"), stringsAsFactors = FALSE)
SUBSET <- if (length(args) >= 4L) {
    as.integer(strsplit(args[4L], ",")[[1L]])
} else {
    seq_len(nrow(SETTINGS))
}
METHODS <- c("controls", "all", "robustRare", "robustPrevalence")

olsSlope <- function(y, x) {
    fit <- stats::lm(y ~ x)
    c(stats::coef(fit)[[2L]], sqrt(diag(stats::vcov(fit)))[[2L]])
}

oneRep <- function(thetaY, error) {
    sim <- simulateCaseControl(N_GROUP, N_GROUP, thetaY = thetaY,
        error = error)
    ctrl <- sim$d == 0
    out <- tryCatch({
        rare <- secondaryFit(sim$y, sim$x, sim$d)
        prev <- secondaryFit(sim$y, sim$x, sim$d,
            prevalence = sim$prevalence)
        c(rare$coefficients[[2L]], sqrt(rare$vcov[1L, 1L]),
            prev$coefficients[[2L]], sqrt(prev$vcov[1L, 1L]),
            rare$converged && prev$converged)
    }, error = function(e) c(NA, NA, NA, NA, 0))
    c(olsSlope(sim$y[ctrl], sim$x[ctrl, 1L]), olsSlope(sim$y, sim$x[, 1L]),
        out)
}

summariseSetting <- function(est, setting) {
    est <- est[which(est[, 9L] == 1), , drop = FALSE]
    b <- est[, c(1L, 3L, 5L, 7L), drop = FALSE]
    se <- est[, c(2L, 4L, 6L, 8L), drop = FALSE]
    covers <- function(z) colMeans(abs(b - 1) <= z * se)
    mse <- colMeans((b - 1)^2)
    data.frame(setting, method = METHODS, mean = colMeans(b),
        sd = apply(b, 2L, stats::sd), estSd = colMeans(se),
        cover90 = covers(stats::qnorm(0.95)),
        cover95 = covers(stats::qnorm(0.975)),
        mseEff = mse[[1L]] / mse, reps = nrow(b), row.names = NULL)
}

runSetting <- function(k) {
    s <- SETTINGS[k, ]
    est <- t(vapply(seq_len(REPS), function(r) oneRep(s$thetaY, s$error),
        numeric(9L)))
    summariseSetting(est, s)
}

mainSim <- function() {
    RNGkind("L'Ecuyer-CMRG")
    set.seed(20261204)
    res <- parallel::mclapply(SUBSET, runSetting, mc.cores = CORES,
        mc.set.seed = TRUE)
    res <- do.call(rbind, res)
    print(res, digits = 3)
    tag <- if (length(SUBSET) == nrow(SETTINGS)) "" else
        paste0("_s", paste(SUBSET, collapse = "-"))
    utils::write.csv(res, file.path("dev",
        paste0("simulation_n", N_GROUP, tag, ".csv")), row.names = FALSE)
    invisible(res)
}

mainSim()
