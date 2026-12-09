# Assisted-by: Claude Sonnet 5.5 (Anthropic). This script was written with
# this model, from the analysis script of the dev-materials branch of the
# GitHub repository, to meet the Bioconductor requirement that results stored
# in a package are made by code in the package.
#
# Builds inst/extdata/promisResults.rds: for every lipid of promisLipids, the
# estimates and standard errors of the coefficients of age (decades from 54
# years), its square and female from five analyses of the case-control
# sample:
#   pooled      least squares in all participants (ignores the sampling),
#   controls    least squares in the controls only,
#   ipw         weighted least squares, weights prevalence / n1 for cases and
#               (1 - prevalence) / n0 for controls,
#   rare        secondaryFitSE(), rare-disease approximation,
#   prevalence  secondaryFitSE(), known population prevalence.
# The two secondaryFitSE() runs take about 35 minutes on one core.
#
# Run from the package root, with secondaryCC installed:
#     Rscript inst/scripts/make-promisResults.R [workers]

suppressPackageStartupMessages({
    library(SummarizedExperiment)
    library(secondaryCC)
})

TERMS <- c("age10", "age10Squared", "female")

.olsCoef <- function(y, x) {
    xm <- cbind(1, x)
    fit <- stats::lm.fit(xm, y)
    s2 <- sum(fit$residuals^2) / (length(y) - ncol(xm))
    se <- sqrt(diag(solve(crossprod(xm))) * s2)
    list(estimate = fit$coefficients[-1L], se = se[-1L])
}

# Weighted least squares with a sandwich variance in which the scores are
# centred within cases and within controls.
.ipwCoef <- function(y, x, d, prevalence) {
    w <- ifelse(d == 1, prevalence / sum(d), (1 - prevalence) / sum(1 - d))
    xm <- cbind(1, x)
    bread <- solve(crossprod(xm * w, xm))
    beta <- drop(bread %*% crossprod(xm * w, y))
    u <- xm * drop(w * (y - xm %*% beta))
    for (g in c(0, 1)) {
        u[d == g, ] <- sweep(u[d == g, , drop = FALSE], 2L,
            colMeans(u[d == g, , drop = FALSE]))
    }
    se <- sqrt(diag(bread %*% crossprod(u) %*% bread))
    list(estimate = beta[-1L], se = se[-1L])
}

.longTable <- function(fits, feature) {
    do.call(rbind, lapply(names(fits), function(method) {
        data.frame(feature = feature, method = method, term = TERMS,
            estimate = unname(fits[[method]]$estimate),
            se = unname(fits[[method]]$se), stringsAsFactors = FALSE)
    }))
}

.baselineMethods <- function(se, prevalence) {
    y <- assay(se, "logSignal")
    d <- se$diabetes
    x <- cbind(age10 = se$age10, age10Squared = se$age10Squared,
        female = se$female)
    do.call(rbind, lapply(seq_len(nrow(y)), function(k) {
        ok <- !is.na(y[k, ])
        yk <- y[k, ok]
        xk <- x[ok, , drop = FALSE]
        dk <- d[ok]
        .longTable(list(pooled = .olsCoef(yk, xk),
            controls = .olsCoef(yk[dk == 0], xk[dk == 0, , drop = FALSE]),
            ipw = .ipwCoef(yk, xk, dk, prevalence)), k)
    }))
}

.secondaryMethods <- function(se, prevalence, workers) {
    param <- BiocParallel::MulticoreParam(workers)
    one <- function(p, method) {
        res <- secondaryFitSE(se, case = "diabetes", covariates = TERMS,
            prevalence = p, BPPARAM = param)
        data.frame(feature = rep(seq_len(nrow(se)), each = length(TERMS)),
            method = method, term = res$term, estimate = res$estimate,
            se = res$se, stringsAsFactors = FALSE)
    }
    rbind(one(NULL, "rare"), one(prevalence, "prevalence"))
}

main <- function(workers) {
    data(promisLipids, package = "secondaryCC", envir = environment())
    se <- promisLipids
    se$age10 <- (se$age - 54) / 10
    se$age10Squared <- se$age10^2
    prevalence <- S4Vectors::metadata(se)$prevalence
    promisResults <- rbind(.baselineMethods(se, prevalence),
        .secondaryMethods(se, prevalence, workers))
    dir.create(file.path("inst", "extdata"), recursive = TRUE,
        showWarnings = FALSE)
    saveRDS(promisResults, file.path("inst", "extdata", "promisResults.rds"),
        compress = "xz")
    cat("rows:", nrow(promisResults), " not fitted:",
        sum(is.na(promisResults$estimate)), "\n")
    invisible(promisResults)
}

if (!interactive()) {
    args <- commandArgs(trailingOnly = TRUE)
    main(if (length(args) >= 1L) as.integer(args[1L]) else 2L)
}
