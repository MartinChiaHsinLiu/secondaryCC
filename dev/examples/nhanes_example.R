#!/usr/bin/env Rscript
# Real-data example 1: NHANES 2009-2012 (CRAN package NHANES, NHANESraw).
# Source population: adults (age >= 20) with diabetes status, HDL and BMI.
# Secondary outcome y = log(HDL); disease = diabetes (13.9% of the source).
# The least-squares fit in the whole source population is the true value;
# we draw case-control samples (400 cases, 400 controls) and compare
# pooled least squares, controls-only least squares, inverse probability
# weighted least squares with the known prevalence (section 7 of the paper:
# "simpler methods ... based on weighting via equation (3)") and secondaryCC.
# Two specifications of the regression of log(HDL):
#   linear:    BMI, female, age (BMI enters linearly)
#   quadratic: centred log BMI and its square, female, age; the disease
#              model also gets a centred age^2 (argument z).
# Run from the package folder:
#     Rscript dev/examples/nhanes_example.R <linear|quadratic> [draws] [cores]
# Output: dev/examples/nhanes_<spec>.rds

for (f in list.files("R", full.names = TRUE)) source(f)
args <- commandArgs(trailingOnly = TRUE)
SPEC <- if (length(args) >= 1L) args[1L] else "linear"
DRAWS <- if (length(args) >= 2L) as.integer(args[2L]) else 200L
CORES <- if (length(args) >= 3L) as.integer(args[3L]) else 2L
N_GROUP <- 400L
SPECS <- list(linear = list(x = c("BMI", "female", "Age"), z = NULL),
    quadratic = list(x = c("lc", "lc2", "female", "Age"), z = "Age2"))
TERMS <- SPECS[[SPEC]]$x
ZCOLS <- SPECS[[SPEC]]$z

sourcePopulation <- function() {
    a <- subset(NHANES::NHANESraw, Age >= 20 & !is.na(Diabetes) &
        !is.na(DirectChol) & !is.na(BMI))
    lc <- log(a$BMI) - mean(log(a$BMI))
    data.frame(y = log(a$DirectChol), BMI = a$BMI, lc = lc, lc2 = lc^2,
        female = as.numeric(a$Gender == "female"), Age = a$Age,
        Age2 = (a$Age - 50)^2 / 100, d = as.numeric(a$Diabetes == "Yes"))
}

olsFit <- function(dat) {
    fit <- stats::lm(stats::reformulate(TERMS, "y"), data = dat)
    list(est = stats::coef(fit)[TERMS],
        se = sqrt(diag(stats::vcov(fit)))[TERMS])
}

# Weighted least squares with weights pi_d / n_d and a sandwich SE whose
# middle term centres the score within cases and within controls, because
# n_0 and n_1 are fixed by the design.
ipwFit <- function(dat, prevalence) {
    n1 <- sum(dat$d)
    w <- ifelse(dat$d == 1, prevalence / n1, (1 - prevalence) /
        (nrow(dat) - n1))
    fit <- stats::lm(stats::reformulate(TERMS, "y"), data = dat,
        weights = w)
    xm <- stats::model.matrix(fit)
    bread <- solve(crossprod(xm * w, xm))
    u <- xm * (w * stats::residuals(fit))
    for (g in c(0, 1)) {
        k <- dat$d == g
        uk <- u[k, , drop = FALSE]
        u[k, ] <- sweep(uk, 2L, colMeans(uk))
    }
    vc <- bread %*% crossprod(u) %*% bread
    list(est = stats::coef(fit)[TERMS], se = sqrt(diag(vc))[TERMS])
}

ccFit <- function(dat, prevalence) {
    z <- if (is.null(ZCOLS)) NULL else as.matrix(dat[, ZCOLS, drop = FALSE])
    fit <- secondaryFit(dat$y, as.matrix(dat[, TERMS]), dat$d, z = z,
        prevalence = prevalence)
    list(est = fit$coefficients[TERMS], se = sqrt(diag(fit$vcov))[TERMS])
}

oneDraw <- function(pop, prevalence) {
    k <- c(sample(which(pop$d == 1), N_GROUP),
        sample(which(pop$d == 0), N_GROUP))
    cc <- pop[k, ]
    res <- list(pooled = olsFit(cc), controls = olsFit(cc[cc$d == 0, ]),
        ipw = ipwFit(cc, prevalence), rare = ccFit(cc, NULL),
        prevalence = ccFit(cc, prevalence))
    unlist(lapply(res, function(m) {
        c(stats::setNames(m$est, paste0("est.", TERMS)),
            stats::setNames(m$se, paste0("se.", TERMS)))
    }))
}

summariseDraws <- function(draws, truth) {
    methods <- c("pooled", "controls", "ipw", "rare", "prevalence")
    out <- lapply(methods, function(m) {
        est <- draws[, paste0(m, ".est.", TERMS), drop = FALSE]
        se <- draws[, paste0(m, ".se.", TERMS), drop = FALSE]
        cover <- colMeans(abs(sweep(est, 2L, truth)) <= 1.96 * se)
        data.frame(method = m, term = TERMS, truth = truth,
            mean = colMeans(est), relBias = (colMeans(est) - truth) /
            abs(truth), sd = apply(est, 2L, stats::sd),
            meanSE = colMeans(se), cover95 = cover, row.names = NULL)
    })
    do.call(rbind, out)
}

mainExample <- function() {
    pop <- sourcePopulation()
    truth <- olsFit(pop)$est
    prevalence <- mean(pop$d)
    RNGkind("L'Ecuyer-CMRG")
    set.seed(20261205)
    single <- oneDraw(pop, prevalence)
    draws <- parallel::mclapply(seq_len(DRAWS), function(r) {
        tryCatch(oneDraw(pop, prevalence), error = function(e) NULL)
    }, mc.cores = CORES, mc.set.seed = TRUE)
    failed <- sum(vapply(draws, is.null, logical(1L)))
    draws <- do.call(rbind, draws)
    smry <- summariseDraws(draws, truth)
    print(smry, digits = 3)
    cat("failed draws:", failed, "\n")
    saveRDS(list(spec = SPEC, n = nrow(pop), cases = sum(pop$d),
        prevalence = prevalence, truth = truth, single = single,
        draws = draws, failed = failed, summary = smry),
        file.path("dev", "examples", paste0("nhanes_", SPEC, ".rds")))
}

mainExample()
