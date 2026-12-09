# Assisted-by: Claude Sonnet 5.5 (Anthropic). The tests below were written
# with this model when the result object was converted from S3 to S4 to meet
# the Bioconductor package requirements.

smallFit <- function(...) {
    set.seed(11)
    sim <- simulateCaseControl(60L, 60L, thetaY = 0.5)
    secondaryFit(sim$y, sim$x, sim$d, ...)
}

test_that("secondaryFit() returns a valid SecondaryFit object", {
    fit <- smallFit()
    expect_s4_class(fit, "SecondaryFit")
    expect_true(validObject(fit))
    expect_identical(names(fit@coefficients), c("(Intercept)", "x"))
    expect_identical(dim(fit@vcov), c(1L, 1L))
    expect_null(fit@prevalence)
    expect_null(fit@bootstrap)
    expect_null(fit@vcovBoot)
})

test_that("coef(), vcov() and $ read the slots", {
    fit <- smallFit(B = 4L)
    expect_identical(coef(fit), fit@coefficients)
    expect_identical(vcov(fit), fit@vcov)
    expect_identical(vcov(fit, type = "bootstrap"), fit@vcovBoot)
    expect_identical(dim(vcov(fit, type = "bootstrap")), c(2L, 2L))
    expect_identical(fit$coefficients, coef(fit))
    expect_identical(fit$disease, fit@disease)
    expect_error(fit$nothing, "slot")
})

test_that("the bootstrap covariance needs B > 0", {
    fit <- smallFit()
    expect_error(vcov(fit, type = "bootstrap"), "bootstrap")
    expect_null(fit$vcovBoot)
})

test_that("show() reports the version, sample sizes and standard errors", {
    rare <- smallFit()
    expect_output(show(rare), "rare-disease approximation")
    expect_output(show(rare), "Controls: 60  Cases: 60")
    expect_output(show(rare), "\\(Intercept\\)")
    known <- smallFit(prevalence = 0.01, B = 3L)
    expect_output(show(known), "known prevalence 0.01")
    expect_output(show(known), "Boot SE")
})

test_that("the validity method rejects inconsistent objects", {
    fit <- smallFit(B = 3L)
    bad <- fit
    bad@prevalence <- 2
    expect_error(validObject(bad), "prevalence")
    bad <- fit
    bad@vcov <- matrix(1, 2L, 2L)
    expect_error(validObject(bad), "vcov")
    bad <- fit
    bad@n <- c(60, 60)
    expect_error(validObject(bad), "controls")
    bad <- fit
    bad@vcovBoot <- NULL
    expect_error(validObject(bad), "given together")
    bad <- fit
    bad@converged <- NA
    expect_error(validObject(bad), "converged")
})

test_that("coef() and vcov() are S4 generics of the package namespace", {
    ns <- asNamespace("secondaryCC")
    expect_s4_class(get("coef", envir = ns, inherits = FALSE),
        "standardGeneric")
    expect_s4_class(get("vcov", envir = ns, inherits = FALSE),
        "standardGeneric")
})
