# Assisted-by: Claude Opus 5.5 (Anthropic), which wrote the tests in this file,
# and Claude Sonnet 5.5 (Anthropic), used for code format cleanup to meet the
# Bioconductor package requirements.

makeSE <- function() {
    set.seed(8)
    sim <- simulateCaseControl(150L, 150L, thetaY = 0.5)
    n <- length(sim$y)
    lipids <- rbind(a = sim$y, b = 0.5 * sim$x[, 1L] + stats::rnorm(n))
    lipids["b", seq_len(4)] <- NA
    cd <- S4Vectors::DataFrame(status = sim$d, bmi = sim$x[, 1L],
        sex = factor(rep(c("F", "M"), length.out = n)))
    list(se = SummarizedExperiment::SummarizedExperiment(
        assays = list(lipid = lipids), colData = cd), sim = sim)
}

test_that("each feature matches secondaryFit on its complete cases", {
    obj <- makeSE()
    res <- secondaryFitSE(obj$se, "status", "bmi",
        BPPARAM = BiocParallel::SerialParam())
    expect_identical(nrow(res), 2L)
    direct <- secondaryFit(obj$sim$y, obj$sim$x, obj$sim$d)
    expect_equal(res$estimate[1L], unname(direct$coefficients[2L]))
    expect_equal(res$se[1L], unname(sqrt(direct$vcov[1L, 1L])))
    y <- SummarizedExperiment::assay(obj$se)["b", ]
    ok <- !is.na(y)
    direct2 <- secondaryFit(y[ok], obj$sim$x[ok, , drop = FALSE],
        obj$sim$d[ok])
    expect_equal(res$estimate[2L], unname(direct2$coefficients[2L]))
    expect_identical(res$nControls + res$nCases, c(300L, 296L))
})

test_that("factor covariates are expanded and inputs are checked", {
    obj <- makeSE()
    res <- secondaryFitSE(obj$se, "status", c("bmi", "sex"),
        BPPARAM = BiocParallel::SerialParam())
    expect_identical(res$term, rep(c("bmi", "sexM"), 2L))
    expect_error(secondaryFitSE(obj$se, "status", "age"), "colData")
    expect_error(secondaryFitSE(matrix(0, 2, 2), "status", "bmi"),
        "SummarizedExperiment")
    bad <- obj$se
    bad$status <- bad$status + 1
    expect_error(secondaryFitSE(bad, "status", "bmi"), "0/1")
})

test_that("diseaseCovariates are passed on as z", {
    obj <- makeSE()
    res <- secondaryFitSE(obj$se, "status", "bmi", diseaseCovariates = "sex",
        BPPARAM = BiocParallel::SerialParam())
    sexM <- as.numeric(obj$se$sex == "M")
    direct <- secondaryFit(obj$sim$y, obj$sim$x, obj$sim$d,
        z = matrix(sexM, ncol = 1L, dimnames = list(NULL, "sexM")))
    expect_equal(res$estimate[1L], unname(direct$coefficients[2L]))
    expect_equal(res$se[1L], unname(sqrt(direct$vcov[1L, 1L])))
})
