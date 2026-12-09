# Assisted-by: Claude Sonnet 5.5 (Anthropic). This script was written with
# this model, from the analysis script of the dev-materials branch of the
# GitHub repository, to meet the Bioconductor requirement that package data
# are documented with the code that made them.
#
# Builds data/promisLipids.rda, the case-control sample of the PROMIS serum
# lipidomics study used in the vignette.
#
# Source: MetaboLights study MTBLS4461 (Harshfield et al., 2019, Journal of
# Proteome Research, doi:10.1021/acs.jproteome.8b00786). Files needed from
# https://www.ebi.ac.uk/metabolights/MTBLS4461: s_MTBLS4461.txt (sex, age,
# diabetes) and m_MTBLS4461_DI-MS_alternating__metabolite_profiling_v2_maf.tsv
# (natural log of each lipid signal divided by the participant's total
# signal, as deposited).
#
# Source population: participants with sex, age, diabetes status and lipid
# data. Y = one lipid; X = age (decades from 54 years), its square and
# female; D = diabetes (not rare: about 38% of the population). The truth
# is the least squares fit of Y on X in the whole population. The sample is
# 400 participants with diabetes and 400 without.
#
# Run from the package root:
#     Rscript inst/scripts/make-promisLipids.R <folder with the two files>

.readTable <- function(path) {
    utils::read.delim(path, check.names = FALSE, stringsAsFactors = FALSE,
        quote = "", comment.char = "")
}

.readPopulation <- function(dataDir) {
    s <- .readTable(file.path(dataDir, "s_MTBLS4461.txt"))
    maf <- list.files(dataDir, pattern = "^m_MTBLS4461.*maf\\.tsv$",
        full.names = TRUE)
    m <- .readTable(maf[1L])
    info <- data.frame(sample = s[["Sample Name"]],
        sex = s[["Factor Value[Gender]"]],
        age = suppressWarnings(as.numeric(s[["Factor Value[Age]"]])),
        dm = s[["Factor Value[Diabetes]"]], stringsAsFactors = FALSE)
    ok <- info$sample %in% colnames(m) & info$sex %in% c("Female", "Male") &
        info$dm %in% c("Yes", "No") & !is.na(info$age)
    info <- info[ok, ]
    y <- t(as.matrix(m[, info$sample]))
    storage.mode(y) <- "double"
    name <- m$metabolite_identification
    name[name == ""] <- sprintf("m/z %.4f", m$mass_to_charge[name == ""])
    list(y = y, name = name, sample = info$sample, age = info$age,
        female = as.numeric(info$sex == "Female"),
        diabetes = as.numeric(info$dm == "Yes"))
}

# Keep lipids with at most 5% missing values; merge identical columns (one
# peak with several annotations).
.selectFeatures <- function(pop) {
    keep <- which(colMeans(is.na(pop$y)) <= 0.05)
    key <- vapply(keep, function(k) {
        paste(signif(pop$y[, k], 8), collapse = ",")
    }, character(1L))
    groups <- split(keep, factor(key, levels = unique(key)))
    first <- vapply(groups, function(g) g[1L], integer(1L))
    names <- vapply(groups, function(g) {
        paste(unique(pop$name[g]), collapse = " / ")
    }, character(1L))
    pop$y <- pop$y[, first, drop = FALSE]
    pop$name <- make.unique(unname(names), sep = " #")
    pop
}

# Least squares slopes of every lipid on (age10, age10Squared, female) in the
# whole population, complete cases for each lipid.
.populationFit <- function(pop) {
    age10 <- (pop$age - 54) / 10
    x <- cbind(age10 = age10, age10Squared = age10^2, female = pop$female)
    truth <- t(apply(pop$y, 2L, function(y) {
        ok <- !is.na(y)
        stats::lm.fit(cbind(1, x[ok, , drop = FALSE]), y[ok])$coefficients[-1L]
    }))
    colnames(truth) <- paste0("truth", c("Age10", "Age10Squared", "Female"))
    truth
}

.buildExperiment <- function(pop, truth, keep) {
    colData <- S4Vectors::DataFrame(diabetes = pop$diabetes[keep],
        age = pop$age[keep], female = pop$female[keep],
        row.names = pop$sample[keep])
    rowData <- S4Vectors::DataFrame(truth, row.names = pop$name)
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(logSignal = t(pop$y[keep, ])), colData = colData,
        rowData = rowData)
    rownames(se) <- pop$name
    S4Vectors::metadata(se) <- list(
        prevalence = mean(pop$diabetes),
        populationSize = length(pop$diabetes),
        populationCases = sum(pop$diabetes),
        source = "MetaboLights MTBLS4461 (PROMIS)")
    se
}

main <- function(dataDir) {
    pop <- .selectFeatures(.readPopulation(dataDir))
    truth <- .populationFit(pop)
    RNGkind("L'Ecuyer-CMRG")
    set.seed(20261205)
    keep <- c(sample(which(pop$diabetes == 1), 400L),
        sample(which(pop$diabetes == 0), 400L))
    promisLipids <- .buildExperiment(pop, truth, keep)
    dir.create("data", showWarnings = FALSE)
    save(promisLipids, file = file.path("data", "promisLipids.rda"),
        compress = "xz")
    cat("population:", length(pop$diabetes), " lipids:", ncol(pop$y),
        " sample:", length(keep), "\n")
    invisible(list(keep = keep, truth = truth, pop = pop))
}

if (!interactive()) {
    args <- commandArgs(trailingOnly = TRUE)
    main(args[1L])
}
