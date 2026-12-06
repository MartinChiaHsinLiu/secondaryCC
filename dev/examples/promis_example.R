#!/usr/bin/env Rscript
# Real-data example 2: PROMIS serum lipidomics.
# Data: MetaboLights MTBLS4461 (Harshfield et al. 2019, J Proteome Res,
# doi:10.1021/acs.jproteome.8b00786): s_MTBLS4461.txt (sex, age, diabetes)
# and the MAF table (natural log of each lipid signal divided by the
# participant's total signal, as deposited).
# Source population: participants with sex, age, diabetes status and lipid
# data. y = one lipid; x = age (decades from 54 years), its square and
# female; disease = diabetes (38% of the population, so not rare).
# Truth: least squares of y on x in the whole population.
#   part1: one case-control sample (400 with diabetes, 400 without), all
#          lipids with at most 5% missing values (duplicate peaks merged).
#   part2: repeated case-control samples for the four lipids most strongly
#          associated with diabetes (two positive, two negative).
# Run from the package folder:
#     Rscript dev/examples/promis_example.R <data dir> part1 [cores]
#     Rscript dev/examples/promis_example.R <data dir> part2 [draws] [cores]
# Output: dev/examples/promis_part1.rds, dev/examples/promis_part2.rds

for (f in list.files("R", full.names = TRUE)) source(f)
args <- commandArgs(trailingOnly = TRUE)
DATA_DIR <- args[1L]
PART <- args[2L]
optArg <- function(i, default) {
    if (length(args) >= i) as.integer(args[i]) else default
}
DRAWS <- if (PART == "part2") optArg(3L, 200L) else 0L
CORES <- if (PART == "part2") optArg(4L, 2L) else optArg(3L, 2L)
N_GROUP <- 400L
TERMS <- c("age", "age2", "female")
METHODS <- c("pooled", "controls", "ipw", "rare", "prevalence")

readTable <- function(path) {
    utils::read.delim(path, check.names = FALSE, stringsAsFactors = FALSE,
        quote = "", comment.char = "")
}

readPopulation <- function(dataDir) {
    s <- readTable(file.path(dataDir, "s_MTBLS4461.txt"))
    maf <- list.files(dataDir, pattern = "^m_MTBLS4461.*maf\\.tsv$",
        full.names = TRUE)
    m <- readTable(maf[1L])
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
    age10 <- (info$age - 54) / 10
    x <- cbind(age = age10, age2 = age10^2,
        female = as.numeric(info$sex == "Female"))
    list(y = y, name = name, x = x, d = as.numeric(info$dm == "Yes"),
        nAll = nrow(s))
}

# Keep lipids with at most 5% missing values; merge identical columns
# (one peak with several annotations).
selectFeatures <- function(pop) {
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
    pop$name <- unname(names)
    pop$nRaw <- length(pop$name)
    pop
}

olsCoef <- function(y, x) {
    fit <- stats::lm.fit(cbind(1, x), y)
    res <- fit$residuals
    xtx <- solve(crossprod(cbind(1, x)))
    s2 <- sum(res^2) / (length(y) - ncol(x) - 1L)
    list(est = fit$coefficients[-1L], se = sqrt(diag(xtx) * s2)[-1L])
}

ipwCoef <- function(y, x, d, prevalence) {
    w <- ifelse(d == 1, prevalence / sum(d), (1 - prevalence) / sum(1 - d))
    xm <- cbind(1, x)
    beta <- solve(crossprod(xm * w, xm), crossprod(xm * w, y))
    u <- xm * drop(w * (y - xm %*% beta))
    for (g in c(0, 1)) {
        uk <- u[d == g, , drop = FALSE]
        u[d == g, ] <- sweep(uk, 2L, colMeans(uk))
    }
    bread <- solve(crossprod(xm * w, xm))
    vc <- bread %*% crossprod(u) %*% bread
    list(est = drop(beta)[-1L], se = sqrt(diag(vc))[-1L])
}

fitMethods <- function(y, x, d, prevalence) {
    ok <- !is.na(y)
    y <- y[ok]
    x <- x[ok, , drop = FALSE]
    d <- d[ok]
    cc <- function(p) {
        fit <- secondaryFit(y, x, d, prevalence = p)
        list(est = fit$coefficients[-1L], se = sqrt(diag(fit$vcov)))
    }
    res <- list(pooled = olsCoef(y, x),
        controls = olsCoef(y[d == 0], x[d == 0, , drop = FALSE]),
        ipw = ipwCoef(y, x, d, prevalence), rare = cc(NULL),
        prevalence = cc(prevalence))
    unlist(lapply(res, function(r) {
        c(stats::setNames(r$est, paste0("est.", TERMS)),
            stats::setNames(r$se, paste0("se.", TERMS)))
    }))
}

populationSummary <- function(pop) {
    truth <- t(apply(pop$y, 2L, function(y) {
        ok <- !is.na(y)
        olsCoef(y[ok], pop$x[ok, , drop = FALSE])$est
    }))
    zDisease <- apply(pop$y, 2L, function(y) {
        fit <- stats::glm(pop$d ~ scale(y) + pop$x, family = stats::binomial())
        summary(fit)$coefficients[2L, 3L]
    })
    list(truth = truth, zDisease = zDisease, n = nrow(pop$y),
        cases = sum(pop$d), prevalence = mean(pop$d))
}

drawSample <- function(d) {
    c(sample(which(d == 1), N_GROUP), sample(which(d == 0), N_GROUP))
}

part1 <- function(pop, ps) {
    k <- drawSample(pop$d)
    res <- parallel::mclapply(seq_len(ncol(pop$y)), function(j) {
        tryCatch(fitMethods(pop$y[k, j], pop$x[k, ], pop$d[k],
            ps$prevalence), error = function(e) NULL)
    }, mc.cores = CORES)
    failed <- which(vapply(res, is.null, logical(1L)))
    est <- do.call(rbind, res[setdiff(seq_along(res), failed)])
    list(sample = k, estimates = est, failed = failed,
        features = setdiff(seq_along(res), failed))
}

part2 <- function(pop, ps) {
    z <- ps$zDisease
    pick <- c(order(z, decreasing = TRUE)[seq_len(2L)], order(z)[seq_len(2L)])
    draws <- parallel::mclapply(seq_len(DRAWS), function(r) {
        k <- drawSample(pop$d)
        out <- lapply(pick, function(j) {
            tryCatch(fitMethods(pop$y[k, j], pop$x[k, ], pop$d[k],
                ps$prevalence), error = function(e) NULL)
        })
        if (any(vapply(out, is.null, logical(1L)))) return(NULL)
        out
    }, mc.cores = CORES, mc.set.seed = TRUE)
    failed <- sum(vapply(draws, is.null, logical(1L)))
    draws <- draws[!vapply(draws, is.null, logical(1L))]
    perLipid <- lapply(seq_along(pick), function(i) {
        do.call(rbind, lapply(draws, function(dr) dr[[i]]))
    })
    list(pick = pick, draws = perLipid, failed = failed)
}

main <- function() {
    pop <- selectFeatures(readPopulation(DATA_DIR))
    ps <- populationSummary(pop)
    cat("population:", ps$n, " diabetes:", ps$cases, " prevalence:",
        round(ps$prevalence, 4), " lipids:", ncol(pop$y), "\n")
    RNGkind("L'Ecuyer-CMRG")
    set.seed(20261205)
    out <- if (PART == "part1") part1(pop, ps) else part2(pop, ps)
    out$population <- ps
    out$names <- pop$name
    out$nSamplesFile <- pop$nAll
    saveRDS(out, file.path("dev", "examples", paste0("promis_", PART, ".rds")))
    nFailed <- if (PART == "part1") length(out$failed) else out$failed
    cat("done; failed:", nFailed, "\n")
}

main()
