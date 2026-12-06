#!/usr/bin/env Rscript
# Export simulation results to JSON for the explainer build.
# Run from the package folder:  Rscript dev/explainer/export_results.R

quantileTable <- function(draws, methods, terms) {
    out <- lapply(methods, function(m) {
        est <- draws[, paste0(m, ".est.", terms), drop = FALSE]
        q <- apply(est, 2L, stats::quantile, probs = c(0.025, 0.975))
        data.frame(method = m, term = terms, q025 = q[1L, ], q975 = q[2L, ],
            row.names = NULL)
    })
    do.call(rbind, out)
}

exportSpec <- function(spec) {
    d <- readRDS(file.path("dev", "examples", paste0("nhanes_", spec, ".rds")))
    terms <- names(d$truth)
    methods <- unique(d$summary$method)
    smry <- merge(d$summary, quantileTable(d$draws, methods, terms),
        by = c("method", "term"), sort = FALSE)
    list(spec = spec, n = d$n, cases = d$cases, prevalence = d$prevalence,
        truth = as.list(d$truth), draws = nrow(d$draws), failed = d$failed,
        summary = smry, single = as.list(d$single))
}

promisMethods <- c("pooled", "controls", "ipw", "rare", "prevalence")
promisTerms <- c("age", "age2", "female")

# Part 1: one case-control sample, all lipids.
exportPromis1 <- function(path) {
    d <- readRDS(path)
    feat <- d$features
    truth <- d$population$truth[feat, , drop = FALSE]
    est <- d$estimates
    perLipid <- data.frame(name = d$names[feat],
        zDisease = d$population$zDisease[feat], stringsAsFactors = FALSE)
    for (tm in promisTerms) perLipid[[paste0("truth.", tm)]] <- truth[, tm]
    perLipid <- cbind(perLipid, as.data.frame(est))
    cover <- expand.grid(method = promisMethods, term = promisTerms,
        stringsAsFactors = FALSE)
    cover$cover95 <- mapply(function(m, tm) {
        e <- est[, paste0(m, ".est.", tm)]
        s <- est[, paste0(m, ".se.", tm)]
        mean(abs(e - truth[, tm]) <= 1.96 * s)
    }, cover$method, cover$term)
    list(n = d$population$n, cases = d$population$cases,
        prevalence = d$population$prevalence, lipids = nrow(est),
        failed = length(d$failed), samplesInFile = d$nSamplesFile,
        perLipid = perLipid, coverage = cover)
}

# Part 2: repeated samples for four lipids.
exportPromis2 <- function(path) {
    d <- readRDS(path)
    out <- lapply(seq_along(d$pick), function(i) {
        j <- d$pick[i]
        dr <- d$draws[[i]]
        truth <- d$population$truth[j, ]
        rows <- expand.grid(method = promisMethods, term = promisTerms,
            stringsAsFactors = FALSE)
        stats1 <- t(mapply(function(m, tm) {
            e <- dr[, paste0(m, ".est.", tm)]
            s <- dr[, paste0(m, ".se.", tm)]
            c(truth = truth[[tm]], mean = mean(e), sd = stats::sd(e),
                meanSE = mean(s), cover95 = mean(abs(e - truth[[tm]]) <=
                1.96 * s), q025 = stats::quantile(e, 0.025)[[1L]],
                q975 = stats::quantile(e, 0.975)[[1L]])
        }, rows$method, rows$term))
        rows <- cbind(rows, stats1)
        rows$relBias <- (rows$mean - rows$truth) / abs(rows$truth)
        list(name = d$names[j], zDisease = d$population$zDisease[j],
            summary = rows)
    })
    list(draws = nrow(d$draws[[1L]]), failed = d$failed, lipids = out)
}

main <- function() {
    res <- lapply(c("quadratic", "linear"), exportSpec)
    names(res) <- c("quadratic", "linear")
    jsonlite::write_json(res, file.path("dev", "explainer",
        "nhanes_results.json"), digits = NA, auto_unbox = TRUE,
        pretty = TRUE)
    zfile <- file.path("dev", "z_simulation.rds")
    if (file.exists(zfile)) {
        z <- readRDS(zfile)
        jsonlite::write_json(list(prevalence = z$prevalence,
            draws = nrow(z$draws), failed = z$failed, summary = z$summary),
            file.path("dev", "explainer", "z_simulation.json"), digits = NA,
            auto_unbox = TRUE, pretty = TRUE)
    }
    p1 <- file.path("dev", "examples", "promis_part1.rds")
    p2 <- file.path("dev", "examples", "promis_part2.rds")
    if (file.exists(p1)) {
        res <- list(part1 = exportPromis1(p1),
            part2 = if (file.exists(p2)) exportPromis2(p2) else NULL)
        jsonlite::write_json(res, file.path("dev", "explainer",
            "lipid_results.json"), digits = NA, auto_unbox = TRUE,
            pretty = FALSE, null = "null")
    }
    cat("exported\n")
}

main()
