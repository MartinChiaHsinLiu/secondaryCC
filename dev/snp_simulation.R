## Simulation behind the example in "Why a correction is needed" (README and
## vignette): does a SNP change the level of log 25(OH)D? By construction it
## does not, so the true slope is 0.
##
## Population: 1,000,000 men with a disease prevalence of 1%.
##   * 30% carry the SNP; a carrier has odds ratio exp(0.647) = 1.91.
##   * The outcome Y (log 25(OH)D) has SD 0.3, and the disease odds ratio is
##     exp(-1) = 0.37 per SD of Y, that is thetaY = -1 / 0.3 = -3.33.
##   * The SNP has no effect on Y.
## Each study draws 749 cases and 781 controls and estimates the slope of Y on
## the SNP three ways: pooled OLS, OLS in the controls only, and secondaryCC
## with the known prevalence. All numbers are assumed for illustration; they
## are not the paper's data.
##
## Usage, from the repository root (about 10 minutes on 2 cores):
##     Rscript dev/snp_simulation.R 200 > dev/snp_simulation.log
## One row per study is written to dev/snp_simulation.csv. The seeds are
## 101, 102, ..., so the results can be reproduced.
library(secondaryCC)
library(parallel)

makePopulation <- function(N, q = 0.3, sdY = 0.3, thetaG = 0.647,
    thetaE = -1, prevalence = 0.01) {
    g <- rbinom(N, 1, q)
    e <- rnorm(N)
    lin <- thetaG * g + thetaE * e
    theta0 <- uniroot(function(t) mean(plogis(t + lin)) - prevalence,
        c(-20, 0))$root
    d <- rbinom(N, 1, plogis(theta0 + lin))
    data.frame(y = 3.4 + sdY * e, g = g, d = d)
}

oneStudy <- function(seed, N = 1e6, nCase = 749, nCtrl = 781,
    prevalence = 0.01) {
    set.seed(seed)
    pop <- makePopulation(N, prevalence = prevalence)
    keep <- c(sample(which(pop$d == 1), nCase),
        sample(which(pop$d == 0), nCtrl))
    s <- pop[keep, ]
    pooled <- summary(lm(y ~ g, data = s))$coefficients["g", ]
    ctrl <- summary(lm(y ~ g, data = s[s$d == 0, ]))$coefficients["g", ]
    fit <- secondaryFit(y = s$y, x = cbind(g = s$g), d = s$d,
        prevalence = prevalence)
    est <- unname(fit$coefficients["g"])
    se <- unname(sqrt(diag(fit$vcov))["g"])
    c(pooled = pooled[["Estimate"]], pooledP = pooled[["Pr(>|t|)"]],
        ctrl = ctrl[["Estimate"]], ctrlP = ctrl[["Pr(>|t|)"]],
        cc = est, ccSE = se, ccP = 2 * pnorm(-abs(est / se)),
        thetaY = unname(fit$disease["thetaY"]),
        thetaG = unname(fit$disease["g"]),
        conv = as.numeric(fit$converged))
}

summariseRuns <- function(res) {
    data.frame(
        method = c("pooled OLS", "controls only", "secondaryCC"),
        mean = c(mean(res[, "pooled"]), mean(res[, "ctrl"]),
            mean(res[, "cc"])),
        sd = c(sd(res[, "pooled"]), sd(res[, "ctrl"]), sd(res[, "cc"])),
        reject = c(mean(res[, "pooledP"] < 0.05), mean(res[, "ctrlP"] < 0.05),
            mean(res[, "ccP"] < 0.05)))
}

args <- commandArgs(trailingOnly = TRUE)
nRep <- if (length(args) >= 1) as.integer(args[1]) else 200L
seeds <- seq_len(nRep) + 100L
t0 <- Sys.time()
res <- do.call(rbind, mclapply(seeds, oneStudy, mc.cores = 2))
cat("studies:", nRep, " elapsed (s):",
    round(as.numeric(Sys.time() - t0, units = "secs")), "\n")
print(summariseRuns(res), digits = 3, row.names = FALSE)
cat("mean SE of secondaryCC:", round(mean(res[, "ccSE"]), 4), "\n")
cat("mean thetaY (truth -3.33):", round(mean(res[, "thetaY"]), 2),
    " mean thetaG (truth 0.647):", round(mean(res[, "thetaG"]), 3),
    " all converged:", all(res[, "conv"] == 1), "\n")
write.csv(data.frame(seed = seeds, res), "dev/snp_simulation.csv",
    row.names = FALSE)
