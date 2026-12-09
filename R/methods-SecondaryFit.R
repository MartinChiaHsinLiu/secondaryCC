# Assisted-by: Claude Sonnet 5.5 (Anthropic). The S4 methods below were
# written with this model when the result object was converted from S3 to S4
# to meet the Bioconductor package requirements.

#' @rdname SecondaryFit-class
#' @param object A \code{SecondaryFit} object.
#' @exportMethod show
setMethod("show", "SecondaryFit", function(object) {
    prevalence <- object@prevalence
    type <- if (is.null(prevalence)) {
        "rare-disease approximation"
    } else {
        paste0("known prevalence ", format(prevalence))
    }
    cat("Secondary regression from case-control data (", type, ")\n",
        sep = "")
    cat("Controls:", object@n[["controls"]], " Cases:", object@n[["cases"]],
        "\n")
    est <- cbind(Estimate = object@coefficients,
        SE = c(NA_real_, sqrt(diag(object@vcov))))
    if (!is.null(object@vcovBoot)) {
        est <- cbind(est, `Boot SE` = sqrt(diag(object@vcovBoot)))
    }
    print(est)
    if (!isTRUE(object@converged)) {
        cat("Warning: the fit did not converge\n")
    }
    invisible(NULL)
})

#' @rdname SecondaryFit-class
#' @param ... Not used.
#' @exportMethod coef
setMethod("coef", "SecondaryFit", function(object, ...) {
    object@coefficients
})

#' @rdname SecondaryFit-class
#' @param type \code{"asymptotic"} for the covariance of the slopes from
#'     Theorem 1, or \code{"bootstrap"} for the bootstrap covariance of all
#'     coefficients.
#' @exportMethod vcov
setMethod("vcov", "SecondaryFit",
    function(object, type = c("asymptotic", "bootstrap"), ...) {
        type <- match.arg(type)
        if (type == "asymptotic") {
            return(object@vcov)
        }
        if (is.null(object@vcovBoot)) {
            stop("no bootstrap was run; use 'B' in secondaryFit()")
        }
        object@vcovBoot
    }
)

#' @rdname SecondaryFit-class
#' @param x A \code{SecondaryFit} object.
#' @param name Name of a slot.
#' @exportMethod $
setMethod("$", "SecondaryFit", function(x, name) {
    methods::slot(x, name)
})
