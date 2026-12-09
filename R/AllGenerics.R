# Assisted-by: Claude Sonnet 5.5 (Anthropic). The S4 generics below were
# written with this model when the result object was converted from S3 to S4
# to meet the Bioconductor package requirements.

# coef() and vcov() are S3 generics of the stats package. They are made S4
# generics here, in this package, so that calls inside the package reach the
# S4 methods of "SecondaryFit" whichever packages (for example stats4, which
# SummarizedExperiment loads) have made S4 generics of them before.
setGeneric("coef")
setGeneric("vcov")
