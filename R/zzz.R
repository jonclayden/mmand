#' @importFrom Rcpp evalCpp
#' @importFrom grDevices dev.new dev.off dev.size grey rgb
#' @importFrom graphics abline image par plot
#' @importFrom stats dnorm kmeans runif
#' @useDynLib mmand, .registration = TRUE, .fixes = "C_"
NULL

# Methods must accept "..." for consistency with their generics, but anything
# left over by the time it reaches a default method is most likely a mistake,
# such as a misspelt argument name, which should not pass silently
rejectExtraArguments <- function (...)
{
    if (...length() > 0)
    {
        labels <- names(list(...))
        if (is.null(labels))
            labels <- rep("", ...length())
        labels <- ifelse(labels == "", "(unnamed)", paste0("\"",labels,"\""))
        stop("Unused argument(s): ", paste(labels,collapse=", "), call.=FALSE)
    }
}
