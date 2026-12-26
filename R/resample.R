#' Resample an array
#' 
#' The \code{resample} function uses a kernel function to resample a target
#' array. This can be thought of as a generalisation of array indexing which
#' allows fractional indices. It is (S3) generic. The \code{rescale} function
#' is an alternative interface for the common case where the image is being
#' scaled to a new size.
#' 
#' @param x Any object. For the default method, this must be coercible to an
#'   array.
#' @param points Either a matrix giving the points to sample at, one per row,
#'   or a list giving the locations on each axis, which will be made into a grid.
#' @param kernel A kernel function object, used to provide coefficients for
#'   each resampled value, or the name of one.
#' @param pointType A string giving the type of the point specification being
#'   used. Usually can be left as \code{"auto"}.
#' @param threads If a positive integer, and a parallel backend is available,
#'   the number of threads to use during the calculation. The default is
#'   serial (single-threaded) execution.
#' @param factor A vector of scale factors, which will be recycled to the
#'   dimensionality of \code{x}.
#' @param \dots Additional options. For \code{rescale}, these are passed to
#'   \code{resample}. For the default method, they are taken as parameters for
#'   the kernel, if it is specified by name, and anything else is an error.
#' @return If a generalised sampling scheme is used (i.e. with \code{points} a
#'   matrix), the result is a vector of sampled values. For a grid scheme (i.e.
#'   with \code{points} a list, including for \code{rescale}), it is a
#'   resampled array. If \code{x} is an image from the \code{imply} package, a
#'   grid result is a dense image whose geometry places each new voxel where
#'   it was sampled from, provided the points are evenly spaced along each
#'   spatial axis; otherwise the result is a plain array, with a warning.
#' 
#' @examples
#' resample(c(0,0,1,0,0), seq(0.75,5.25,0.5), triangleKernel())
#' @author Jon Clayden <code@@clayden.org>
#' @seealso \code{\link{kernels}} for kernel-generating functions.
#' @export
resample <- function (x, points, kernel, ...)
{
    UseMethod("resample")
}

#' @rdname resample
#' @export
resample.default <- function (x, points, kernel, pointType = c("auto","general","grid"), threads = getOption("mmand.threads"), ...)
{
    original <- x
    x <- as.array(x)
    if (!is.numeric(x) && !is.logical(x))
        stop("Target array must be numeric")
    
    # Extra arguments can only be parameters for a kernel given by name
    kernel <- kernelFunction(kernel, ...)
    
    nDims <- length(dim(x))
    
    if (nDims == 1 && !is.matrix(points) && !is.list(points))
        points <- list(points)
    
    pointType <- match.arg(pointType)
    if (pointType == "general" && (!is.matrix(points) || ncol(points) != nDims))
        stop("Points must be specified as a matrix with ", nDims, " column(s)")
    else if (pointType == "grid" && (!is.list(points) || length(points) != nDims))
        stop("Points must be specified as a list of length ", nDims)
    else if (pointType == "auto")
    {
        if (is.matrix(points) && ncol(points) == nDims)
            pointType <- "general"
        else if (is.list(points) && length(points) == nDims)
            pointType <- "grid"
        else
            stop("Point specification is not valid")
    }
    
    # Sampling at arbitrary points gives a vector, with no geometry, while a
    # grid gives an image if its geometry can be described
    if (pointType == "grid" && isImplyImage(original))
    {
        geometry <- resampledGeometry(original, points)
        if (is.null(geometry))
        {
            warning("Resampling grid is not evenly spaced along every spatial axis, so the result will have no image geometry")
            geometry <- FALSE
        }
    }
    else
        geometry <- FALSE
    
    if (is.matrix(points))
        points <- points - 1
    else if (is.list(points))
        points <- lapply(points, "-", 1)
    
    result <- .Call(C_resample, x, kernel, list(type=pointType,points=points), threads)
    
    if (is.list(points) && (nDims > 1 || !isFALSE(geometry)))
        dim(result) <- sapply(points, length)
    
    return (restoreGeometry(result, original, geometry))
}

#' @rdname resample
#' @export
rescale <- function (x, factor, kernel, ...)
{
    # An imply image is passed on as it is, so that resample() can give the
    # result a geometry
    if (!isImplyImage(x))
        x <- as.array(x)
    dims <- dim(x)
    nDims <- length(dims)
    
    if (length(factor) < nDims)
        factor <- rep(factor, length.out=nDims)
    
    points <- lapply(seq_len(nDims), function(i) {
        # Round up, unless the length is only above a whole number due to
        # floating-point error, as for 100 * 1.1
        newLength <- dims[i] * factor[i]
        nearest <- round(newLength)
        if (nearest < 1 || abs(newLength - nearest) > 1e-8 * nearest)
            nearest <- ceiling(newLength)
        newLength <- nearest
        locs <- seq(0.5, dims[i]+0.5, length.out=newLength+1)
        locs <- locs + diff(locs[1:2]) / 2
        locs <- locs[1:newLength]
    })
    
    resample(x, points, kernel, ...)
}

#' Get neighbourhood information for an array
#' 
#' This function provides information about the structure of a neighbourhood of
#' a given width within a specified array.
#' 
#' @param x An object that can be coerced to an array.
#' @param width A vector giving the width of the neighbourhood in each
#'   dimension, which will be recycled if necessary. Must not be greater than
#'   the size of the array. Even values are rounded up to the next odd integer.
#' @return A list with the following elements.
#'     \item{widths}{The width of the neighbourhood along each dimension,
#'       after any recycling and rounding up.}
#'     \item{size}{The number of pixels within the neighbourhood.}
#'     \item{locs}{A matrix giving the coordinates of each neighbourhood pixel
#'       relative to the centre pixel, one per row.}
#'     \item{offsets}{Vector offsets of the neighbourhood values within
#'       \code{x}.}
#' 
#' @author Jon Clayden <code@@clayden.org>
#' @export
neighbourhood <- function (x, width)
{
    x <- as.array(x)
    
    nDims <- length(dim(x))
    if (length(width) < nDims)
        width <- rep(width, length.out=nDims)
    if (any(width > dim(x)))
        stop("Requested neighbourhood is larger than the data")
    
    return (.Call(C_get_neighbourhood, x, as.integer(width)))
}
