#' Distance transforms
#' 
#' The Euclidean distance transform produces an array like its argument, but
#' with element values representing the Euclidean distance to the nearest
#' nonzero element. The input is treated as logically binary, with all nonzero
#' values treated as "on", and all zeroes as "off".
#' 
#' @param x Any object. For the default method, this must be coercible to an
#'   array.
#' @param \dots Additional arguments to methods. The default method does not
#'   accept any, and will give an error.
#' @param pixdim An optional numeric vector or logical value. In the former
#'   case it will be taken as giving the physical size of the array elements of
#'   \code{x} along each dimension, and these will be incorporated into the
#'   distance calculation. If \code{TRUE}, the default, the \code{"pixdim"}
#'   attribute of \code{x} will be used for this purpose, if it is present.
#'   Otherwise, if \code{x} is an image from the \code{imply} package, its
#'   voxel size will be used, with any non-spatial dimensions given unit size.
#'   If \code{FALSE}, any such information will be ignored, and distances will
#'   always be counted in array elements, with all dimensions treated equally.
#' @param signed Logical value. If \code{TRUE}, the signed distance transform
#'   is returned, such that distances from the region boundary are negative
#'   within the region and positive outside. Otherwise, distances are zero
#'   within the region.
#' @param threads If a positive integer, and a parallel backend is available,
#'   the number of threads to use during the calculation. The default is
#'   serial (single-threaded) execution.
#' @return An array of the same dimension as the original, whose elements give
#'   the Euclidean distance from that element to the nearest "on" element in
#'   the original.
#' 
#' @examples
#' x <- c(0,0,1,0,0,0,1,1,1,0,0)
#' distanceTransform(x)
#' distanceTransform(x, pixdim=2)
#' @author Jon Clayden <code@@clayden.org>
#' @references This implementation is based on the "marching parabolas"
#'   algorithm described by Felzenszwalb and Huttenlocher in the paper below.
#'   
#'   P.F. Felzenszwalb & D.P. Huttenlocher (2012). Distance transforms of
#'   sampled functions. Theory of Computing 8(19):415-428.
#' @export
distanceTransform <- function (x, ...)
{
    UseMethod("distanceTransform")
}

#' @rdname distanceTransform
#' @export
distanceTransform.default <- function (x, pixdim = TRUE, signed = FALSE, threads = getOption("mmand.threads"), ...)
{
    rejectExtraArguments(...)
    
    # Must be read before as.array(), which drops an imply image's geometry
    voxelSize <- implyVoxelSize(x)
    
    original <- x
    x <- as.array(x)
    if (!is.numeric(x) && !is.logical(x))
        stop("Array must be numeric")
    
    # An explicit "pixdim" attribute takes precedence over imply geometry. The
    # geometry only covers the spatial dimensions, so any others are given unit
    # size, as they would be for a short "pixdim" attribute
    if (isTRUE(pixdim) && is.null(attr(x, "pixdim")) && !is.null(voxelSize))
        attr(x, "pixdim") <- c(voxelSize, rep(1, max(0L, length(dim(x)) - length(voxelSize))))
    
    if (is.numeric(pixdim))
    {
        if (length(pixdim) == length(dim(x)))
        {
            attr(x, "pixdim") <- pixdim
            pixdim <- TRUE
        }
        else
        {
            warning("Specified pixdim vector is of the wrong length - ignoring it")
            pixdim <- FALSE
        }
    }
    
    binaryStatus <- isBinary(x)
    if (signed)
    {
        if (!isTRUE(binaryStatus))
        {
            x <- binarise(x, threads=threads)
            value <- 1
        }
        else
            value <- attr(binaryStatus, "value")
        returnValue <- .Call(C_distance_transform, x, pixdim, threads) - .Call(C_distance_transform, value-x, pixdim, threads)
    }
    else
        returnValue <- .Call(C_distance_transform, x, pixdim, threads)
    
    if (length(dim(x)) > 1)
        dim(returnValue) <- dim(x)
    
    return (restoreGeometry(returnValue, original))
}
