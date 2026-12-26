#' Check for a centrosymmetric array
#' 
#' This function checks whether a numeric array is centrosymmetric, meaning
#' that it is unchanged by reversing the order of its elements along every
#' dimension at once. This applies to arrays of any dimensionality, and differs
#' from the symmetry tested by \code{\link{isSymmetric}}, which compares a
#' matrix to its transpose. \code{isCentrosymmetric} is the preferred name, with
#' \code{symmetric} retained for compatibility with earlier versions of the
#' package.
#' 
#' Missing values are treated as matching only each other. In a kernel array
#' they represent elements that are not part of the kernel.
#' 
#' @param x An object that can be coerced to a numeric array.
#' @return A logical value indicating whether the array is centrosymmetric or
#'   not.
#' 
#' @examples
#' isCentrosymmetric(c(1,2,1))
#' 
#' # Centrosymmetric, but not equal to its transpose
#' x <- matrix(c(0,0,0,1,1,1,0,0,0), 3, 3)
#' isCentrosymmetric(x)
#' isSymmetric(x)
#' @author Jon Clayden <code@@clayden.org>
#' @aliases symmetric
#' @export isCentrosymmetric symmetric
isCentrosymmetric <- symmetric <- function (x)
{
    x <- as.array(x)
    if (!is.numeric(x) && !is.logical(x))
        stop("Array must be numeric")
    
    return (.Call(C_is_symmetric, x))
}

#' Find connected components
#' 
#' The \code{components} function finds connected components in a numeric
#' array. The kernel determines which neighbours are considered connected (e.g.
#' including or excluding diagonal neighbours), and will usually have width 3
#' in each dimension.
#' 
#' @param x Any object. For the default method, this must be coercible to an
#'   array.
#' @param kernel An object representing the kernel to be used, which must be
#'   coercible to an array. It must have odd width in all dimensions, but does
#'   not have to be isotropic in size. The kernel's dimensionality may be less
#'   than that of the target array, \code{x}. See \code{\link{kernels}} for
#'   kernel-generating functions.
#' @param threads If a positive integer, and a parallel backend is available,
#'   the number of threads to use during the calculation. The default is
#'   serial (single-threaded) execution.
#' @param \dots Additional arguments to methods. The default method does not
#'   accept any, and will give an error.
#' @return An integer array of the same dimension as the original, whose
#'   elements identify the component to which each element in the array
#'   belongs. Components are numbered from 1, in order of their first element
#'   in storage order. Zero and \code{NA} values in the original array will
#'   result in \code{NA}s.
#' 
#' @examples
#' x <- c(0,0,1,0,0,0,1,1,1,0,0)
#' k <- c(1,1,1)
#' components(x,k)
#' @author Jon Clayden <code@@clayden.org>
#' @seealso \code{\link{kernels}} for kernel-generating functions.
#' @export
components <- function (x, kernel, ...)
{
    UseMethod("components")
}

#' @rdname components
#' @export
components.default <- function (x, kernel, threads = getOption("mmand.threads"), ...)
{
    rejectExtraArguments(...)
    
    original <- x
    x <- as.array(x)
    if (!is.numeric(x) && !is.logical(x))
        stop("Target array must be numeric")
    
    if (!isKernelArray(kernel))
        kernel <- kernelArray(kernel)
    
    if (any(dim(kernel) %% 2 != 1))
        stop("Kernel must have odd width in all dimensions")
    
    if (!isCentrosymmetric(kernel))
        stop("Kernel must be symmetric")
    
    if (length(dim(kernel)) < length(dim(x)))
        dim(kernel) <- c(dim(kernel), rep(1,length(dim(x))-length(dim(kernel))))
    else if (length(dim(kernel)) > length(dim(x)))
        stop("Kernel has greater dimensionality than the target array")
    
    storage.mode(x) <- "double"
    
    returnValue <- .Call(C_connected_components, x, kernel, threads)
    
    if (length(dim(x)) > 1)
        dim(returnValue) <- dim(x)
    
    return (restoreGeometry(returnValue, original))
}
