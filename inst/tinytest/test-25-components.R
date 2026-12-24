# Connected components
data <- c(0,0,1,0,0,0,1,1,1,0,0)
kernel <- c(1,1,1)

# Components are numbered in order of their first element
expect_true(isCentrosymmetric(kernel))
expect_identical(components(data,kernel), c(NA,NA,1L,NA,NA,NA,2L,2L,2L,NA,NA))

# 1 1 0
# 1 0 1
# 0 1 1
# The two components are connected only diagonally, so the kernel matters
data <- matrix(c(1,1,0,1,0,1,0,1,1), 3, 3)
boxKernel <- shapeKernel(c(3,3), type="box")
diamondKernel <- shapeKernel(c(3,3), type="diamond")
expect_equal(components(data,boxKernel), readRDS("diagonal_components_box.rds"))
expect_equal(components(data,diamondKernel), readRDS("diagonal_components_diamond.rds"))

# 0 1 1
# 0 0 0
# 0 1 1
# Make sure there is no inappropriate wrap-around
data <- matrix(c(0,0,0,1,0,1,1,0,1), 3, 3)
result <- components(data, shapeKernel(c(3,3)))
expect_false(result[1,3] == result[3,3])

# A simple flood fill, against which the partition into components can be
# checked. Labels are compared only up to renumbering
floodFill <- function (x, kernel)
{
    kernel <- as.array(kernel)
    dims <- dim(x)
    if (is.null(dims)) dims <- length(x)
    kernelDims <- dim(kernel)
    if (is.null(kernelDims)) kernelDims <- length(kernel)
    kernelDims <- c(kernelDims, rep(1L, length(dims) - length(kernelDims)))
    steps <- arrayInd(which(!is.na(kernel) & kernel != 0), kernelDims)
    steps <- sweep(steps, 2, (kernelDims + 1) / 2)
    foreground <- !is.na(x) & x != 0
    foreground[is.nan(x)] <- TRUE
    labels <- rep(NA_integer_, length(x))
    current <- 0L
    for (start in which(foreground))
    {
        if (!is.na(labels[start])) next
        current <- current + 1L
        labels[start] <- current
        queue <- start
        while (length(queue) > 0)
        {
            loc <- arrayInd(queue[1], dims)
            queue <- queue[-1]
            neighbours <- sweep(steps, 2, loc, "+")
            valid <- apply(neighbours, 1, function(n) all(n >= 1 & n <= dims))
            if (!any(valid)) next
            indices <- (neighbours[valid,,drop=FALSE] - 1) %*% cumprod(c(1, dims[-length(dims)])) + 1
            indices <- indices[foreground[indices] & is.na(labels[indices])]
            labels[indices] <- current
            queue <- c(queue, indices)
        }
    }
    labels
}

# Two labellings describe the same partition if they have the same background
# and pair up their labels one-to-one
samePartition <- function (a, b)
{
    a <- as.vector(a)
    b <- as.vector(b)
    if (!identical(is.na(a), is.na(b)))
        return (FALSE)
    keep <- !is.na(a)
    pairs <- unique(paste(a[keep], b[keep]))
    length(pairs) == length(unique(a[keep])) && length(pairs) == length(unique(b[keep]))
}

set.seed(1)
for (dims in list(30, c(12,15), c(6,7,8)))
{
    for (type in c("box", "diamond"))
    {
        x <- array(as.numeric(runif(prod(dims)) < 0.4), dims)
        x[sample(length(x), 2)] <- NA
        x[sample(length(x), 1)] <- NaN
        kernel <- shapeKernel(rep(3, length(dims)), type=type)
        expect_true(samePartition(components(x,kernel), floodFill(x,kernel)))
    }
}

# A kernel wider than the array, a kernel with missing elements, and a kernel
# of lower dimensionality than the array
x <- matrix(as.numeric(runif(16) < 0.5), 4, 4)
kernel <- shapeKernel(c(7,7), type="box")
expect_true(samePartition(components(x,kernel), floodFill(x,kernel)))
kernel <- kernelArray(matrix(c(1,NA,1, 0,1,0, 1,NA,1), 3, 3))
x <- matrix(as.numeric(runif(400) < 0.4), 20, 20)
expect_true(samePartition(components(x,kernel), floodFill(x,kernel)))
expect_true(samePartition(components(x,shapeKernel(3,type="box")), floodFill(x,c(1,1,1))))

# Background everywhere gives no components at all, and foreground everywhere
# gives just one
expect_identical(components(matrix(0,5,5), shapeKernel(c(3,3))), matrix(NA_integer_,5,5))
expect_identical(components(matrix(1,5,5), shapeKernel(c(3,3))), matrix(1L,5,5))
expect_identical(components(numeric(0), 1), integer(0))

# Labels are independent of how the work is divided between threads, since
# each component is represented by its first element. Large components that
# span every thread's share of the array test the concurrent unions most
x <- array(as.numeric(runif(40^3) < 0.35), c(40,40,40))
kernel <- shapeKernel(c(3,3,3), type="box")
serial <- components(x, kernel, threads=1)
expect_identical(components(x, kernel, threads=2), serial)
expect_true(samePartition(serial, floodFill(x, kernel)))
first <- match(seq_len(max(serial,na.rm=TRUE)), serial)
expect_false(is.unsorted(first))
