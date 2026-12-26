# The fan image is only available if loder is installed to read it
haveFan <- requireNamespace("loder", quietly=TRUE)
if (haveFan) {
    fan <- loder::readPng(system.file("images", "fan-small.png", package="mmand"))
    
    # The reference results are plain arrays, but the image has pixel
    # dimensions, which are kept
    fanReference <- function(file) structure(readRDS(file), pixdim=attr(fan,"pixdim"), pixunits=attr(fan,"pixunits"))
}

options(mmand.threads=2L)

# Binary mathematical morphology
data <- c(0,0,1,0,0,0,1,1,1,0,0)
kernel <- c(1,1,1)
expect_true(isBinary(data))
expect_equal(erode(data,kernel), c(0,0,0,0,0,0,0,1,0,0,0))
expect_equal(dilate(data,kernel), c(0,1,1,1,0,1,1,1,1,1,0))
expect_equal(skeletonise(data,kernel), c(0,0,1,0,0,0,0,1,0,0,0))

# Odd kernels: asymmetric and zero-origin
expect_equal(erode(data,c(0,1,1)), c(0,0,0,0,0,0,1,1,0,0,0))
expect_equal(dilate(data,c(0,1,1)), c(0,0,1,1,0,0,1,1,1,1,0))
expect_equal(erode(data,c(1,0,1)), c(0,0,0,0,0,0,0,1,0,0,0))
expect_equal(dilate(data,c(1,0,1)), c(0,1,0,1,0,1,1,1,1,1,0))

# All/any merge operations
data2 <- c(1,1,0,1,1)
kernel2 <- c(1,1,1)
expect_equal(morph(data2,kernel2,operator="i",merge="all"), c(1,0,0,0,1))
expect_equal(morph(data2,kernel2,operator="i",merge="any"), c(1,1,1,1,1))

# Sum/mean where only one kernel element is in bounds, at either end of the array
expect_equal(morph(7,c(1,1,1),operator="i",merge="sum",renormalise=FALSE), 7)
expect_equal(morph(7,c(1,1,1),operator="i",merge="mean"), 7)

data <- matrix(0, nrow=3, ncol=3)
data[2,2] <- 1
kernel <- shapeKernel(c(3,3), type="diamond")
expect_equal(neighbourhood(data,3)$offsets, -4:4)
expect_equal(dilate(data,kernel), readRDS("dilate_2d_bin.rds"))

# Different skeletonisation methods (in 2D)
data <- shapeKernel(c(5,5), type="diamond")
kernel <- shapeKernel(c(3,3))
expect_equal(skeletonise(data,kernel,method="lantuejoul")[,3], c(1,0,1,0,1))
expect_equal(skeletonise(data,kernel,method="beucher")[,3], c(1,1,1,1,1))
expect_equal(skeletonise(data,kernel,method="hitormiss")[,3], c(0,0,1,1,1))

# Lantuejoul skeletonisation must stop even if erosion never reaches zero,
# because it converges elsewhere, cycles, or (with a nonflat kernel) keeps
# decreasing. The time limit turns an endless loop into an error
setTimeLimit(elapsed=30)
expect_equal(skeletonise(matrix(1,5,5),kernel), matrix(0,5,5))
grey <- matrix(c(0,0,0,0,0,0,2,3,2,0,0,3,5,4,0,0,2,4,3,0,0,0,0,0,0), 5, 5)
expect_equal(skeletonise(grey+1,kernel), skeletonise(grey,kernel))
expect_equal(skeletonise(c(1,0,1,0),c(1,0,1)), c(0,0,0,0))
expect_equal(length(skeletonise(c(0,1,3,2,0),c(0.5,1,0.5))), 5L)
setTimeLimit()

# Greyscale mathematical morphology
data <- c(0,0,0.5,0,0,0,0.2,0.5,0.3,0,0)
kernel <- c(1,1,1)
expect_false(isBinary(data))
expect_equal(erode(data,kernel), c(0,0,0,0,0,0,0,0.2,0,0,0))
expect_equal(dilate(data,kernel), c(0,0.5,0.5,0.5,0,0.2,0.5,0.5,0.5,0.3,0))

kernel <- c(0.5,1,0.5)
expect_equal(erode(data,kernel), c(-1,-1,-0.5,-1,-1,-1,-0.8,-0.5,-0.7,-1,-1))
expect_equal(dilate(data,kernel), c(1,1,1.5,1,1,1,1.2,1.5,1.3,1,1))

if (haveFan) {
    kernel <- shapeKernel(c(3,3), type="diamond")
    expect_equal(erode(fan,kernel), fanReference("fan_eroded.rds"))
    expect_equal(dilate(fan,kernel), fanReference("fan_dilated.rds"))
    expect_equal(opening(fan,kernel), fanReference("fan_opened.rds"))
    expect_equal(closing(fan,kernel), fanReference("fan_closed.rds"))
}


# Smoothing and filtering
data <- matrix(0, nrow=3, ncol=3)
data[2,2] <- 1
expect_equal(gaussianSmooth(data,c(1,1)), readRDS("2d_smooth_small.rds"))

data <- matrix(0, nrow=7, ncol=7)
data[4,4] <- 1
expect_equal(gaussianSmooth(data,c(1,1)), readRDS("2d_smooth_large.rds"))

if (haveFan) {
    kernel <- shapeKernel(c(3,3), type="diamond")
    expect_equal(meanFilter(fan,kernel), fanReference("fan_mean_filtered.rds"))
    expect_equal(medianFilter(fan,kernel), fanReference("fan_median_filtered.rds"))

    expect_equal(sobelFilter(fan), fanReference("fan_sobel_filtered.rds"))
}

# There is no gradient in a constant array, including at its edges, and a ramp
# has half its usual gradient there since the edge values are repeated
expect_equal(sobelFilter(matrix(10,5,5)), matrix(0,5,5))
expect_equal(sobelFilter(rep(10,6),axis=1), rep(0,6))
expect_equal(sobelFilter(1:6,axis=1), c(-1,-2,-2,-2,-2,-1))
expect_equal(sobelFilter(matrix(1:6,6,4),dim=1,axis=1), matrix(c(-1,-2,-2,-2,-2,-1),6,4))
expect_equal(sobelFilter(array(3,c(4,1,3))), array(0,c(4,1,3)))

# Unused arguments are an error, whether direct or passed through
expect_error(morph(1:5,c(1,1,1),operatr="*"), "operatr")
expect_error(erode(1:5,c(1,1,1),thraeds=2), "thraeds")
expect_error(components(1:5,c(1,1,1),foo=1), "foo")
expect_error(distanceTransform(1:5,sined=TRUE), "sined")

expect_error(skeletonise(diag(3)), "kernel is required")
expect_error(skeletonise(diag(3),method="beucher"), "kernel is required")


# Binarising and thresholding
data <- c(0.1, 0.05, 0.95, 0.85, 0.15, 0.9)
expect_equal(binarise(data)[3], 1)
expect_equal(threshold(data,0.5)[3], 1)
expect_equal(threshold(data,0.5,binarise=FALSE)[3], 0.95)
expect_equal(threshold(data,method="kmeans")[3], 1)

# Missing kernel elements are ignored
data <- c(1,2,4,8,16)
expect_equal(morph(data,c(1,NA,1),operator="*",merge="sum"), c(4,5,10,20,16))
expect_equal(morph(data,c(1,NA,1),operator="*",merge="sum",renormalise=FALSE), c(2,5,10,20,8))
expect_equal(dilate(data,c(NA,1,1)), rev(dilate(rev(data),c(1,1,NA))))
expect_equal(dilate(data,c(NA,1,1)), dilate(data,c(0,1,1)))
expect_equal(erode(data,c(1,1,NA)), erode(data,c(1,1,0)))
expect_equal(erode(data,c(NA,1,1)), erode(data,c(0,1,1)))
expect_equal(erode(c(0,1,1,1,0),c(1,NA,1)), erode(c(0,1,1,1,0),c(1,0,1)))
expect_equal(dilate(c(0,1,1,1,0),c(1,NA,1)), dilate(c(0,1,1,1,0),c(1,0,1)))

# Missing values make it uncertain whether an array is binary, wherever they
# are, unless there are two different nonzero values regardless
for (data in list(c(NA,2,2), c(2,NA,2), c(2,2,NA), c(0L,2L,NA), c(NaN,2))) {
    expect_equal(isBinary(data), structure(NA,value=2))
    expect_identical(binary(data), FALSE)
}
expect_equal(isBinary(c(NA,0,0)), structure(NA,value=NA_real_))
expect_equal(isBinary(c(TRUE,FALSE)), structure(TRUE,value=1))
for (data in list(c(NA,1,2), c(1,NA,2), c(1,2,NA))) {
    expect_identical(isBinary(data), FALSE)
}
expect_identical(binary(c(0,2,2)), isBinary(c(0,2,2)))
expect_identical(binary(c(0,1,2)), FALSE)
expect_equal(dilate(c(NA,0,1,0,0),c(1,1,1)), rev(dilate(c(0,0,1,0,NA),c(1,1,1))))

# The Beucher method may not terminate unless the kernel includes its centre
expect_error(skeletonise(c(0,1,1,1,0),c(1,0,1),method="beucher"), "central element")
expect_error(skeletonise(c(0,1,1,1,0),c(1,NA,1),method="beucher"), "central element")

# The "threads" argument should reach every underlying call to morph(). Any that
# relied on the default instead would fail here, because the option is invalid
kernel <- shapeKernel(c(3,3), type="diamond")
data <- matrix(0, 9, 9)
data[3:7,2:8] <- 1
funs <- list(binarise=binarise, erode=function(x,...) erode(x,kernel,...),
             dilate=function(x,...) dilate(x,kernel,...),
             opening=function(x,...) opening(x,kernel,...),
             closing=function(x,...) closing(x,kernel,...),
             lantuejoul=function(x,...) skeletonise(x,kernel,"lantuejoul",...),
             beucher=function(x,...) skeletonise(x,kernel,"beucher",...),
             hitormiss=function(x,...) skeletonise(x,method="hitormiss",...),
             gaussian=function(x,...) gaussianSmooth(x,c(1,1),...),
             mean=function(x,...) meanFilter(x,kernel,...),
             median=function(x,...) medianFilter(x,kernel,...),
             sobel=sobelFilter, sobel1=function(x,...) sobelFilter(x,axis=1,...),
             distance=function(x,...) distanceTransform(x*matrix(1:81,9,9),signed=TRUE,...))
expected <- lapply(funs, function(f) f(data))
oldOptions <- options(mmand.threads="invalid")
expect_error(erode(data, kernel))
for (name in names(funs)) {
    expect_equal(funs[[name]](data, threads=2L), expected[[name]], info=name)
}
options(oldOptions)
