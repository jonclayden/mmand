# Distance transform

options(mmand.threads=2L)

# Several of these tests fail on CRAN Solaris for unknown reasons
# It looks like the square-root is taken twice in the first few - no idea why
# Not reproducible within Vagrant box
if (tolower(Sys.info()[["sysname"]]) != "sunos") {
    # The original values make no difference - the source array is treated as binary
    expect_equal(distanceTransform(c(0,0,1,0,0,0,1,1,1,0,0)), c(2,1,0,1,2,1,0,0,0,1,2))
    expect_equal(distanceTransform(c(0,0,1,0,0,0,1,1,1,0,0),signed=TRUE), c(2,1,-1,1,2,1,-1,-2,-1,1,2))
    expect_equal(distanceTransform(c(0,0,1,0,0,0,2,3,4,0,0)), c(2,1,0,1,2,1,0,0,0,1,2))
    expect_equal(distanceTransform(c(0,0,1,0,0,0,2,3,4,0,0),signed=TRUE), c(2,1,-1,1,2,1,-1,-2,-1,1,2))

    kernel <- shapeKernel(c(5,5), type="diamond")
    unsignedTransform <- distanceTransform(kernel)
    expect_equal(unsignedTransform[3,3], 0)
    expect_equal(unsignedTransform[,1], sqrt(c(2,1,0,1,2)))

    signedTransform <- distanceTransform(kernel, signed=TRUE)
    expect_equal(signedTransform, unsignedTransform - distanceTransform(1-kernel))
    expect_equal(signedTransform[3,3], -sqrt(5))

    # Set the pixdims so that distances are twice as large in the second dimension
    anisotropicTransform <- distanceTransform(kernel, c(1,2))
    expect_equal(anisotropicTransform[,1], c(2,1,0,1,2))
    
    # Pixel dimensions still apply when a signed transform has to binarise first
    data <- c(0,0,1,0,0,0,2,3,4,0,0)
    expect_equal(distanceTransform(data,pixdim=2,signed=TRUE), 2*distanceTransform(data,signed=TRUE))
    expect_equal(distanceTransform(structure(data,pixdim=2),signed=TRUE), structure(2*distanceTransform(data,signed=TRUE),pixdim=2))
    
    # Squared locations along a long line are beyond the range of an integer
    data <- numeric(50000)
    data[c(1,50000)] <- 1
    expect_equal(distanceTransform(data), pmin(0:49999,49999:0))
    
    # The 2D distance transform of a diagonal matrix should be symmetrical
    transform2D <- distanceTransform(diag(5))
    expect_equal(transform2D, t(transform2D))
}

# Voxel sizes are taken from imply image geometry, where no "pixdim" attribute
# or explicit pixdim argument overrides them
if (requireNamespace("imply", quietly=TRUE)) {
    kernel <- shapeKernel(c(5,5), type="diamond")
    image <- imply::denseImage(unclass(kernel), voxelSize=c(1,2))
    expect_equal(as.array(distanceTransform(image)), distanceTransform(kernel, c(1,2)))
    expect_equal(as.array(distanceTransform(image, signed=TRUE)), distanceTransform(kernel, c(1,2), signed=TRUE))
    expect_equal(as.array(distanceTransform(imply::asSparse(image))), distanceTransform(kernel, c(1,2)))
    expect_equal(as.array(distanceTransform(image, pixdim=FALSE)), distanceTransform(kernel, FALSE))
    expect_equal(as.array(distanceTransform(image, pixdim=c(3,1))), distanceTransform(kernel, c(3,1)))
    
    # Voxel sizes are also used when a signed transform has to binarise first
    nonbinary <- unclass(kernel) * matrix(1:25, 5, 5)
    nonbinaryImage <- imply::denseImage(nonbinary, voxelSize=c(1,2))
    expect_equal(as.array(distanceTransform(nonbinaryImage, signed=TRUE)), distanceTransform(kernel, c(1,2), signed=TRUE))
    
    # Non-spatial dimensions are given unit size
    series <- array(c(kernel, 1-kernel, kernel), c(5,5,3))
    seriesImage <- imply::denseImage(series, voxelSize=c(1,2), spatial=2L)
    expect_equal(as.array(distanceTransform(seriesImage)), distanceTransform(series, c(1,2,1)))
}

expect_error(distanceTransform(structure(diag(3),pixdim="a")))
