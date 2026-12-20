# Preservation of imply image geometry

if (!requireNamespace("imply", quietly=TRUE))
    exit_file("imply is not available")

options(mmand.threads=2L)

# A transform with a reflection, a translation and anisotropic voxels, so that
# any mistake in carrying it through will show
xform <- diag(c(-1.5, 2, 3, 1))
xform[1:3,4] <- c(10, -20, 5)

set.seed(1)
data <- array(runif(12*10*6), c(12,10,6))
image <- imply::denseImage(data, worldTransform=xform, unit="mm")
mask <- imply::denseImage(ifelse(data > 0.6, 1, 0), worldTransform=xform, unit="mm")
kernel <- shapeKernel(c(3,3,3), type="diamond")

# Each result is a dense image on the original grid, with the same values as
# for a plain array
expectGeometry <- function (result, plain, original = image) {
    expect_true(imply::isDenseImage(result))
    expect_true(imply::sameGeometry(result, original))
    expect_equal(as.array(result), plain)
}

expectGeometry(morph(image, kernel, operator="*", merge="sum"), morph(data, kernel, operator="*", merge="sum"))
expectGeometry(erode(image, kernel), erode(data, kernel))
expectGeometry(dilate(mask, kernel), dilate(as.array(mask), kernel), mask)
expectGeometry(opening(mask, kernel), opening(as.array(mask), kernel), mask)
expectGeometry(closing(image, kernel), closing(data, kernel))
expectGeometry(meanFilter(image, kernel), meanFilter(data, kernel))
expectGeometry(medianFilter(image, kernel), medianFilter(data, kernel))
expectGeometry(gaussianSmooth(image, c(1,1,1)), gaussianSmooth(data, c(1,1,1)))
expectGeometry(sobelFilter(image), sobelFilter(data))
expectGeometry(sobelFilter(image, axis=2), sobelFilter(data, axis=2))
expectGeometry(binarise(image), binarise(data))
expectGeometry(threshold(image, 0.5), threshold(data, 0.5))
expectGeometry(components(mask, kernel), components(as.array(mask), kernel), mask)
expectGeometry(distanceTransform(mask, signed=TRUE), distanceTransform(as.array(mask), c(1.5,2,3), signed=TRUE), mask)

set.seed(2)
clustered <- threshold(image, method="kmeans")
set.seed(2)
expectGeometry(clustered, threshold(data, method="kmeans"))

disc <- shapeKernel(c(15,15), type="disc")
discImage <- imply::denseImage(unclass(disc), voxelSize=c(1,2))
expectGeometry(skeletonise(discImage, shapeKernel(c(3,3),type="diamond")), skeletonise(unclass(disc), shapeKernel(c(3,3),type="diamond")), discImage)

# Packed and sparse images give dense results with their geometry
expectGeometry(erode(imply::asSparse(mask), kernel), erode(as.array(mask), kernel), mask)
expectGeometry(erode(imply::asPacked(image), kernel), erode(as.array(imply::asPacked(image)), kernel))

# A one-dimensional image keeps its single dimension
line <- imply::denseImage(c(0,0,1,0,0,0,1,1,1,0,0), voxelSize=0.5)
lineResult <- dilate(line, c(1,1,1))
expect_equal(dim(lineResult), 11L)
expect_true(imply::sameGeometry(lineResult, line))

# Plain arrays are returned as before
expect_identical(names(attributes(erode(data, kernel))), "dim")
expect_null(attributes(dilate(c(0,0,1,0,0), c(1,1,1))))


# Resampling to a grid gives an image whose voxels sit in world space where
# they were sampled from in the original
expectResampled <- function (result, points, original = image) {
    expect_true(imply::isDenseImage(result))
    expect_equal(dim(result)[seq_along(points)], lengths(points))
    newVoxels <- as.matrix(expand.grid(lapply(lengths(points), seq_len)))
    oldVoxels <- as.matrix(expand.grid(points))
    expect_equal(imply::fromVoxel(newVoxels, result), imply::fromVoxel(oldVoxels, original))
    expect_equal(imply::voxelSize(result), imply::voxelSize(original) * abs(sapply(points, function(p) if (length(p) > 1) diff(p[1:2]) else 1)))
}

points <- list(seq(1.5, 11.5, 2), seq(2, 9, 0.5), 1:6)
result <- resample(image, points, triangleKernel())
expectResampled(result, points)
expect_equal(as.array(result), resample(data, points, triangleKernel()))

# A decreasing sequence reverses the axis, and a single point keeps the voxel
# size along its axis
points <- list(seq(12, 1, -1), 4, seq(1, 6, 0.5))
expectResampled(resample(image, points, boxKernel()), points)

# rescale() passes the image through
result <- rescale(image, c(0.5, 2, 1), triangleKernel())
expect_equal(imply::voxelSize(result), c(3, 1, 3))
expect_equal(imply::centre(result), imply::centre(image))
expect_equal(as.array(result), rescale(data, c(0.5, 2, 1), triangleKernel()))

# Only the spatial axes need to be evenly spaced
series <- imply::denseImage(array(runif(6*5*4*3), c(6,5,4,3)), worldTransform=xform)
points <- list(seq(1, 6, 0.5), 1:5, 1:4, c(1, 1.5, 3))
expect_silent(result <- resample(series, points, triangleKernel()))
expectResampled(result, points[1:3], series)

# A grid that geometry can't describe, or sampling at arbitrary points, gives
# no image
points <- list(c(1, 2, 4, 8), 1:10, 1:6)
expect_warning(result <- resample(image, points, triangleKernel()), "not evenly spaced")
expect_false(imply::isImage(result))
expect_equal(result, resample(data, points, triangleKernel()))

points <- cbind(c(1.5, 2.5), c(3, 4), c(1, 2))
expect_equal(resample(image, points, triangleKernel()), resample(data, points, triangleKernel()))
