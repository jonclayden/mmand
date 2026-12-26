# Standard kernel arrays
expect_equal(shapeKernel(3), readRDS("line_kernel.rds"))
expect_equal(shapeKernel(c(5,5),type="box"), readRDS("box_kernel.rds"))
expect_equal(shapeKernel(c(5,5),type="disc"), readRDS("disc_kernel.rds"))
expect_equal(shapeKernel(c(5,5),type="diamond"), readRDS("diamond_kernel.rds"))

expect_equal(gaussianKernel(0.5), readRDS("gaussian_kernel_1d.rds"))
expect_equal(gaussianKernel(c(0.5,0.5)), readRDS("gaussian_kernel_2d.rds"))
expect_equal(gaussianKernel(c(0.5,0.5),normalised=FALSE), readRDS("gaussian_kernel_2d_unnorm.rds"))
expect_equal(gaussianKernel(c(0.5,0.3)), readRDS("gaussian_kernel_2d_anis.rds"))

expect_equal(sobelKernel(1), kernelArray(c(1,0,-1)))
expect_equal(sobelKernel(1,0), kernelArray(c(1,2,1)/4))
expect_equal(sobelKernel(2), readRDS("sobel_kernel_2d.rds"))


# Standard kernel functions
expect_equal(boxKernel(), readRDS("box_function.rds"))
expect_equal(triangleKernel(), readRDS("triangle_function.rds"))
expect_equal(mitchellNetravaliKernel(), readRDS("mn_function.rds"))

# Mitchell-Netravali parameters are optional when the kernel is given by name
expect_equal(kernelFunction("mitchell-netravali"), mitchellNetravaliKernel())
expect_equal(kernelFunction("mitchell-netravali",B=0), mitchellNetravaliKernel(B=0))
expect_equal(kernelFunction("mitchell-netravali",B=0,C=0.5), mitchellNetravaliKernel(0,0.5))


# Sampling from kernel functions
expect_equal(sampleKernelFunction(boxKernel(),seq(-1,1,0.5)), c(0,1,1,1,0))
expect_equal(sampleKernelFunction(triangleKernel(),seq(-1,1,0.5)), c(0,0.5,1,0.5,0))
expect_equal(sampleKernelFunction(mitchellNetravaliKernel(0,1),seq(-1,1,0.5)), c(0,0.625,1,0.625,0))


# Type testing
expect_true(isKernel(boxKernel()))
expect_true(isKernelFunction(boxKernel()))
expect_false(isKernelArray(boxKernel()))
expect_true(isKernel(shapeKernel(3)))
expect_false(isKernelFunction(shapeKernel(3)))
expect_true(isKernelArray(shapeKernel(3)))


# Plotting
plot(boxKernel())
plot(shapeKernel(3))

# A "dim" shorter than the width, sigma or size truncates it
expect_equal(shapeKernel(c(3,5,7),dim=2,type="disc"), shapeKernel(c(3,5),type="disc"))
expect_equal(shapeKernel(c(3,5),dim=1), shapeKernel(3))
expect_equal(gaussianKernel(c(1,2),dim=1), gaussianKernel(1))
expect_equal(gaussianKernel(c(1,1),size=c(3,5,7)), gaussianKernel(c(1,1),size=c(3,5)))

expect_error(sobelKernel(2,axis=3), "between 0 and 2")

# Kernels can be binary and normalised together
expect_equal(sum(shapeKernel(3,normalised=TRUE)), 1)
expect_equal(shapeKernel(c(3,3),type="diamond",normalised=TRUE), kernelArray(matrix(c(0,1,0,1,1,1,0,1,0),3,3)/5))

# Only parameters that the kernel actually has are accepted
expect_equal(kernelFunction("mitchell-netravali",C=0.5,B=0), mnKernel(0,0.5))
expect_error(kernelFunction("mitchell-netravali",b=1), "\"b\"")
expect_error(kernelFunction("triangle",B=1), "\"B\"")
expect_error(kernelFunction(mnKernel(),B=1), "\"B\"")

# Missing values are only symmetric with each other
expect_false(isCentrosymmetric(c(NA,0,1)))
expect_false(isCentrosymmetric(c(1,0,NA)))
expect_true(isCentrosymmetric(c(NA,0,NA)))

# This is point symmetry in any number of dimensions, not transposition
expect_true(isCentrosymmetric(matrix(c(0,0,0,1,1,1,0,0,0),3,3)))
expect_false(isCentrosymmetric(matrix(c(1,2,3,2,4,5,3,5,6),3,3)))
expect_true(isCentrosymmetric(array(c(1:4,4:1),c(2,2,2))))
expect_false(isCentrosymmetric(array(1:8,c(2,2,2))))
expect_identical(symmetric, isCentrosymmetric)
