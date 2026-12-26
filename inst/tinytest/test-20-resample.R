# Image resampling and rescaling
options(mmand.threads=2L)

expect_equal(resample(c(0,0,1,0,0),seq(0.75,5.25,0.5),boxKernel()), c(0,0,0,0,1,1,0,0,0,0))
expect_equal(resample(c(0,0,1,0,0),seq(0.75,5.25,0.5),triangleKernel()), c(0,0,0,0.25,0.75,0.75,0.25,0,0,0))

expect_equal(resample(1:5,1:5,mitchellNetravaliKernel()), as.numeric(1:5))
expect_equal(resample(1:5,3.5,mitchellNetravaliKernel()), 3.5)

data <- matrix(1:9, nrow=3, ncol=3)
point <- matrix(c(1.5,2.5), nrow=1)
expect_equal(resample(data,point,boxKernel()), 8)
expect_equal(resample(data,point,triangleKernel()), 6)
expect_equal(resample(data,point,mitchellNetravaliKernel()), 6)
expect_equal(resample(data,point,lanczosKernel()), 5.527249,tol=0.001)

points <- point %x% matrix(1,4,1)
expect_equal(resample(data,points,mitchellNetravaliKernel()), c(6,6,6,6))

grid <- list(c(1.5,2.5),c(1.5,2.5))
expect_equal(resample(data,grid,boxKernel()), matrix(c(5,6,8,9),2,2))
expect_equal(resample(data,grid,triangleKernel()), matrix(c(3,4,6,7),2,2))
expect_equal(resample(data,grid,mitchellNetravaliKernel()), matrix(c(3,4,6,7),2,2))

expect_equal(rescale(c(0,0,1,0,0),2,boxKernel()), c(0,0,0,0,1,1,0,0,0,0))
expect_equal(rescale(c(0,0,1,0,0),2,triangleKernel()), c(0,0,0,0.25,0.75,0.75,0.25,0,0,0))

# A kernel can be specified by name, with or without parameters
expect_equal(resample(1:5,2.5,"mitchell-netravali"), 2.5)
expect_equal(resample(c(0,0,1,0,0),2.5,"mitchell-netravali",B=0,C=0.5), resample(c(0,0,1,0,0),2.5,mnKernel(0,0.5)))

# Presharpening with only one element along a dimension
expect_equal(resample(5,1,mnKernel()), 5)
data <- matrix(c(1,4,2,8,5,7,3,6,9), 3, 3)
data3D <- array(data, c(3,3,1))
expect_equal(rescale(data3D,1,mnKernel()), data3D)
expect_equal(resample(data3D,cbind(c(1,2.5),c(2,1.5),1),mnKernel()), resample(data,cbind(c(1,2.5),c(2,1.5)),mnKernel()))

# Floating-point error in the scale factor should not add an extra element
expect_equal(length(rescale(runif(100),1.1,triangleKernel())), 110L)
expect_equal(length(rescale(runif(10),1.11,triangleKernel())), 12L)

expect_error(resample(diag(3),matrix(1,2,3),boxKernel(),pointType="general"), "matrix with 2 column")
expect_error(resample(diag(3),list(1),boxKernel(),pointType="grid"), "list of length 2")

# Invalid kernel functions should give errors, with any memory being released
badKernel <- structure(list(name="nonexistent"), class=c("kernelFunction","kernel"))
expect_error(sampleKernelFunction(badKernel,0), "Unsupported kernel")
expect_error(resample(diag(3)>0,list(1:3,1:3),badKernel), "Unsupported kernel")
expect_error(resample(diag(3)>0,list(1:3,1:3),kernelFunction("mitchell-netravali",B="a")))

# Extra arguments must be parameters of a kernel given by name
expect_equal(resample(1:5,2.5,"mitchell-netravali",B=0,C=0.5), resample(1:5,2.5,mnKernel(0,0.5)))
expect_error(resample(1:5,2.5,triangleKernel(),pointtype="grid"), "pointtype")
expect_error(rescale(1:5,2,mnKernel(),B=1), "\"B\"")
