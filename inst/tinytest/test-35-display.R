# Constant images have no range, so are compared to zero
expect_equal(capture.output(sketch(matrix(1,4,4))), rep("@@@@",2))
expect_equal(capture.output(sketch(matrix(0,4,4))), rep("    ",2))

if (!requireNamespace("loder", quietly=TRUE))
    exit_file("loder is not available to read the test image")

B <- loder::readPng(system.file("images", "B.png", package="mmand"))

# We need to avoid creating plot files within installed package directories
setwd(tempdir())
expect_null(display(B))

output <- capture.output(sketch(B))
expect_true(any(grepl("@@@@@", output, fixed=TRUE)))
expect_false(all(grepl("@@@@@", output, fixed=TRUE)))
