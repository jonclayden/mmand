# Helpers for working with images from the imply package, which is suggested
# rather than imported. Classes are checked by name first, so that plain
# arrays never cause imply (and S7) to be loaded

isImplyImage <- function (x)
{
    any(startsWith(class(x), "imply::")) && requireNamespace("imply", quietly=TRUE) && imply::isImage(x)
}

# The voxel size of an imply image, covering its spatial dimensions only, or
# NULL for anything else
implyVoxelSize <- function (x)
{
    if (isImplyImage(x))
        return (imply::voxelSize(x))
    else
        return (NULL)
}
