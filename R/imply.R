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

# Gives a result the geometry of the object it was calculated from. If that
# was an imply image, the result is a dense image whatever the original's
# storage. Otherwise any "pixdim" and "pixunits" attributes are copied across,
# but no others, since they may not be valid for the result. By default the
# result is on the same grid as the original; for imply images a different
# geometry can be given, or FALSE where the result cannot have one, in which
# case it is returned unchanged
restoreGeometry <- function (result, original, geometry = NULL)
{
    if (isFALSE(geometry))
        return (result)
    
    if (!isImplyImage(original))
    {
        for (name in c("pixdim","pixunits"))
        {
            # Leave the result alone if there is nothing to copy
            value <- attr(original, name, exact=TRUE)
            if (!is.null(value))
                attr(result, name) <- value
        }
        return (result)
    }
    
    if (is.null(geometry))
    {
        geometry <- imply::geometry(original)
        # One-dimensional results are calculated without a dim attribute
        if (is.null(dim(result)))
            dim(result) <- dim(original)
    }
    
    return (imply::denseImage(result, geometry=geometry))
}

# The geometry of a grid resampled from an imply image, where points gives
# the one-based voxel locations sampled along each axis. Along each spatial
# axis the points must be evenly spaced, in which case the new voxel size is
# the old one scaled by the spacing, the grid's origin moves to the first
# point, and a decreasing sequence reverses the axis. A single point keeps
# the original voxel size. Non-spatial axes are unconstrained, since the
# geometry does not describe them. Returns NULL where the grid cannot be
# described by a geometry
resampledGeometry <- function (original, points, tolerance = sqrt(.Machine$double.eps))
{
    geometry <- imply::geometry(original)
    nSpatial <- imply::spatial(geometry)
    xform <- imply::worldTransform(geometry)
    voxelSize <- imply::voxelSize(geometry)
    newXform <- xform
    
    for (i in seq_len(nSpatial))
    {
        p <- points[[i]]
        n <- length(p)
        step <- if (n > 1) (p[n] - p[1]) / (n - 1) else 1
        if (n > 1 && (step == 0 || max(abs(p - (p[1] + step * (seq_len(n) - 1)))) > tolerance * max(1, abs(p))))
            return (NULL)
        
        # The world transform covers at most three spatial axes
        if (i <= 3)
        {
            newXform[1:3,4] <- newXform[1:3,4] + xform[1:3,i] * (p[1] - 1)
            newXform[1:3,i] <- xform[1:3,i] * step
        }
        voxelSize[i] <- voxelSize[i] * abs(step)
    }
    
    # S7 holds properties as plain attributes, and imply 0.2 has no accessor
    # for the unit. Use imply::spaceUnit() once imply (>= 0.3.0) is required
    dims <- sapply(points[seq_len(nSpatial)], length)
    return (imply::imageGeometry(dims, voxelSize=voxelSize, worldTransform=newXform, unit=attr(geometry,"unit")))
}
