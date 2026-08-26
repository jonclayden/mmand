#include <Rcpp.h>

#include "Array.h"

// Shared by ArrayGeometry::getNeighbourhood()'s three overloads. Builds the
// candidate offset table by walking with imply::OffsetWalker over the
// neighbourhood's widths, but with the target array's strides
Neighbourhood computeNeighbourhood (const int nDims, const std::vector<int> &dims, const std::vector<int> &widths)
{
    Neighbourhood neighbourhood;
    neighbourhood.widths = widths;
    
    std::vector<int> extremes(nDims);
    for (int i=0; i<nDims; i++)
    {
        if (neighbourhood.widths[i] % 2 == 0)
            neighbourhood.widths[i]++;
        extremes[i] = (neighbourhood.widths[i] - 1) / 2;
    }
    
    neighbourhood.size = 1;
    for (int i=0; i<nDims; i++)
        neighbourhood.size *= neighbourhood.widths[i];
    
    neighbourhood.locs = Rcpp::IntegerMatrix(neighbourhood.size, nDims);
    neighbourhood.offsets.resize(neighbourhood.size);
    
    // The target array's own strides, not the neighbourhood shape's strides
    std::vector<imply::Extent> walkDims(nDims), targetStrides(nDims);
    imply::Offset centreOffset = 0;
    imply::Extent stride = 1;
    for (int i=0; i<nDims; i++)
    {
        walkDims[i] = static_cast<imply::Extent>(neighbourhood.widths[i]);
        targetStrides[i] = stride;
        centreOffset += static_cast<imply::Offset>(extremes[i]) * static_cast<imply::Offset>(stride);
        stride *= static_cast<imply::Extent>(dims[i]);
    }
    
    imply::OffsetWalker walker(walkDims, targetStrides);
    std::vector<int> loc(nDims);
    for (int i=0; i<nDims; i++)
        loc[i] = -extremes[i];
    
    for (size_t j=0; j<neighbourhood.size; j++)
    {
        for (int i=0; i<nDims; i++)
            neighbourhood.locs(j,i) = loc[i];
        neighbourhood.offsets[j] = static_cast<ptrdiff_t>(walker.offset() - centreOffset);
        
        if (j + 1 < neighbourhood.size)
        {
            walker.next();
            for (int i=0; i<nDims; i++)
            {
                if (++loc[i] <= extremes[i])
                    break;
                loc[i] = -extremes[i];
            }
        }
    }
    
    return neighbourhood;
}

void ArrayGeometry::setPixelDimensions (const std::vector<double> &newPixdims)
{
    pixdims.resize(nDims, 1.0);
    for (size_t i=0; i<std::min(size_t(nDims),newPixdims.size()); i++)
        pixdims[i] = newPixdims[i];
}

void ArrayGeometry::flattenIndex (const std::vector<int> &loc, size_t &result) const
{
    const std::vector<size_t> &strides = raster.strides();
    
    // Dimensionalities 1-4 are most common so treat them as special cases for speed
    switch (nDims)
    {
        case 1:
        result = loc[0];
        break;
        
        case 2:
        result = loc[0] + dims[0] * loc[1];
        break;
        
        case 3:
        result = loc[0] + dims[0] * (loc[1] + dims[1] * loc[2]);
        break;
        
        case 4:
        result = loc[0] + dims[0] * (loc[1] + dims[1] * (loc[2] + dims[2] * loc[3]));
        break;
        
        default:
        {
            result = loc[0];
            for (int i=1; i<nDims; i++)
                result += loc[i] * strides[i];
        }
    }
}

void ArrayGeometry::expandIndex (const size_t &loc, std::vector<int> &result) const
{
    const std::vector<size_t> &strides = raster.strides();
    result[0] = loc % dims[0];
    for (int i=1; i<nDims; i++)
        result[i] = (loc / strides[i]) % dims[i];
}
