#ifndef _PREPARED_KERNEL_H_
#define _PREPARED_KERNEL_H_

#include "imply.h"

#include "Array.h"

// A pre-checked view of a discrete kernel array, filtering out elements that
// can never contribute to the result up front
class PreparedKernel
{
protected:
    std::vector<double> values;                     // surviving kernel values, in kernel order
    std::vector<ptrdiff_t> offsets;                 // matching flat offsets into the source array
    std::vector<std::vector<int>> relativeLocs;     // matching per-dimension offsets, for boundary checks
    std::vector<int> minRel, maxRel;                // per-dimension min/max of relativeLocs, across surviving elements only

public:
    PreparedKernel (Array<double> * const kernelArray, const std::vector<size_t> &sourceStrides,
                     const ElementOp elementOp, const MergeOp mergeOp)
    {
        const std::vector<int> &kernelDims = kernelArray->getDimensions();
        const int nDims = kernelArray->getDimensionality();
        const size_t kernelSize = kernelArray->size();
        
        std::vector<imply::Extent> dims(nDims), strides(nDims);
        std::vector<int> extremes(nDims);
        imply::Offset centreOffset = 0;
        for (int i=0; i<nDims; i++)
        {
            dims[i] = static_cast<imply::Extent>(kernelDims[i]);
            strides[i] = static_cast<imply::Extent>(sourceStrides[i]);
            extremes[i] = (kernelDims[i] - 1) / 2;
            centreOffset += static_cast<imply::Offset>(extremes[i]) * static_cast<imply::Offset>(strides[i]);
        }
        
        // Where the kernel is NA, the element's contribution is always
        // ignored. For "i"/"1"/"0", a zero kernel value is equally inert. "*"
        // looks like a candidate too (a zero product adds nothing to a sum),
        // but it isn't safe to drop here: zeroes need to be included for mean
        // or median calculations, and an empty sum yields NA so is not
        // equivalent to a sum of zeroes
        double identity = NA_REAL;
        if (elementOp == IdentityOp || elementOp == OneOp || elementOp == ZeroOp)
            identity = 0.0;
        
        // Offsets into the target array are derived with imply::OffsetWalker, which
        // walks the kernel's dimensions against the target array's strides without
        // allocating or materialising an index for every cell
        imply::OffsetWalker walker(dims, strides);
        std::vector<int> loc(nDims);
        for (int i=0; i<nDims; i++)
            loc[i] = -extremes[i];

        // Initialised inverted, so that a kernel with no surviving elements
        // at all (identity.size() == 0) leaves them in a well-defined, if
        // meaningless, state -- nothing reads them in that case anyway,
        // since the k loop they'd gate never runs
        minRel = extremes;
        maxRel.resize(nDims);
        for (int i=0; i<nDims; i++)
            maxRel[i] = -extremes[i];

        for (size_t k=0; k<kernelSize; k++)
        {
            const double value = kernelArray->at(k);
            if (!R_IsNA(value) && value != identity)
            {
                values.push_back(value);
                offsets.push_back(static_cast<ptrdiff_t>(walker.offset() - centreOffset));
                relativeLocs.push_back(loc);

                for (int i=0; i<nDims; i++)
                {
                    if (loc[i] < minRel[i]) minRel[i] = loc[i];
                    if (loc[i] > maxRel[i]) maxRel[i] = loc[i];
                }
            }

            if (k + 1 < kernelSize)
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
    }
    
    size_t size () const { return values.size(); }
    double value (const size_t i) const { return values[i]; }
    ptrdiff_t offset (const size_t i) const { return offsets[i]; }
    const std::vector<int> & relativeLoc (const size_t i) const { return relativeLocs[i]; }

    // Per-dimension min/max relative location among the surviving elements
    // only -- the kernel's actual contributing footprint, which may be
    // narrower than, or asymmetric within, its nominal bounding box. Used to
    // precompute the interior region within which every surviving offset is
    // guaranteed in-bounds, so the per-element boundary check can be skipped
    // there entirely (see Morpher::run())
    const std::vector<int> & minRelativeLoc () const { return minRel; }
    const std::vector<int> & maxRelativeLoc () const { return maxRel; }
};

#endif
