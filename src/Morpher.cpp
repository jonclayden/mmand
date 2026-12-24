#include <Rcpp.h>

#include "Morpher.h"

bool Morpher::meetsRestrictions (const size_t n, int_vector &currentLoc) const
{
    double value = original->at(n);
    
    if (includedValues.size() > 0)
    {
        bool found = false;
        for (size_t i=0; i<includedValues.size(); i++)
        {
            if (value == includedValues[i])
                found = true;
        }
        
        if (!found)
            return false;
    }
    else if (excludedValues.size() > 0)
    {
        for (size_t i=0; i<excludedValues.size(); i++)
        {
            if (value == excludedValues[i])
                return false;
        }
    }
    
    if (includedNeighbourhoods.size() > 0 || excludedNeighbourhoods.size() > 0)
    {
        int nDims = original->getDimensionality();
        original->expandIndex(n, currentLoc);
        const std::vector<int> &dims = original->getDimensions();
        
        int nNeighbours = 0;
        size_t neighbourhoodCentre = (immediateNeighbourhood.size - 1) / 2;
        for (size_t k=0; k<immediateNeighbourhood.size; k++)
        {
            if (k == neighbourhoodCentre)
                continue;
            
            bool validLoc = true;
            for (int j=0; j<nDims; j++)
            {
                int currentDimIndex = currentLoc[j] + immediateNeighbourhood.locs(k,j);
                if (currentDimIndex < 0 || currentDimIndex >= dims[j])
                    validLoc = false;
            }
            
            if (validLoc && original->at(n+immediateNeighbourhood.offsets[k]) != 0.0)
                nNeighbours++;
        }
        
        if (includedNeighbourhoods.size() > 0)
        {
            bool found = false;
            for (size_t i=0; i<includedNeighbourhoods.size(); i++)
            {
                if (nNeighbours == includedNeighbourhoods[i])
                    found = true;
            }
            
            if (!found)
                return false;
        }
        else if (excludedNeighbourhoods.size() > 0)
        {
            for (size_t i=0; i<excludedNeighbourhoods.size(); i++)
            {
                if (nNeighbours == excludedNeighbourhoods[i])
                    return false;
            }
        }
    }
    
    return true;
}

template <typename Accumulator>
void Morpher::runImpl (const PreparedKernel &preparedKernel, const int_vector &dims, const int nDims,
                        const size_t nSamples, const int_vector &loInterior, const int_vector &hiInterior,
                        const double kernelSum)
{
    const size_t preparedSize = preparedKernel.size();

    // Each voxel's result depends only on the (read-only) input and the
    // kernel, so the operation is embarrassingly parallel. The scalars below
    // are loop-invariant for the whole call; capturing them by value (rather
    // than through the blanket [&], which would read them back through a
    // reference stored in the closure on every access) keeps them in registers
    // across iterations the same way they would be as plain locals
    imply::parallelFor(nSamples, threads, [&, nDims, elementOp = elementOp, mergeOp = mergeOp, renormalise = renormalise, kernelSum, preparedSize](size_t begin, size_t end)
    {
        Accumulator acc;
        int_vector currentLoc(nDims);
        double visitedKernelSum;
        
        for (size_t i=begin; i<end; i++)
        {
            if (!meetsRestrictions(i, currentLoc))
            {
                samples[i] = original->at(i);
                continue;
            }
            
            acc.reset();
            original->expandIndex(i, currentLoc);
            
            visitedKernelSum = 0.0;
            
            bool isInterior = true;
            for (int j=0; j<nDims; j++)
            {
                if (currentLoc[j] < loInterior[j] || currentLoc[j] >= hiInterior[j])
                {
                    isInterior = false;
                    break;
                }
            }
            
            // Only the kernel elements PreparedKernel identified as capable of
            // contributing (not NA, and not the op's zero identity) are visited,
            // here, so no guards on these cases are needed
            for (size_t k=0; k<preparedSize; k++)
            {
                bool validLoc = true;
                if (!isInterior)
                {
                    const std::vector<int> &relativeLoc = preparedKernel.relativeLoc(k);
                    for (int j=0; j<nDims; j++)
                    {
                        int currentDimIndex = currentLoc[j] + relativeLoc[j];
                        if (currentDimIndex < 0 || currentDimIndex >= dims[j])
                            validLoc = false;
                    }
                }
                
                if (validLoc)
                {
                    const double kernelValue = preparedKernel.value(k);
                    
                    switch (elementOp)
                    {
                        case PlusOp:
                        acc.accumulate(original->at(i+preparedKernel.offset(k)) + kernelValue);
                        break;
                        
                        case MinusOp:
                        acc.accumulate(original->at(i+preparedKernel.offset(k)) - kernelValue);
                        break;
                        
                        case MultiplyOp:
                        acc.accumulate(original->at(i+preparedKernel.offset(k)) * kernelValue);
                        break;
                        
                        case IdentityOp:
                        acc.accumulate(original->at(i+preparedKernel.offset(k)));
                        break;
                        
                        case OneOp:
                        acc.accumulate(1.0);
                        break;
                        
                        case ZeroOp:
                        acc.accumulate(0.0);
                        break;
                        
                        case EqualOp:
                        acc.accumulate(original->at(i+preparedKernel.offset(k)) == kernelValue ? 1.0 : 0.0);
                        break;
                    }
                    
                    if (renormalise && mergeOp == SumOp)
                        visitedKernelSum += kernelValue;
                }
            }
            
            samples[i] = acc.merge();
            
            if (renormalise && mergeOp == SumOp)
            {
                if (kernelSum != 0.0)
                    samples[i] *= kernelSum;
                if (visitedKernelSum != 0.0)
                    samples[i] /= visitedKernelSum;
            }
        }
    });
}

std::vector<double> & Morpher::run ()
{
    Array<double> * kernelArray = kernel->getArray();
    // Where the kernel is NA, the element's contribution is always ignored.
    // For "i"/"1"/"0", a zero kernel value is equally inert. "*" looks like a
    // candidate too (a zero product adds nothing to a sum), but it isn't safe
    // to drop here: zeroes need to be included for mean or median
    // calculations, and an empty sum yields NA so is not equivalent to a sum
    // of zeroes
    double inert = NA_REAL;
    if (elementOp == IdentityOp || elementOp == OneOp || elementOp == ZeroOp)
        inert = 0.0;
    PreparedKernel preparedKernel(kernelArray, original->getStrides(), inert);
    
    const int_vector &dims = original->getDimensions();
    int nDims = original->getDimensionality();
    const size_t nSamples = original->size();
    samples.resize(nSamples);
    
    double kernelSum = 0.0;
    if (renormalise && mergeOp == SumOp)
    {
        // NA elements are never visited, so they don't count towards the sum
        for (size_t k=0; k<kernelArray->size(); k++)
        {
            const double kernelValue = kernelArray->at(k);
            if (!R_IsNA(kernelValue))
                kernelSum += kernelValue;
        }
    }
    
    // A voxel is "interior" if every surviving kernel offset, added to its
    // location, is guaranteed to stay in bounds in every dimension -- using
    // the kernel's actual (possibly asymmetric) contributing footprint from
    // PreparedKernel, not just its nominal radius. For such a voxel the
    // per-element, per-dimension bounds check below is redundant and can be
    // skipped entirely; only genuinely boundary-adjacent voxels still pay it
    int_vector loInterior, hiInterior;
    preparedKernel.interiorBounds(dims, loInterior, hiInterior);
    
    // Dispatched once per call, not per voxel, to a version of the loop
    // built around the accumulator that MergeOp actually needs (see
    // MergeAccumulator.h)
    switch (mergeOp)
    {
        case SumOp:
        runImpl<SumAccumulator>(preparedKernel, dims, nDims, nSamples, loInterior, hiInterior, kernelSum);
        break;
        
        case MinOp:
        runImpl<MinAccumulator>(preparedKernel, dims, nDims, nSamples, loInterior, hiInterior, kernelSum);
        break;
        
        case MaxOp:
        runImpl<MaxAccumulator>(preparedKernel, dims, nDims, nSamples, loInterior, hiInterior, kernelSum);
        break;
        
        case MeanOp:
        runImpl<MeanAccumulator>(preparedKernel, dims, nDims, nSamples, loInterior, hiInterior, kernelSum);
        break;
        
        case MedianOp:
        runImpl<MedianAccumulator>(preparedKernel, dims, nDims, nSamples, loInterior, hiInterior, kernelSum);
        break;
        
        case AllOp:
        runImpl<AllAccumulator>(preparedKernel, dims, nDims, nSamples, loInterior, hiInterior, kernelSum);
        break;
        
        case AnyOp:
        runImpl<AnyAccumulator>(preparedKernel, dims, nDims, nSamples, loInterior, hiInterior, kernelSum);
        break;
    }
    
    return samples;
}
