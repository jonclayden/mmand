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

MMAND_ALWAYS_INLINE void Morpher::resetValues (dbl_vector &values, const MergeOp mergeOp)
{
    values.clear();
    if (mergeOp == MinOp)
        values.push_back(R_PosInf);
    else if (mergeOp == MaxOp)
        values.push_back(R_NegInf);
    else if (mergeOp == AllOp)
        values.push_back(1.0);
    else if (mergeOp == AnyOp)
        values.push_back(0.0);
}

MMAND_ALWAYS_INLINE void Morpher::accumulateValue (dbl_vector &values, const MergeOp mergeOp, const double value)
{
    if (R_IsNA(value))
        return;
    
    if (mergeOp == MinOp && value < values[0])
        values[0] = value;
    else if (mergeOp == MaxOp && value > values[0])
        values[0] = value;
    else if (mergeOp == AllOp && value == 0.0)
        values[0] = 0.0;
    else if (mergeOp == AnyOp && value != 0.0)
        values[0] = 1.0;
    else if (mergeOp != MinOp && mergeOp != MaxOp && mergeOp != AllOp && mergeOp != AnyOp)
        values.push_back(value);
}

MMAND_ALWAYS_INLINE double Morpher::mergeValues (dbl_vector &values, const MergeOp mergeOp)
{
    if (values.size() == 0)
        return NA_REAL;
    else if (values.size() == 1)
        return values[0];
    else
    {
        switch (mergeOp)
        {
            case SumOp:
            {
                double sum = 0.0;
                for (size_t l=0; l<values.size(); l++)
                    sum += values[l];
                return sum;
            }
            
            case MeanOp:
            {
                double sum = 0.0;
                for (size_t l=0; l<values.size(); l++)
                    sum += values[l];
                return (sum / static_cast<double>(values.size()));
            }
            
            case MedianOp:
            {
                int middleIndex = values.size() / 2;
                std::partial_sort(values.begin(), values.begin()+middleIndex+1, values.end());
                if (values.size() % 2 == 0)
                    return ((values[middleIndex-1] + values[middleIndex]) / 2.0);
                else
                    return values[middleIndex];
            }
            
            default:
            return NA_REAL;
        }
    }
    
    return NA_REAL;
}

std::vector<double> & Morpher::run ()
{
    Array<double> * kernelArray = kernel->getArray();
    PreparedKernel preparedKernel(kernelArray, original->getStrides(), elementOp, mergeOp);
    const size_t preparedSize = preparedKernel.size();
    
    const int_vector &dims = original->getDimensions();
    int nDims = original->getDimensionality();
    const size_t nSamples = original->size();
    samples.resize(nSamples);
    
    double kernelSum = 0.0;
    if (renormalise && mergeOp == SumOp)
    {
        for (size_t k=0; k<kernelArray->size(); k++)
            kernelSum += kernelArray->at(k);
    }
    
    // A voxel is "interior" if every surviving kernel offset, added to its
    // location, is guaranteed to stay in bounds in every dimension -- using
    // the kernel's actual (possibly asymmetric) contributing footprint from
    // PreparedKernel, not just its nominal radius. For such a voxel the
    // per-element, per-dimension bounds check below is redundant and can be
    // skipped entirely; only genuinely boundary-adjacent voxels still pay it
    int_vector loInterior(nDims), hiInterior(nDims);
    for (int j=0; j<nDims; j++)
    {
        loInterior[j] = -preparedKernel.minRelativeLoc()[j];
        hiInterior[j] = dims[j] - preparedKernel.maxRelativeLoc()[j];
    }

    // Each voxel's result depends only on the (read-only) input and the
    // kernel, so the operation is embarrassingly parallel. The scalars below
    // are loop-invariant for the whole call; capturing them by value (rather
    // than through the blanket [&], which would read them back through a
    // reference stored in the closure on every access) keeps them in registers
    // across iterations the same way they would be as plain locals
    imply::parallelFor(nSamples, threads, [&, nDims, elementOp = elementOp, mergeOp = mergeOp, renormalise = renormalise, kernelSum, preparedSize](size_t begin, size_t end)
    {
        dbl_vector values;
        int_vector currentLoc(nDims);
        double visitedKernelSum;
        
        for (size_t i=begin; i<end; i++)
        {
            if (!meetsRestrictions(i, currentLoc))
            {
                samples[i] = original->at(i);
                continue;
            }
            
            resetValues(values, mergeOp);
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
                        accumulateValue(values, mergeOp, original->at(i+preparedKernel.offset(k)) + kernelValue);
                        break;
                        
                        case MinusOp:
                        accumulateValue(values, mergeOp, original->at(i+preparedKernel.offset(k)) - kernelValue);
                        break;
                        
                        case MultiplyOp:
                        accumulateValue(values, mergeOp, original->at(i+preparedKernel.offset(k)) * kernelValue);
                        break;
                        
                        case IdentityOp:
                        accumulateValue(values, mergeOp, original->at(i+preparedKernel.offset(k)));
                        break;
                        
                        case OneOp:
                        accumulateValue(values, mergeOp, 1.0);
                        break;
                        
                        case ZeroOp:
                        accumulateValue(values, mergeOp, 0.0);
                        break;
                        
                        case EqualOp:
                        accumulateValue(values, mergeOp, original->at(i+preparedKernel.offset(k)) == kernelValue ? 1.0 : 0.0);
                        break;
                    }
                    
                    if (renormalise && mergeOp == SumOp)
                        visitedKernelSum += kernelValue;
                }
            }
            
            samples[i] = mergeValues(values, mergeOp);
            
            if (renormalise && mergeOp == SumOp)
            {
                if (kernelSum != 0.0)
                    samples[i] *= kernelSum;
                if (visitedKernelSum != 0.0)
                    samples[i] /= visitedKernelSum;
            }
        }
    });
    
    return samples;
}
