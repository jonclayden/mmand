#include <Rcpp.h>

#include "Morpher.h"

bool Morpher::meetsRestrictions (const size_t n)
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

void Morpher::resetValues ()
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

void Morpher::accumulateValue (double value)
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

double Morpher::mergeValues ()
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
    const size_t neighbourhoodSize = kernelArray->size();
    PreparedKernel preparedKernel(kernelArray, original->getStrides(), elementOp, mergeOp);
    const size_t preparedSize = preparedKernel.size();
    
    const int_vector &dims = original->getDimensions();
    int nDims = original->getDimensionality();
    const size_t nSamples = original->size();
    samples.resize(nSamples);
    currentLoc.resize(nDims);
    
    double kernelSum = 0.0;
    double visitedKernelSum;
    
    if (renormalise && mergeOp == SumOp)
    {
        for (size_t k=0; k<neighbourhoodSize; k++)
            kernelSum += kernelArray->at(k);
    }
    
    for (size_t i=0; i<nSamples; i++)
    {
        if (!meetsRestrictions(i))
        {
            samples[i] = original->at(i);
            continue;
        }
        
        resetValues();
        original->expandIndex(i, currentLoc);
        
        visitedKernelSum = 0.0;
        
        // Only the kernel elements PreparedKernel identified as capable of
        // contributing (not NA, and not the op's zero identity) are visited,
        // here, so no guards on these cases are needed
        for (size_t k=0; k<preparedSize; k++)
        {
            const std::vector<int> &relativeLoc = preparedKernel.relativeLoc(k);
            bool validLoc = true;
            for (int j=0; j<nDims; j++)
            {
                int currentDimIndex = currentLoc[j] + relativeLoc[j];
                if (currentDimIndex < 0 || currentDimIndex >= dims[j])
                    validLoc = false;
            }
            
            if (validLoc)
            {
                const double kernelValue = preparedKernel.value(k);
                
                switch (elementOp)
                {
                    case PlusOp:
                    accumulateValue(original->at(i+preparedKernel.offset(k)) + kernelValue);
                    break;
                    
                    case MinusOp:
                    accumulateValue(original->at(i+preparedKernel.offset(k)) - kernelValue);
                    break;
                    
                    case MultiplyOp:
                    accumulateValue(original->at(i+preparedKernel.offset(k)) * kernelValue);
                    break;
                    
                    case IdentityOp:
                    accumulateValue(original->at(i+preparedKernel.offset(k)));
                    break;
                    
                    case OneOp:
                    accumulateValue(1.0);
                    break;
                    
                    case ZeroOp:
                    accumulateValue(0.0);
                    break;
                    
                    case EqualOp:
                    accumulateValue(original->at(i+preparedKernel.offset(k)) == kernelValue ? 1.0 : 0.0);
                    break;
                }
                
                if (renormalise && mergeOp == SumOp)
                    visitedKernelSum += kernelValue;
            }
        }
        
        samples[i] = mergeValues();
        
        if (renormalise && mergeOp == SumOp)
        {
            if (kernelSum != 0.0)
                samples[i] *= kernelSum;
            if (visitedKernelSum != 0.0)
                samples[i] /= visitedKernelSum;
        }
    }
    
    return samples;
}
