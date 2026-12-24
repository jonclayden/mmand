#include <Rcpp.h>

#include "Resampler.h"

// Presharpen data (i.e., calculate spline coefficients) along a single line
// This function is slightly inscrutable but aims to be fast and general
template <class InputIterator, class OutputIterator>
void Resampler::presharpen (InputIterator begin, InputIterator end, OutputIterator result)
{
    const ptrdiff_t len = end - begin;
    if (len < 1)
        return;
    else if (len == 1)
    {
        // There are no neighbours to account for, and Interpolant is zero
        // beyond a single value, so only the central coefficient matters
        *result = *begin / b;
        return;
    }
    
    std::vector<double> coefs(len, 0.0);
    
    *result = *begin;
    for (int i=1; i<(len-1); i++)
    {
        coefs[i] = c / (b - a*coefs[i-1]);
        const double temp = a * (*result);
        *(++result) = (*(++begin) - temp) / (b - a*coefs[i-1]);
    }
    *(++result) = *(++begin);
    
    for (int i=(len-1); i>0; i--)
    {
        const double temp = coefs[i-1] * (*result);
        *(--result) -= temp;
    }
}

// Presharpen the entire source array
void Resampler::presharpen ()
{
    working = std::make_unique<Array<double>>(*original);
    
    if (toPresharpen)
    {
        for (int i=0; i<working->getDimensionality(); i++)
        {
            // Note that a "line" is a set of locations varying only along one
            // dimension. Each line is presharpened in place and independently
            // of the others, so lines can be processed in parallel
            imply::parallelFor(working->countLines(i), threads, [&](size_t begin, size_t end)
            {
                for (size_t j=begin; j<end; j++)
                    presharpen(working->beginLine(j,i), working->endLine(j,i), working->beginLine(j,i));
            });
        }
    }
}

// Single point interpolation for generalised resampling
template <class InputIterator>
double Resampler::interpolate (const UncachedInterpolant<InputIterator> data, const double &loc)
{
    const int base = (kernelWidth < 2 ? 0 : (static_cast<int>(floor(loc)) - baseOffset));
    double value = 0.0;
    for (ptrdiff_t k=base; k<base+kernelWidth; k++)
        value += data(k) * kernel->evaluate(static_cast<double>(k) - loc);
    
    return value;
}

// Multi-point interpolation for gridded resampling
template <class OutputIterator>
void Resampler::interpolate (const CachedInterpolant data, const std::vector<double> &locs, OutputIterator result)
{
    for (size_t j=0; j<locs.size(); j++, ++result)
    {
        const int base = static_cast<int>(kernelWidth < 2 ? round(locs[j]) : floor(locs[j])) - baseOffset;
        double value = 0.0;
        for (ptrdiff_t k=base; k<base+kernelWidth; k++)
            value += data(k) * kernel->evaluate(static_cast<double>(k) - locs[j]);
        
        *result = value;
    }
}

// Recursive function for sampling at a particular location in space
// Starts at dim=(image dimensionality) and works down towards zero
double Resampler::samplePoint (std::vector<int> &base, const std::vector<double> &offset, const int dim, double *scratch)
{
    double result;
    
    if (dim == 0)
    {
        Array<double>::Iterator start = working->beginLine(base, 0);
        Array<double>::Iterator end = working->endLine(base, 0);
        if (end > start+kernelWidth)
            result = interpolate(UncachedInterpolant<Array<double>::Iterator>(start,start+kernelWidth), offset[0]);
        else
            result = interpolate(UncachedInterpolant<Array<double>::Iterator>(start,end), offset[0]);
    }
    else
    {
        // This level's own row of scratch -- distinct from every row a
        // recursive call below it will use, since those are indexed by
        // dim-1 downwards, so writes here and below never alias
        double * const elements = scratch + dim * kernelWidth;
        int count = 0;
        
        const std::vector<int> &dims = working->getDimensions();
        const int savedBase = base[dim];
        for (int i=0; i<kernelWidth; i++)
        {
            base[dim] = savedBase + i;
            if (base[dim] < dims[dim])
                elements[count++] = samplePoint(base, offset, dim-1, scratch);
        }
        base[dim] = savedBase;
        
        result = interpolate(UncachedInterpolant<double*>(elements, elements+count), offset[dim]);
    }
    
    return result;
}

// Main function for generalised resampling
const std::vector<double> & Resampler::run (const Rcpp::NumericMatrix &locations)
{
    const int_vector &dims = original->getDimensions();
    const int nDims = locations.cols();
    const int nSamples = locations.rows();
    
    presharpen();
    
    samples.resize(nSamples);

    imply::parallelFor(nSamples, threads, [&](size_t begin, size_t end)
    {
        int_vector base(nDims);
        dbl_vector offset(nDims);
        dbl_vector scratch(static_cast<size_t>(nDims) * kernelWidth);

        for (size_t k=begin; k<end; k++)
        {
            for (int i=0; i<nDims; i++)
            {
                base[i] = static_cast<int>(kernelWidth < 2 ? round(locations(k,i)) : floor(locations(k,i))) - baseOffset;
                offset[i] = locations(k,i) - static_cast<double>(base[i]);
                if (base[i] < 0)
                {
                    offset[i] += static_cast<double>(base[i]);
                    base[i] = 0;
                }
                else if (base[i] >= dims[i])
                {
                    offset[i] += static_cast<double>(base[i]) - dims[i] + 1.0;
                    base[i] = dims[i] - 1;
                }
            }
            samples[k] = samplePoint(base, offset, nDims-1, scratch.data());
        }
    });

    return samples;
}

// Main function for gridded resampling
const std::vector<double> & Resampler::run (const std::vector<dbl_vector> &locations)
{
    const int nDims = locations.size();
    int_vector dims = original->getDimensions();
    
    presharpen();

    for (int i=0; i<nDims; i++)
    {
        dims[i] = locations[i].size();
        std::unique_ptr<Array<double>> result = std::make_unique<Array<double>>(dims, NA_REAL);

        imply::parallelFor(working->countLines(i), threads, [&](size_t begin, size_t end)
        {
            for (size_t j=begin; j<end; j++)
            {
                CachedInterpolant interpolant(working->beginLine(j,i), working->endLine(j,i));
                interpolate(interpolant, locations[i], result->beginLine(j,i));
            }
        });

        working = std::move(result);
    }
    
    return working->getData();
}
