#ifndef _RESAMPLER_H_
#define _RESAMPLER_H_

#include "Array.h"
#include "Kernel.h"

typedef std::vector<double> dbl_vector;
typedef std::vector<int>    int_vector;

// Base class representing a line of presharpened data
// Has a value at index -1 and len; zero beyond these extended limits
class Interpolant
{
protected:
    size_t len;
    double prestart, postend;
    
public:
    Interpolant ()
        : prestart(0.0), postend(0.0) {}
    
    virtual double operator() (ptrdiff_t i) const { return 0.0; }
    
    const size_t & length () const { return len; }
};

// Cached version, which stores the target data for repeated access
class CachedInterpolant : public Interpolant
{
private:
    dbl_vector data;
    
public:
    template <class IteratorType>
    CachedInterpolant (IteratorType start, IteratorType end)
        : data(start,end)
    {
        len = data.size();
        if (len > 1)
        {
            prestart = 2*data[0] - data[1];
            postend = 2*data[len-1] - data[len-2];
        }
    }
    
    double operator() (ptrdiff_t i) const
    {
        if (i > -1 && i < ptrdiff_t(len))
            return data[i];
        else if (i == -1)
            return prestart;
        else if (i == ptrdiff_t(len))
            return postend;
        else
            return 0.0;
    }
};

// Uncached version, which is faster for single-pass access
template <class IteratorType>
class UncachedInterpolant : public Interpolant
{
private:
    IteratorType start, end;
    
public:
    UncachedInterpolant (IteratorType start, IteratorType end)
        : start(start), end(end)
    {
        len = end - start;
        if (len > 1)
        {
            // Split into separate statements rather than the equivalent
            // single-expression form (2*(*start) - (*(++start))), which reads
            // and modifies the local `start` parameter with no sequence
            // point between the two and so is undefined behaviour -- latent
            // for iterator types with overloaded operators, but visible as
            // -Wunsequenced once IteratorType is a raw pointer
            const double first = *start;
            prestart = 2*first - *(++start);
            --end;
            const double last = *end;
            postend = 2*last - *(--end);
        }
    }
    
    double operator() (ptrdiff_t i) const
    {
        if (i > -1 && i < ptrdiff_t(len))
            return *(start + i);
        else if (i == -1)
            return prestart;
        else if (i == ptrdiff_t(len))
            return postend;
        else
            return 0.0;
    }
};

// Main class responsible for resampling
class Resampler
{
protected:
    const ArrayView<double> *original;
    Array<double> *working;
    
    Kernel *kernel;
    int kernelWidth, baseOffset;
    double a, b, c;
    bool toPresharpen;
    int threads;

    dbl_vector samples;
    
    template <class InputIterator, class OutputIterator>
    void presharpen (InputIterator begin, InputIterator end, OutputIterator result);
    
    void presharpen ();
    
    // For some reason, the (virtual) call operator doesn't function as expected
    // if these methods take an Interpolant rather than a derived class
    template <class InputIterator>
    double interpolate (const UncachedInterpolant<InputIterator> data, const double &loc);
    
    template <class OutputIterator>
    void interpolate (const CachedInterpolant data, const std::vector<double> &locs, OutputIterator result);
    
    // base is mutated in place and restored around each recursive call
    // (nothing downstream needs its pre-mutation value once the call
    // returns), and scratch is a per-sample working buffer -- nDims*kernelWidth
    // doubles, owned by the caller -- used to collect each recursion level's
    // candidate values in its own row. Together these mean no allocation
    // happens anywhere in the recursion itself, which matters since it runs
    // once per output sample
    double samplePoint (std::vector<int> &base, const std::vector<double> &offset, const int dim, double *scratch);
    
public:
    Resampler ()
        : original(NULL), working(NULL), kernel(NULL), threads(0) {}

    Resampler (const ArrayView<double> *original, Kernel * const kernel)
        : original(original), working(NULL), kernel(kernel), threads(0)
    {
        kernelWidth = static_cast<int>(floor(2.0 * kernel->getSupportMax()));
        baseOffset = std::max(0, kernelWidth/2 - 1);
        
        // We will need to presharpen the data if the kernel is not 1 at its
        // centre and 0 at every integer location
        toPresharpen = false;
        if (fabs(kernel->evaluate(0.0) - 1.0) > 1.0e-6)
            toPresharpen = true;
        for (int i=1; i<(kernelWidth/2); i++)
        {
            if (fabs(kernel->evaluate(static_cast<double>(i))) > 1.0e-6)
            {
                toPresharpen = true;
                break;
            }
        }
        
        if (toPresharpen)
        {
            if (kernelWidth > 4)
                throw std::runtime_error("Kernels of width of greater than 4 that require presharpening are not supported");
            else
            {
                a = kernel->evaluate(-1.0);
                b = kernel->evaluate(0.0);
                c = kernel->evaluate(1.0);
            }
        }
    }
    
    ~Resampler ()
    {
        delete original;
        delete working;
        delete kernel;
    }

    // threads <= 0 means serial, matching imply::parallelFor's own convention
    void setThreads (const int threads) { this->threads = threads; }

    const std::vector<double> & run (const Rcpp::NumericMatrix &locations);
    
    const std::vector<double> & run (const std::vector<dbl_vector> &locations);
};

#endif
