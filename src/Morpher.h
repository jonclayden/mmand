#ifndef _MORPHER_H_
#define _MORPHER_H_

#include <memory>

#include "Array.h"
#include "Kernel.h"

typedef std::vector<double> dbl_vector;
typedef std::vector<int>    int_vector;

// Some functions really need to be inlined for performance reasons, so force
// the compiler to do so, rather than just hinting
#if defined(__GNUC__) || defined(__clang__)
#define MMAND_ALWAYS_INLINE __attribute__((always_inline)) inline
#else
#define MMAND_ALWAYS_INLINE inline
#endif

// Needs MMAND_ALWAYS_INLINE and dbl_vector, declared just above; doesn't
// need ElementOp/MergeOp, so it can come before those are declared below
#include "MergeAccumulator.h"

#include "PreparedKernel.h"

enum ElementOp { PlusOp, MinusOp, MultiplyOp, IdentityOp, OneOp, ZeroOp, EqualOp };
enum MergeOp { SumOp, MinOp, MaxOp, MeanOp, MedianOp, AllOp, AnyOp };

class Morpher
{
private:
    std::unique_ptr<ArrayView<double>> original;
    std::unique_ptr<DiscreteKernel> kernel;
    
    ElementOp elementOp;
    MergeOp mergeOp;
    
    Neighbourhood immediateNeighbourhood;
    
    dbl_vector includedValues, excludedValues;
    int_vector includedNeighbourhoods, excludedNeighbourhoods;
    
    bool renormalise;
    int threads;
    
    dbl_vector samples;
    
    // Takes currentLoc as an explicit parameter rather than an instance
    // member, so that run() can give each parallel chunk its own private
    // copy instead of sharing one across threads
    bool meetsRestrictions (const size_t n, int_vector &currentLoc) const;
    
    // The per-voxel loop, dispatched to once per MergeOp by run() (see
    // Morpher.cpp) so that each merge operation gets its own accumulator
    // type -- a single running double for Min/Max/All/Any, a running sum and
    // count for Sum/Mean, and only Median actually needing a vector -- rather
    // than routing all seven through the same std::vector<double>. Defined
    // entirely in Morpher.cpp, where every instantiation happens
    template <typename Accumulator>
    void runImpl (const PreparedKernel &preparedKernel, const int_vector &dims, const int nDims,
                   const size_t nSamples, const int_vector &loInterior, const int_vector &hiInterior,
                   const double kernelSum);
    
public:
    Morpher (std::unique_ptr<ArrayView<double>> source, std::unique_ptr<DiscreteKernel> sourceKernel, const ElementOp elementOp, const MergeOp mergeOp)
        : original(std::move(source)), kernel(std::move(sourceKernel)), elementOp(elementOp), mergeOp(mergeOp), renormalise(true), threads(0)
    {
        immediateNeighbourhood = original->getNeighbourhood(3);
    }
    
    void setValidNeighbourhoods (const int_vector &include, const int_vector &exclude)
    {
        this->includedNeighbourhoods = include;
        this->excludedNeighbourhoods = exclude;
    }
    
    void setValidValues (const dbl_vector &include, const dbl_vector &exclude)
    {
        this->includedValues = include;
        this->excludedValues = exclude;
    }
    
    void shouldRenormalise (const bool renormalise)
    {
        this->renormalise = renormalise;
    }
    
    // threads <= 0 means serial, matching imply::parallelFor's own convention
    void setThreads (const int threads)
    {
        this->threads = threads;
    }
    
    dbl_vector & run ();
};

#endif
