#ifndef _MORPHER_H_
#define _MORPHER_H_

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

enum ElementOp { PlusOp, MinusOp, MultiplyOp, IdentityOp, OneOp, ZeroOp, EqualOp };
enum MergeOp { SumOp, MinOp, MaxOp, MeanOp, MedianOp, AllOp, AnyOp };

// PreparedKernel's constructor takes ElementOp/MergeOp, so it must be
// included after they're declared above
#include "PreparedKernel.h"

class Morpher
{
private:
    ArrayView<double> *original;
    DiscreteKernel *kernel;
    
    ElementOp elementOp;
    MergeOp mergeOp;
    
    Neighbourhood immediateNeighbourhood;
    
    dbl_vector includedValues, excludedValues;
    int_vector includedNeighbourhoods, excludedNeighbourhoods;
    
    bool renormalise;
    int threads;
    
    dbl_vector samples;
    
    // Take the per-voxel accumulator state (values, currentLoc) as explicit
    // parameters rather than instance members, so that run() can give each
    // parallel chunk its own private copy instead of sharing one across
    // threads
    bool meetsRestrictions (const size_t n, int_vector &currentLoc) const;
    
    static MMAND_ALWAYS_INLINE void resetValues (dbl_vector &values, const MergeOp mergeOp);
    static MMAND_ALWAYS_INLINE void accumulateValue (dbl_vector &values, const MergeOp mergeOp, const double value);
    static MMAND_ALWAYS_INLINE double mergeValues (dbl_vector &values, const MergeOp mergeOp);
    
public:
    Morpher (ArrayView<double> * const original, DiscreteKernel * const kernel, const ElementOp elementOp, const MergeOp mergeOp)
        : original(original), kernel(kernel), elementOp(elementOp), mergeOp(mergeOp), renormalise(true), threads(0)
    {
        this->immediateNeighbourhood = original->getNeighbourhood(3);
    }
    
    ~Morpher ()
    {
        delete original;
        delete kernel;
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
