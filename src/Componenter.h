#ifndef _COMPONENTER_H_
#define _COMPONENTER_H_

#include "Array.h"
#include "Kernel.h"

// Connected component labelling, by union-find over the implicit graph whose
// nodes are the nonzero elements of the array and whose edges join elements
// related by a nonzero element of the (symmetric) kernel. No graph is built:
// a single scan unites each element with its neighbours, so the only storage
// needed is a pair of index arrays the size of the source
class Componenter
{
private:
    ArrayView<double> *original;
    DiscreteKernel *kernel;
    
    // The index type is the narrowest that can address every element, since
    // the two working arrays dominate memory use
    template <typename IndexType>
    void runImpl (double *labels);

public:
    Componenter (ArrayView<double> * const original, DiscreteKernel * const kernel)
        : original(original), kernel(kernel) {}
    
    ~Componenter ()
    {
        delete original;
        delete kernel;
    }
    
    // Writes one label per source element into the caller's buffer: NA for
    // zero or NA elements, and components numbered from 1 otherwise. Labels
    // have always been returned to R as doubles, so they are written as such
    void run (double *labels);
};

#endif
