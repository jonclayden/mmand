#ifndef _COMPONENTER_H_
#define _COMPONENTER_H_

#include <memory>

#include "Array.h"
#include "Kernel.h"

// Connected component labelling, by union-find over the implicit graph whose
// nodes are the nonzero elements of the array and whose edges join elements
// related by a nonzero element of the (symmetric) kernel. No graph is built:
// each element is united with its neighbours directly, so the only working
// storage is one parent index per source element.
//
// The union-find structure is lock-free, so the uniting pass, and every
// other, can be divided between threads. Each component's representative is
// always its lowest-indexed element, which makes the labelling independent
// of how the work was divided
class Componenter
{
private:
    std::unique_ptr<ArrayView<double>> original;
    std::unique_ptr<DiscreteKernel> kernel;
    int threads;
    
    // The index type is the narrowest that can address every element, since
    // the parent array dominates memory use
    template <typename IndexType>
    void runImpl (int *labels);
    
public:
    Componenter (std::unique_ptr<ArrayView<double>> source, std::unique_ptr<DiscreteKernel> sourceKernel)
        : original(std::move(source)), kernel(std::move(sourceKernel)), threads(0) {}
    
    // threads <= 0 means serial, matching imply::parallelFor's own convention
    void setThreads (const int threads) { this->threads = threads; }
    
    // Writes one label per source element into the caller's buffer: NA for
    // zero or NA elements, and otherwise components numbered from 1 in order
    // of their first element in storage order
    void run (int *labels);
};

#endif
