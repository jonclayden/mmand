#include <Rcpp.h>

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <limits>
#include <memory>

#include "Array.h"
#include "Componenter.h"
#include "PreparedKernel.h"

// The parent links of the union-find structure are atomic, so that threads
// can unite components concurrently without locks. Every link points from an
// element to one with a lower index, so the structure can never contain a
// cycle, and a component's root is always its lowest-indexed element.
//
// Relaxed ordering is enough throughout. A link is only ever changed to point
// further up the same tree, so any value a thread reads is a valid ancestor,
// if perhaps not the latest one; and the passes are separated by the joins at
// the end of each imply::parallelFor() call, which make everything written in
// one pass visible to the next

// Find an element's root, halving the path to it along the way. The halving
// store can't conflict with a union, since it only touches elements that are
// already not roots, and roots are the only elements unions change
template <typename IndexType>
static inline IndexType findRoot (std::atomic<IndexType> *parent, IndexType i)
{
    IndexType p = parent[i].load(std::memory_order_relaxed);
    while (p != i)
    {
        const IndexType grandparent = parent[p].load(std::memory_order_relaxed);
        if (grandparent != p)
            parent[i].store(grandparent, std::memory_order_relaxed);
        i = grandparent;
        p = parent[i].load(std::memory_order_relaxed);
    }
    return i;
}

// Unite the components containing a and b, by linking the higher of the two
// roots to the lower. The compare-and-swap only succeeds if the higher one is
// still a root; if another thread has linked it in the meantime, the roots
// are found again and the attempt repeated
template <typename IndexType>
static inline void unite (std::atomic<IndexType> *parent, IndexType a, IndexType b)
{
    while (true)
    {
        a = findRoot(parent, a);
        b = findRoot(parent, b);
        if (a == b)
            return;
        if (a > b)
            std::swap(a, b);
        
        IndexType expected = b;
        if (parent[b].compare_exchange_weak(expected, a, std::memory_order_relaxed, std::memory_order_relaxed))
            return;
    }
}

template <typename IndexType>
void Componenter::runImpl (int *labels)
{
    static_assert(std::atomic<IndexType>::is_always_lock_free, "Atomic index type must be lock-free");
    
    Array<double> *kernelArray = kernel->getArray();
    const size_t kernelSize = kernelArray->size();
    
    // Zero or NA kernel elements mean no connection, so they are dropped up
    // front. The kernel is symmetric (the R code checks this), so each edge
    // need only be considered from one end, and we take the elements after
    // the centre, in kernel order
    const PreparedKernel preparedKernel(kernelArray, original->getStrides(), 0.0);
    std::vector<size_t> forward;
    for (size_t k=0; k<preparedKernel.size(); k++)
    {
        if (preparedKernel.index(k) > kernelSize / 2)
            forward.push_back(k);
    }
    
    const std::vector<int> &dims = original->getDimensions();
    const int nDims = original->getDimensionality();
    const size_t n = original->size();
    if (n == 0)
        return;
    
    std::vector<int> loInterior, hiInterior;
    preparedKernel.interiorBounds(dims, loInterior, hiInterior);
    
    // Background elements are marked with the largest index value, which
    // run() makes sure is not a valid index. Zero and NA elements are
    // background; anything else, including NaN, is part of some component,
    // and starts out in a component of its own
    const IndexType none = std::numeric_limits<IndexType>::max();
    std::unique_ptr<std::atomic<IndexType>[]> parentStorage(new std::atomic<IndexType>[n]);
    std::atomic<IndexType> *parent = parentStorage.get();
    
    const ArrayView<double> &source = *original;
    imply::parallelFor(n, threads, [&](size_t begin, size_t end) {
        for (size_t i=begin; i<end; i++)
        {
            const double value = source.at(i);
            const bool foreground = !R_IsNA(value) && value != 0.0;
            parent[i].store(foreground ? static_cast<IndexType>(i) : none, std::memory_order_relaxed);
        }
    });
    
    // Unite each foreground element with its foreground neighbours. Within a
    // chunk, elements are visited in storage order, so the location is found
    // once at the start and then stepped along with the index
    imply::parallelFor(n, threads, [&](size_t begin, size_t end) {
        std::vector<int> loc(nDims);
        source.expandIndex(begin, loc);
        
        for (size_t i=begin; i<end; i++)
        {
            if (parent[i].load(std::memory_order_relaxed) != none)
            {
                bool isInterior = true;
                for (int j=0; j<nDims; j++)
                {
                    if (loc[j] < loInterior[j] || loc[j] >= hiInterior[j])
                    {
                        isInterior = false;
                        break;
                    }
                }
                
                for (size_t f=0; f<forward.size(); f++)
                {
                    const size_t k = forward[f];
                    if (!isInterior)
                    {
                        const std::vector<int> &relativeLoc = preparedKernel.relativeLoc(k);
                        bool validLoc = true;
                        for (int j=0; j<nDims; j++)
                        {
                            const int currentDimIndex = loc[j] + relativeLoc[j];
                            if (currentDimIndex < 0 || currentDimIndex >= dims[j])
                            {
                                validLoc = false;
                                break;
                            }
                        }
                        if (!validLoc)
                            continue;
                    }
                    
                    const size_t neighbour = i + preparedKernel.offset(k);
                    if (parent[neighbour].load(std::memory_order_relaxed) != none)
                        unite(parent, static_cast<IndexType>(i), static_cast<IndexType>(neighbour));
                }
            }
            
            for (int j=0; j<nDims; j++)
            {
                if (++loc[j] < dims[j])
                    break;
                loc[j] = 0;
            }
        }
    });
    
    // Components are numbered in storage order of their roots, which is the
    // order of their first elements. To do that in parallel, the array is
    // divided into blocks, the roots in each block are counted, and a running
    // total of those counts gives each block's first label
    const size_t nBlocks = imply::chunkCount(n, threads);
    const size_t blockSize = (n + nBlocks - 1) / nBlocks;
    std::vector<size_t> firstLabel(nBlocks + 1, 0);
    
    imply::parallelFor(nBlocks, threads, [&](size_t beginBlock, size_t endBlock) {
        for (size_t b=beginBlock; b<endBlock; b++)
        {
            const size_t end = std::min(n, (b + 1) * blockSize);
            size_t count = 0;
            for (size_t i=b*blockSize; i<end; i++)
            {
                if (parent[i].load(std::memory_order_relaxed) == i)
                    count++;
            }
            firstLabel[b+1] = count;
        }
    });
    
    for (size_t b=0; b<nBlocks; b++)
        firstLabel[b+1] += firstLabel[b];
    if (firstLabel[nBlocks] > static_cast<size_t>(std::numeric_limits<int>::max()))
        throw std::runtime_error("Too many components to label");
    
    // Label the roots first, and then every other element from its root. The
    // second pass may still halve paths as it goes, which is harmless
    imply::parallelFor(nBlocks, threads, [&](size_t beginBlock, size_t endBlock) {
        for (size_t b=beginBlock; b<endBlock; b++)
        {
            const size_t end = std::min(n, (b + 1) * blockSize);
            int label = static_cast<int>(firstLabel[b]);
            for (size_t i=b*blockSize; i<end; i++)
            {
                if (parent[i].load(std::memory_order_relaxed) == i)
                    labels[i] = ++label;
            }
        }
    });
    
    imply::parallelFor(n, threads, [&](size_t begin, size_t end) {
        for (size_t i=begin; i<end; i++)
        {
            const IndexType p = parent[i].load(std::memory_order_relaxed);
            if (p == none)
                labels[i] = NA_INTEGER;
            else if (p != i)
                labels[i] = labels[findRoot(parent, static_cast<IndexType>(i))];
        }
    });
}

void Componenter::run (int *labels)
{
    // The largest value of the index type marks background elements, so
    // must not itself be a valid index
    if (original->size() < static_cast<size_t>(std::numeric_limits<uint32_t>::max()))
        runImpl<uint32_t>(labels);
    else
        runImpl<size_t>(labels);
}
