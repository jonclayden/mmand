#include <Rcpp.h>

#include <algorithm>
#include <cstdint>
#include <limits>

#include "Array.h"
#include "Componenter.h"
#include "PreparedKernel.h"

// Find the representative of an element's component, halving the path to it
// along the way, which keeps later searches short without recursion
template <typename IndexType>
static inline IndexType findRoot (std::vector<IndexType> &parent, IndexType i)
{
    while (parent[i] != i)
    {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    return i;
}

template <typename IndexType>
void Componenter::runImpl (double *labels)
{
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
    
    std::vector<int> loInterior, hiInterior;
    preparedKernel.interiorBounds(dims, loInterior, hiInterior);
    
    // Zero and NA elements are background. Anything else, including NaN, is
    // part of some component
    const ArrayView<double> &source = *original;
    auto isForeground = [&source](const size_t i) {
        const double value = source.at(i);
        return !R_IsNA(value) && value != 0.0;
    };
    
    // An element joins the structure when it is first touched, either as the
    // element being visited or as a neighbour of one, and its order of joining
    // is recorded. That order is only used to number the components at the
    // end (see below), and costs one more array
    const IndexType none = std::numeric_limits<IndexType>::max();
    std::vector<IndexType> parent(n, none), order(n);
    IndexType nextOrder = 0;
    auto join = [&](const IndexType i) {
        if (parent[i] == none)
        {
            parent[i] = i;
            order[i] = nextOrder++;
        }
    };
    
    // The scan visits elements in storage order, so the location can be
    // stepped along with it rather than recovered from the index each time
    std::vector<int> loc(nDims, 0);
    for (size_t i=0; i<n; i++)
    {
        if (isForeground(i))
        {
            join(static_cast<IndexType>(i));
            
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
                if (!isForeground(neighbour))
                    continue;
                join(static_cast<IndexType>(neighbour));
                
                // Unite the two components, keeping the lower index as the
                // representative
                const IndexType a = findRoot(parent, static_cast<IndexType>(i));
                const IndexType b = findRoot(parent, static_cast<IndexType>(neighbour));
                if (a < b)
                    parent[b] = a;
                else if (b < a)
                    parent[a] = b;
            }
        }
        
        for (int j=0; j<nDims; j++)
        {
            if (++loc[j] < dims[j])
                break;
            loc[j] = 0;
        }
    }
    
    // Point every element straight at its representative, and leave in each
    // representative's order slot the latest order of joining among its
    // members. A representative's own slot is only ever raised to that
    // maximum, so reading it back for the representative itself is harmless
    std::vector<IndexType> roots;
    for (size_t i=0; i<n; i++)
    {
        if (parent[i] == none)
            continue;
        const IndexType root = findRoot(parent, static_cast<IndexType>(i));
        parent[i] = root;
        if (root == i)
            roots.push_back(root);
        if (order[i] > order[root])
            order[root] = order[i];
    }
    
    // Components are numbered in decreasing order of their latest-joining
    // member. This is an artefact of the graph library mmand used to use, but
    // it is kept so that existing results are reproduced exactly. The order
    // slots of representatives are then reused to hold their labels
    std::sort(roots.begin(), roots.end(), [&order](const IndexType a, const IndexType b) {
        return order[a] > order[b];
    });
    for (size_t r=0; r<roots.size(); r++)
        order[roots[r]] = static_cast<IndexType>(r + 1);
    
    for (size_t i=0; i<n; i++)
        labels[i] = (parent[i] == none) ? NA_REAL : static_cast<double>(order[parent[i]]);
}

void Componenter::run (double *labels)
{
    // The largest value of the index type marks background elements, so
    // must not itself be a valid index
    if (original->size() < static_cast<size_t>(std::numeric_limits<uint32_t>::max()))
        runImpl<uint32_t>(labels);
    else
        runImpl<size_t>(labels);
}
