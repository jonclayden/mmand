#ifndef _DISTANCER_H_
#define _DISTANCER_H_

#include "Array.h"

// Squared distances to the nearest region element (i.e., the nearest zero in
// the array passed in), calculated in place. The array must already hold the
// initial transform of the source data -- zero inside the region and infinity
// outside it
class Distancer
{
private:
    Array<double> *distances;
    bool usePixdim;
    int threads;

public:
    Distancer (Array<double> * const initial, const bool usePixdim)
        : distances(initial), usePixdim(usePixdim), threads(0) {}

    ~Distancer ()
    {
        delete distances;
    }

    // threads <= 0 means serial, matching imply::parallelFor's own convention
    void setThreads (const int threads) { this->threads = threads; }

    // Ownership of the result passes to the caller
    Array<double> * run ();
};

#endif
