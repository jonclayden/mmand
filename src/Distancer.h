#ifndef _DISTANCER_H_
#define _DISTANCER_H_

#include <memory>

#include "Array.h"

// Squared distances to the nearest region element (i.e., the nearest zero in
// the array passed in), calculated in place. The array must already hold the
// initial transform of the source data -- zero inside the region and infinity
// outside it
class Distancer
{
private:
    std::unique_ptr<Array<double>> distances;
    bool usePixdim;
    int threads;

public:
    Distancer (std::unique_ptr<Array<double>> initial, const bool usePixdim)
        : distances(std::move(initial)), usePixdim(usePixdim), threads(0) {}

    // threads <= 0 means serial, matching imply::parallelFor's own convention
    void setThreads (const int threads) { this->threads = threads; }

    // Ownership of the result passes to the caller, so this can only be called
    // once
    std::unique_ptr<Array<double>> run ();
};

#endif
