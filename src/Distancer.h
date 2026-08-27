#ifndef _DISTANCER_H_
#define _DISTANCER_H_

#include "Array.h"

class Distancer
{
private:
    ArrayView<double> *original;
    bool usePixdim;
    int threads;

public:
    Distancer (ArrayView<double> * const original, const bool usePixdim)
        : original(original), usePixdim(usePixdim), threads(0) {}

    ~Distancer ()
    {
        delete original;
    }

    // threads <= 0 means serial, matching imply::parallelFor's own convention
    void setThreads (const int threads) { this->threads = threads; }

    Array<double> * run ();
};

#endif
