#ifndef _MERGE_ACCUMULATOR_H_
#define _MERGE_ACCUMULATOR_H_

// One small accumulator type per MergeOp, so Morpher::runImpl() can be
// instantiated once per merge operation instead of routing every one of them
// through a shared std::vector<double>. Min/Max/All/Any only ever need one
// running double; Sum/Mean only need a running total and a count. Median is
// the one merge op that genuinely needs to collect every contributing value
// (for std::partial_sort), so it alone still holds a vector

struct MinAccumulator
{
    double v;
    MMAND_ALWAYS_INLINE void reset () { v = R_PosInf; }
    MMAND_ALWAYS_INLINE void accumulate (const double value) { if (!R_IsNA(value)) v = std::min(v, value); }
    MMAND_ALWAYS_INLINE double merge () const { return v; }
};

struct MaxAccumulator
{
    double v;
    MMAND_ALWAYS_INLINE void reset () { v = R_NegInf; }
    MMAND_ALWAYS_INLINE void accumulate (const double value) { if (!R_IsNA(value)) v = std::max(v, value); }
    MMAND_ALWAYS_INLINE double merge () const { return v; }
};

struct AllAccumulator
{
    double v;
    MMAND_ALWAYS_INLINE void reset () { v = 1.0; }
    MMAND_ALWAYS_INLINE void accumulate (const double value) { if (!R_IsNA(value) && value == 0.0) v = 0.0; }
    MMAND_ALWAYS_INLINE double merge () const { return v; }
};

struct AnyAccumulator
{
    double v;
    MMAND_ALWAYS_INLINE void reset () { v = 0.0; }
    MMAND_ALWAYS_INLINE void accumulate (const double value) { if (!R_IsNA(value) && value != 0.0) v = 1.0; }
    MMAND_ALWAYS_INLINE double merge () const { return v; }
};

struct SumAccumulator
{
    double sum;
    size_t n;
    MMAND_ALWAYS_INLINE void reset () { sum = 0.0; n = 0; }
    MMAND_ALWAYS_INLINE void accumulate (const double value) { if (!R_IsNA(value)) { sum += value; n++; } }
    MMAND_ALWAYS_INLINE double merge () const { return n == 0 ? NA_REAL : sum; }
};

struct MeanAccumulator
{
    double sum;
    size_t n;
    MMAND_ALWAYS_INLINE void reset () { sum = 0.0; n = 0; }
    MMAND_ALWAYS_INLINE void accumulate (const double value) { if (!R_IsNA(value)) { sum += value; n++; } }
    MMAND_ALWAYS_INLINE double merge () const { return n == 0 ? NA_REAL : sum / static_cast<double>(n); }
};

// The one accumulator that still needs a vector -- the median genuinely
// depends on every contributing value, not just a running summary of them
struct MedianAccumulator
{
    dbl_vector values;
    
    MMAND_ALWAYS_INLINE void reset () { values.clear(); }
    MMAND_ALWAYS_INLINE void accumulate (const double value) { if (!R_IsNA(value)) values.push_back(value); }
    
    double merge ()
    {
        if (values.size() == 0)
            return NA_REAL;
        else if (values.size() == 1)
            return values[0];
        
        const size_t middleIndex = values.size() / 2;
        std::partial_sort(values.begin(), values.begin()+middleIndex+1, values.end());
        if (values.size() % 2 == 0)
            return (values[middleIndex-1] + values[middleIndex]) / 2.0;
        else
            return values[middleIndex];
    }
};

#endif
