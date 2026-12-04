#ifndef _ARRAY_H_
#define _ARRAY_H_

#include "imply.h"

#include <Rcpp.h>

struct Neighbourhood
{
    size_t size;
    std::vector<int> widths;
    Rcpp::IntegerMatrix locs;
    std::vector<ptrdiff_t> offsets;
};

// Shared by ArrayGeometry::getNeighbourhood()'s three overloads. The
// calculation only ever touches dims, never any array's data, so it isn't a
// member and doesn't need to be templated on an element type. Builds its
// offsets by walking with imply::OffsetWalker
Neighbourhood computeNeighbourhood (const int nDims, const std::vector<int> &dims, const std::vector<int> &widths);

// The geometry shared by Array<T> (owned, mutable storage) and ArrayView<T>
// (read-only, maybe-zero-copy storage): dimensions, pixel size, and the
// indexing/neighbourhood arithmetic built on them. These are quite separate
// from either class's storage strategy.
//
// Built on imply::DynamicRaster for the canonical stride vector and length.
// Every dimension is treated as spatial (dims.size(), not Raster's own
// medical-imaging-shaped default of at most 3), since mmand has no notion of
// a multi-valued voxel for a spatial/element split to apply to
class ArrayGeometry
{
protected:
    imply::DynamicRaster raster;
    std::vector<int> dims;
    std::vector<double> pixdims;
    int nDims;
    
    ArrayGeometry ()
        : nDims(0) {}
    
    ArrayGeometry (const std::vector<int> &dims)
        : raster(toExtents(dims), static_cast<int>(dims.size())),
          dims(dims), pixdims(dims.size(), 1.0), nDims(static_cast<int>(dims.size())) {}
    
private:
    static std::vector<imply::Extent> toExtents (const std::vector<int> &dims)
    {
        std::vector<imply::Extent> extents(dims.size());
        for (size_t i=0; i<dims.size(); i++)
            extents[i] = static_cast<imply::Extent>(dims[i]);
        return extents;
    }
    
public:
    const std::vector<int> & getDimensions () const { return dims; }
    int getDimensionality () const { return nDims; }
    const std::vector<double> & getPixelDimensions () const { return pixdims; }
    const std::vector<size_t> & getStrides () const { return raster.strides(); }
    
    size_t size () const { return raster.size(); }
    bool empty () const { return size() == 0; }
    
    size_t countLines (const int dim) const { return raster.countLines(dim); }
    size_t lineOffset (const size_t n, const int dim) const { return static_cast<size_t>(raster.lineOffset(n, dim)); }
    
    void setPixelDimensions (const std::vector<double> &newPixdims);
    
    void flattenIndex (const std::vector<int> &loc, size_t &result) const;
    void expandIndex (const size_t &loc, std::vector<int> &result) const;
    
    size_t flattenIndex (const std::vector<int> &loc) const
    {
        size_t n;
        flattenIndex(loc, n);
        return n;
    }
    
    Neighbourhood getNeighbourhood () const { return computeNeighbourhood(nDims, dims, dims); }
    Neighbourhood getNeighbourhood (const int width) const
    {
        std::vector<int> widths(nDims, width);
        return computeNeighbourhood(nDims, dims, widths);
    }
    Neighbourhood getNeighbourhood (const std::vector<int> &widths) const { return computeNeighbourhood(nDims, dims, widths); }
};

// A read-only stand-in for Array<T>, used for inputs which are never mutated.
// Where the source is already an R double vector, imply::View lets this wrap
// its memory directly, with no copy at all. Where it isn't (distanceTransform
// and resample both accept a logical array without coercing it first), one
// copy -- for the type conversion itself, not a second copy on top of it -- is
// unavoidable, and is held in ownedData instead
template <typename DataType> class ArrayView : public ArrayGeometry
{
protected:
    std::vector<DataType> ownedData;   // populated only when a copy was unavoidable; empty otherwise
    imply::View<const DataType> data;  // always the actual accessor, pointing at ownedData or external memory
    
    static size_t product (const std::vector<int> &dims)
    {
        size_t n = 1;
        for (size_t i=0; i<dims.size(); i++)
            n *= size_t(dims[i]);
        return n;
    }
    
public:
    typedef const DataType & ConstReference;
    typedef imply::StrideIterator<const DataType> ConstIterator;
    
    // Zero-copy: wraps memory owned by someone else (typically R's own
    // storage for a REALSXP) for the lifetime of this object
    ArrayView (const DataType *ptr, const std::vector<int> &dims)
        : ArrayGeometry(dims), data(ptr, product(dims)) {}
    
    // Owning: used when the source needed converting first, so a copy can't
    // be avoided. Moved in, not copied again, so this remains a single copy
    ArrayView (std::vector<DataType> values, const std::vector<int> &dims)
        : ArrayGeometry(dims), ownedData(std::move(values)), data(ownedData.data(), ownedData.size()) {}
    
    ConstIterator begin () const { return ConstIterator(data.data()); }
    ConstIterator end () const { return ConstIterator(data.data() + data.size()); }
    
    ConstIterator beginLine (const size_t n, const int dim) const { return ConstIterator(data.data() + lineOffset(n,dim), getStrides()[dim]); }
    ConstIterator endLine (const size_t n, const int dim) const { return beginLine(n,dim) + getDimensions()[dim]; }
    
    ConstReference at (const size_t n) const
    {
        if (n >= data.size())
            throw std::out_of_range("ArrayView index out of range");
        return data[n];
    }
};

// Owned, mutable storage over an ArrayGeometry; used for kernel arrays and
// working/output buffers. All of the dims/strides/pixdim/neighbourhood logic
// is shared through ArrayGeometry; this class only adds what's specific to
// owning storage: the data itself, read-write access, and whole-array/line
// iteration
template <typename DataType> class Array : public ArrayGeometry
{
protected:
    std::vector<DataType> data;
    
public:
    typedef imply::StrideIterator<const DataType> ConstIterator;
    typedef imply::StrideIterator<DataType> Iterator;
    typedef const DataType & ConstReference;
    typedef DataType & Reference;
    
    Array () {}
    
    Array (const std::vector<int> &dims, const DataType &value)
        : ArrayGeometry(dims), data(this->size(), value) {}
    
    Array (const std::vector<int> &dims, const std::vector<DataType> &data)
        : ArrayGeometry(dims), data(data) {}
    
    // Takes ownership of a vector built for the purpose, rather than copying it
    Array (const std::vector<int> &dims, std::vector<DataType> &&data)
        : ArrayGeometry(dims), data(std::move(data)) {}
    
    Array (const Array<DataType> &other)
        : ArrayGeometry(other), data(other.data) {}
    
    Array (const ArrayView<DataType> &view)
        : ArrayGeometry(view), data(view.begin(), view.end()) {}
    
    void fill (const DataType &value) { data.assign(data.size(), value); }
    
    ConstIterator begin () const { return ConstIterator(data.data()); }
    Iterator begin () { return Iterator(data.data()); }
    ConstIterator end () const { return ConstIterator(data.data() + data.size()); }
    Iterator end () { return Iterator(data.data() + data.size()); }
    
    ConstIterator beginLine (const std::vector<int> &begin, const int dim) const { return ConstIterator(&at(begin), getStrides()[dim]); }
    Iterator beginLine (const std::vector<int> &begin, const int dim) { return Iterator(&at(begin), getStrides()[dim]); }
    ConstIterator endLine (const std::vector<int> &begin, const int dim) const
    {
        const size_t offset = (getDimensions()[dim] - begin[dim]) * getStrides()[dim];
        return ConstIterator(&at(begin) + offset, getStrides()[dim]);
    }
    Iterator endLine (const std::vector<int> &begin, const int dim)
    {
        const size_t offset = (getDimensions()[dim] - begin[dim]) * getStrides()[dim];
        return Iterator(&at(begin) + offset, getStrides()[dim]);
    }
    
    // The index n here is the line number; it doesn't match the argument to at()
    ConstIterator beginLine (const size_t n, const int dim) const { return ConstIterator(data.data() + lineOffset(n,dim), getStrides()[dim]); }
    Iterator beginLine (const size_t n, const int dim) { return Iterator(data.data() + lineOffset(n,dim), getStrides()[dim]); }
    ConstIterator endLine (const size_t n, const int dim) const { return beginLine(n,dim) + getDimensions()[dim]; }
    Iterator endLine (const size_t n, const int dim) { return beginLine(n,dim) + getDimensions()[dim]; }
    
    ConstReference at (const size_t n) const { return data.at(n); }
    ConstReference at (const std::vector<int> &loc) const { return data.at(flattenIndex(loc)); }
    
    Reference at (const size_t n) { return data.at(n); }
    Reference at (const std::vector<int> &loc) { return data.at(flattenIndex(loc)); }
    
    ConstReference operator[] (const size_t n) const { return data[n]; }
    ConstReference operator[] (const std::vector<int> &loc) const { return data[flattenIndex(loc)]; }
    
    Reference operator[] (const size_t n) { return data[n]; }
    Reference operator[] (const std::vector<int> &loc) { return data[flattenIndex(loc)]; }
    
    const std::vector<DataType> & getData () const { return data; }
};

#endif
