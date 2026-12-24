#include <Rcpp.h>

#include "Array.h"
#include "Componenter.h"
#include "Distancer.h"
#include "Resampler.h"
#include "Morpher.h"

using namespace Rcpp;
using namespace std;

// threads_ is NULL (no argument given) or an R integer; either way this
// normalises to imply::parallelFor's own convention, where <= 0 means serial
int resolveThreads (SEXP threads_)
{
    return Rf_isNull(threads_) ? 0 : as<int>(threads_);
}

// The dimensions of an R object, via imply, which rejects missing or negative
// values and checks the total against the object's length. A vector with no
// dim attribute is one-dimensional
int_vector dimsFromData (SEXP data_)
{
    const RObject data(data_);
    const std::vector<imply::Extent> extents = imply::dimsOf(data);
    imply::checkLength(data, extents);
    
    int_vector dim(extents.size());
    for (size_t i=0; i<extents.size(); i++)
    {
        if (extents[i] > static_cast<imply::Extent>(std::numeric_limits<int>::max()))
            throw std::runtime_error("Array extent is too large");
        dim[i] = static_cast<int>(extents[i]);
    }
    return dim;
}

void setPixdimFromData (ArrayGeometry *array, SEXP data_)
{
    const RObject data(data_);
    if (data.hasAttribute("pixdim"))
        array->setPixelDimensions(as<dbl_vector>(data.attr("pixdim")));
}

Array<double> * arrayFromData (SEXP data_)
{
    const int_vector dim = dimsFromData(data_);
    Array<double> *array = new Array<double>(dim, as<dbl_vector>(data_));
    setPixdimFromData(array, data_);
    return array;
}

// Like arrayFromData(), but read-only. Where the SEXP is already a double
// vector, this wraps R's own storage directly, with no copy in either
// direction; morph() and connected_components() always pass double vectors
// (their R wrappers coerce first), but distance_transform() and resample()
// also accept a logical array without coercing it, so a copy is still made
// there, exactly as as<dbl_vector>() below would have made it anyway
ArrayView<double> * arrayViewFromData (SEXP data_)
{
    const int_vector dim = dimsFromData(data_);
    
    ArrayView<double> *view = (TYPEOF(data_) == REALSXP)
        ? new ArrayView<double>(REAL(data_), dim)
        : new ArrayView<double>(as<dbl_vector>(NumericVector(data_)), dim);
    
    setPixdimFromData(view, data_);
    return view;
}

// The starting point for the distance transform: zero within the region (any
// nonzero element, including NA, as before) and infinite elsewhere. This is
// built in a single pass straight from R's storage, whatever its type, so
// neither a double-converted copy of a logical or integer source nor a
// separate copy of a double one is needed first
Array<double> * initialDistances (SEXP data_)
{
    const int_vector dim = dimsFromData(data_);
    const size_t n = static_cast<size_t>(Rf_xlength(data_));
    std::vector<double> values;
    values.reserve(n);
    
    imply::dispatchType(data_, [&](auto tag, auto *ptr) -> SEXP {
        typedef decltype(tag) Tag;
        if constexpr (std::is_same<Tag,imply::ComplexTag>::value)
            throw std::runtime_error("Complex arrays are not supported");
        else
        {
            std::transform(ptr, ptr + n, std::back_inserter(values), [](const typename Tag::Type x) {
                return x == 0 ? R_PosInf : 0.0;
            });
        }
        return R_NilValue;
    });
    
    Array<double> *array = new Array<double>(dim, std::move(values));
    setPixdimFromData(array, data_);
    return array;
}

Kernel * kernelFromElements (SEXP kernel_)
{
    List kernelElements(kernel_);
    string kernelName = as<string>(kernelElements["name"]);
    Kernel *kernel = NULL;
    
    if (kernelName.compare("box") == 0)
        kernel = KernelGenerator::box();
    else if (kernelName.compare("triangle") == 0)
        kernel = KernelGenerator::triangle();
    else if (kernelName.compare("mitchell-netravali") == 0)
        kernel = KernelGenerator::mitchellNetravali(as<double>(kernelElements["B"]), as<double>(kernelElements["C"]));
    else if (kernelName.compare("lanczos") == 0)
        kernel = KernelGenerator::lanczos();
    
    return kernel;
}

RcppExport SEXP is_binary (SEXP data_)
{
BEGIN_RCPP
    NumericVector data(data_);
    bool isBinary = true, anyMissing = false;
    double nonzeroValue = NA_REAL;
    
    for (int i=0; i<data.length(); i++)
    {
        if (ISNAN(data[i]))
            anyMissing = true;
        else if (data[i] != 0.0)
        {
            if (R_IsNA(nonzeroValue))
                nonzeroValue = data[i];
            else if (nonzeroValue != data[i])
            {
                isBinary = false;
                break;
            }
        }
    }
    
    // Two different nonzero values settle the matter, but otherwise the
    // result is unknown if there are any missing values
    LogicalVector result(1, !isBinary ? FALSE : (anyMissing ? NA_LOGICAL : TRUE));
    if (isBinary)
        result.attr("value") = nonzeroValue;
    return result;
END_RCPP
}

RcppExport SEXP is_symmetric (SEXP data_)
{
BEGIN_RCPP
    NumericVector data(data_);
    bool isSymmetric = true;
    
    for (int i=0; i<data.length()/2; i++)
    {
        // Missing values only match each other
        const double value = data[i], mirrorValue = data[data.length()-i-1];
        if (R_IsNA(value) != R_IsNA(mirrorValue) || (!R_IsNA(value) && value != mirrorValue))
        {
            isSymmetric = false;
            break;
        }
    }
    
    return wrap(isSymmetric);
END_RCPP
}

RcppExport SEXP get_neighbourhood (SEXP data_, SEXP width_)
{
BEGIN_RCPP
    Array<double> *array = arrayFromData(data_);
    Neighbourhood neighbourhood = array->getNeighbourhood(as<int_vector>(width_));
    
    delete array;
    
    const int size = static_cast<int>(neighbourhood.size);
    std::vector<double> offsets(size);
    for (int i=0; i<size; i++)
        offsets[i] = static_cast<double>(neighbourhood.offsets[i]);
    
    return List::create(Named("widths")=neighbourhood.widths, Named("size")=size, Named("locs")=neighbourhood.locs, Named("offsets")=offsets);
END_RCPP
}

RcppExport SEXP sample_kernel (SEXP kernel_, SEXP values_)
{
BEGIN_RCPP
    Kernel *kernel = kernelFromElements(kernel_);
    NumericVector values(values_);
    NumericVector result(values.length());
    
    for (int i=0; i<values.length(); i++)
        result[i] = kernel->evaluate(values[i]);
    
    delete kernel;
    
    return result;
END_RCPP
}

RcppExport SEXP resample (SEXP data_, SEXP kernel_, SEXP samplingScheme_, SEXP threads_)
{
BEGIN_RCPP
    ArrayView<double> *array = arrayViewFromData(data_);
    Kernel *kernel = kernelFromElements(kernel_);
    Resampler resampler(array, kernel);

    List samplingScheme(samplingScheme_);
    string schemeType = as<string>(samplingScheme["type"]);

    resampler.setThreads(resolveThreads(threads_));

    if (schemeType.compare("general") == 0)
    {
        NumericMatrix points = samplingScheme["points"];
        const dbl_vector &samples = resampler.run(points);
        return wrap(samples);
    }
    else if (schemeType.compare("grid") == 0)
    {
        List points = samplingScheme["points"];
        vector<dbl_vector> samplingVector(points.length());
        for (int i=0; i<points.length(); i++)
            samplingVector[i] = as<dbl_vector>(points[i]);
        const dbl_vector &samples = resampler.run(samplingVector);
        return wrap(samples);
    }
    else
        throw std::runtime_error("Scheme type unsupported");
END_RCPP
}

RcppExport SEXP morph (SEXP data_, SEXP kernel_, SEXP elementOp_, SEXP mergeOp_, SEXP restrictions_, SEXP renormalise_, SEXP threads_)
{
BEGIN_RCPP
    ArrayView<double> *array = arrayViewFromData(data_);
    
    Array<double> *kernelArray = arrayFromData(kernel_);
    DiscreteKernel *kernel = new DiscreteKernel(kernelArray);
    
    const string elementOpString = as<string>(elementOp_);
    ElementOp elementOp;
    if (elementOpString.compare("+") == 0)
        elementOp = PlusOp;
    else if (elementOpString.compare("-") == 0)
        elementOp = MinusOp;
    else if (elementOpString.compare("*") == 0)
        elementOp = MultiplyOp;
    else if (elementOpString.compare("i") == 0)
        elementOp = IdentityOp;
    else if (elementOpString.compare("1") == 0)
        elementOp = OneOp;
    else if (elementOpString.compare("0") == 0)
        elementOp = ZeroOp;
    else if (elementOpString.compare("==") == 0)
        elementOp = EqualOp;
    else
        throw runtime_error("Unsupported element operation specified");
    
    const string mergeOpString = as<string>(mergeOp_);
    MergeOp mergeOp;
    if (mergeOpString.compare("sum") == 0)
        mergeOp = SumOp;
    else if (mergeOpString.compare("min") == 0)
        mergeOp = MinOp;
    else if (mergeOpString.compare("max") == 0)
        mergeOp = MaxOp;
    else if (mergeOpString.compare("mean") == 0)
        mergeOp = MeanOp;
    else if (mergeOpString.compare("median") == 0)
        mergeOp = MedianOp;
    else if (mergeOpString.compare("all") == 0)
        mergeOp = AllOp;
    else if (mergeOpString.compare("any") == 0)
        mergeOp = AnyOp;
    else
        throw runtime_error("Unsupported merge operation specified");
    
    Morpher morpher(array, kernel, elementOp, mergeOp);
    
    List restrictions(restrictions_);
    morpher.setValidNeighbourhoods(as<int_vector>(restrictions["nNeighbours"]), as<int_vector>(restrictions["nNeighboursNot"]));
    morpher.setValidValues(as<dbl_vector>(restrictions["value"]), as<dbl_vector>(restrictions["valueNot"]));
    morpher.shouldRenormalise(as<bool>(renormalise_));
    morpher.setThreads(resolveThreads(threads_));
    vector<double> &samples = morpher.run();
    return wrap(samples);
END_RCPP
}

RcppExport SEXP connected_components (SEXP data_, SEXP kernel_, SEXP threads_)
{
BEGIN_RCPP
    ArrayView<double> *array = arrayViewFromData(data_);
    
    Array<double> *kernelArray = arrayFromData(kernel_);
    DiscreteKernel *kernel = new DiscreteKernel(kernelArray);
    
    // The labels are written straight into the R vector that is returned
    IntegerVector labels(no_init(Rf_xlength(data_)));
    Componenter componenter(array, kernel);
    componenter.setThreads(resolveThreads(threads_));
    componenter.run(labels.begin());
    return labels;
END_RCPP
}

RcppExport SEXP distance_transform (SEXP data_, SEXP usePixdim_, SEXP threads_)
{
BEGIN_RCPP
    Distancer distancer(initialDistances(data_), as<bool>(usePixdim_));
    distancer.setThreads(resolveThreads(threads_));
    Array<double> *distances = distancer.run();
    SEXP result = wrap(distances->getData());
    delete distances;
    return result;
END_RCPP
}

static R_CallMethodDef callMethods[] = {
    { "is_binary",              (DL_FUNC) &is_binary,               1 },
    { "is_symmetric",           (DL_FUNC) &is_symmetric,            1 },
    { "get_neighbourhood",      (DL_FUNC) &get_neighbourhood,       2 },
    { "sample_kernel",          (DL_FUNC) &sample_kernel,           2 },
    { "resample",               (DL_FUNC) &resample,                4 },
    { "morph",                  (DL_FUNC) &morph,                   7 },
    { "connected_components",   (DL_FUNC) &connected_components,    3 },
    { "distance_transform",     (DL_FUNC) &distance_transform,      3 },
    { NULL, NULL, 0 }
};

extern "C" void R_init_mmand (DllInfo *info)
{
    R_registerRoutines(info, NULL, callMethods, NULL, NULL);
    R_useDynamicSymbols(info, FALSE);
    R_forceSymbols(info, TRUE);
}
