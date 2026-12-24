#ifndef _KERNEL_H_
#define _KERNEL_H_

#include <memory>

#include "Array.h"

// Base class for all kernels
// Defines support but will always evaluate to zero
class Kernel
{
protected:
    double supportMin, supportMax;
    
public:
    Kernel ()
        : supportMin(0.0), supportMax(0.0) {}
    Kernel (const double supportMin, const double supportMax)
        : supportMin(supportMin), supportMax(supportMax) {}
    
    virtual ~Kernel () {}
    
    virtual double evaluate (const double x) const { return 0.0; }
    
    double getSupportMin () const { return supportMin; }
    
    double getSupportMax () const { return supportMax; }
    
    bool isWithinSupport (const double x) const
    {
        double absX = fabs(x);
        return (absX >= supportMin && absX <= supportMax);
    }
};

// Discrete kernel
// This kernel is defined only at integral locations in a grid
// It is used when the image dimensions aren't changing
class DiscreteKernel : public Kernel
{
protected:
    std::unique_ptr<Array<double>> values;
    
public:
    DiscreteKernel (std::unique_ptr<Array<double>> kernelArray)
        : values(std::move(kernelArray))
    {
        supportMin = 0.0;
        supportMax = 0.0;
        
        const std::vector<int> &dims = values->getDimensions();
        for (std::vector<int>::const_iterator i = dims.begin(); i != dims.end(); i++)
        {
            double currentSupportMax = floor(static_cast<double>(*i) / 2.0);
            if (currentSupportMax > supportMax)
                supportMax = currentSupportMax;
        }
    }
    
    // The kernel retains ownership of the array
    Array<double> * getArray () const { return values.get(); }
};

template <int N>
struct PolynomialEvaluator
{
private:
    const Rcpp::NumericVector *coefficients;
    const PolynomialEvaluator<N-1> child;

public:
    PolynomialEvaluator (const Rcpp::NumericVector *coefficients)
        : coefficients(coefficients), child(coefficients) {}

    double operator() (const double x) const { return (*coefficients)[N] + x * child(x); }
};

template <>
struct PolynomialEvaluator<0>
{
private:
    const Rcpp::NumericVector *coefficients;

public:
    PolynomialEvaluator (const Rcpp::NumericVector *coefficients)
        : coefficients(coefficients) {}

    double operator() (const double x) const { return (*coefficients)[0]; }
};

// General polynomial kernel
// Evaluates to a polynomial function of location, within the support region
template <int Degree>
class PolynomialKernel : public Kernel
{
protected:
    Rcpp::NumericVector coefficients;
    PolynomialEvaluator<Degree> evaluator;
    
public:
    PolynomialKernel (const Rcpp::NumericVector &coefficients, const double supportMin, const double supportMax)
        : Kernel(supportMin,supportMax), coefficients(coefficients), evaluator(&this->coefficients)
    {
        std::reverse(this->coefficients.begin(), this->coefficients.end());
    }
    
    double evaluate (const double x) const;
};

// Composite kernel
// A kernel comprised of several other kernels with different supports
class CompositeKernel : public Kernel
{
protected:
    std::vector<std::unique_ptr<Kernel>> kernels;
    
public:
    CompositeKernel (std::vector<std::unique_ptr<Kernel>> components)
        : kernels(std::move(components))
    {
        supportMin = R_PosInf;
        supportMax = R_NegInf;
        
        for (const auto &kernel : kernels)
        {
            supportMin = std::min(supportMin, kernel->getSupportMin());
            supportMax = std::max(supportMax, kernel->getSupportMax());
        }
    }
    
    double evaluate (const double x) const;
};

// Lanczos kernel: windowed sinc kernel with five lobes, namely the central one
// and two on each side, giving a support of 3.0
class LanczosKernel : public Kernel
{
public:
    LanczosKernel ()
    {
        supportMin = -3.0;
        supportMax = 3.0;
    }
    
    double evaluate (const double x) const;
};

// Kernel generator
// A container for static functions to generate special case kernels easily
class KernelGenerator
{
public:
    static std::unique_ptr<Kernel> box ();
    static std::unique_ptr<Kernel> triangle ();
    static std::unique_ptr<Kernel> mitchellNetravali (const double B, const double C);
    static std::unique_ptr<Kernel> lanczos ();
};

#endif
