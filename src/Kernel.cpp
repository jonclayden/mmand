#include <Rcpp.h>

#include "Kernel.h"

template <int Degree>
double PolynomialKernel<Degree>::evaluate (const double x) const
{
    if (!isWithinSupport(x))
        return 0.0;
    else
        return evaluator(fabs(x));
}

double CompositeKernel::evaluate (const double x) const
{
    if (kernels.size() == 0)
        return 0.0;
    else if (!isWithinSupport(x))
        return 0.0;
    else
    {
        for (const auto &kernel : kernels)
        {
            if (kernel->isWithinSupport(x))
                return kernel->evaluate(x);
        }
        
        return 0.0;
    }
}

double LanczosKernel::evaluate (const double x) const
{
    if (!isWithinSupport(x))
        return 0.0;
    else if (x == 0.0)
        return 1.0;
    else
        return (3.0 * sinpi(x) * sinpi(x/3.0)) / (R_pow_di(x*M_PI, 2));
}

// Box kernel: constant value of 1.0, support of 0.5
// Used for nearest-neighbour sampling
std::unique_ptr<Kernel> KernelGenerator::box ()
{
    Rcpp::NumericVector coefficients(1);
    coefficients[0] = 1.0;
    return std::make_unique<PolynomialKernel<0>>(coefficients, 0.0, 0.5);
}

// Triangle kernel: linear slope downwards from 0 to 1
// Used for linear interpolation
std::unique_ptr<Kernel> KernelGenerator::triangle ()
{
    Rcpp::NumericVector coefficients(2);
    coefficients[0] = 1.0;
    coefficients[1] = -1.0;
    return std::make_unique<PolynomialKernel<1>>(coefficients, 0.0, 1.0);
}

// Mitchell-Netravali family of cubic kernels
std::unique_ptr<Kernel> KernelGenerator::mitchellNetravali (const double B, const double C)
{
    Rcpp::NumericVector coefficients1 = Rcpp::NumericVector(4, 0.0);
    coefficients1[0] = 1.0 - B/3.0;
    coefficients1[2] = -3.0 + 2.0*B + C;
    coefficients1[3] = 2.0 - 1.5*B - C;
    
    Rcpp::NumericVector coefficients2 = Rcpp::NumericVector(4, 0.0);
    coefficients2[0] = 4.0*B/3.0 + 4.0*C;
    coefficients2[1] = -2.0*B - 8.0*C;
    coefficients2[2] = B + 5.0*C;
    coefficients2[3] = -B/6.0 - C;
    
    std::vector<std::unique_ptr<Kernel>> kernels;
    kernels.push_back(std::make_unique<PolynomialKernel<3>>(coefficients1, 0.0, 1.0));
    kernels.push_back(std::make_unique<PolynomialKernel<3>>(coefficients2, 1.0, 2.0));
    return std::make_unique<CompositeKernel>(std::move(kernels));
}

std::unique_ptr<Kernel> KernelGenerator::lanczos ()
{
    return std::make_unique<LanczosKernel>();
}
