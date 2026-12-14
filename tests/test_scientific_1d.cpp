#include "interpolation.hpp"
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <memory>
#include <vector>

namespace {
using Samples = std::shared_ptr<std::vector<double>>;
template<class F>
Samples sample(const Samples& x, F f) {
    auto y=std::make_shared<std::vector<double>>();
    for(double q:*x) y->push_back(f(q));
    return y;
}
Samples uniform_grid(unsigned n) {
    auto x=std::make_shared<std::vector<double>>();
    for(unsigned i=0;i<=n;++i) x->push_back(double(i)/n);
    return x;
}
template<class I,class F>
double max_error(const I& interp,F exact,unsigned n) {
    double error=0.;
    // Interior off-node probes, including every cell.
    for(unsigned i=0;i<n;++i)
        for(double t:{0.23,0.51,0.79}) {
            const double q=(i+t)/n;
            error=std::max(error,std::abs(interp.eval(q)-exact(q)));
        }
    return error;
}
}

TEST_CASE("Polynomial reproduction on nonuniform one-dimensional grids","[scientific][1d]") {
    using namespace interpolation;
    auto x=std::make_shared<std::vector<double>>(std::initializer_list<double>{-1.,-.7,.1,.4,1.3,2.});
    const auto p=[](double q){return 1.+2.*q-3.*q*q+q*q*q;};
    const auto dp=[](double q){return 2.-6.*q+3.*q*q;};
    const auto ddp=[](double q){return -6.+6.*q;};
    auto y=sample(x,p),d=sample(x,dp),dd=sample(x,ddp);
    CubicHermiteInterpolator<double> cubic(x,y,d);
    QuinticHermiteInterpolator<double> quintic(x,y,d,dd);
    const auto quadratic=[](double q){return 1.+2.*q-3.*q*q;};
    QuadraticInterpolator<double> lagrange(x,sample(x,quadratic));
    LinearInterpolator<double> linear(x,sample(x,[](double q){return 1.+2.*q;}));
    for(unsigned i=0;i+1<x->size();++i)
        for(double t:{0.,.23,.51,.79,1.}) {
            const double q=(*x)[i]+t*((*x)[i+1]-(*x)[i]);
            REQUIRE(std::abs(linear.eval(q)-(1.+2.*q))<1e-12);
            REQUIRE(std::abs(lagrange.eval(q)-quadratic(q))<1e-12);
            REQUIRE(std::abs(lagrange.derivative(q)-(2.-6.*q))<1e-11);
            REQUIRE(std::abs(cubic.eval(q)-p(q))<1e-12);
            REQUIRE(std::abs(cubic.derivative(q)-dp(q))<1e-11);
            REQUIRE(std::abs(cubic.second_derivative(q)-ddp(q))<1e-10);
            REQUIRE(std::abs(quintic.eval(q)-p(q))<1e-12);
            REQUIRE(std::abs(quintic.derivative(q)-dp(q))<1e-11);
            REQUIRE(std::abs(quintic.second_derivative(q)-ddp(q))<1e-10);
        }
}

TEST_CASE("Smooth function convergence of local one-dimensional methods","[scientific][convergence]") {
    using namespace interpolation;
    const auto f=[](double q){return std::exp(q);};
    double previous[4]={};
    const double minimum_order[]={1.8,2.7,3.8,5.5};
    for(unsigned n:{4u,8u,16u}) {
        auto x=uniform_grid(n),y=sample(x,f);
        LinearInterpolator<double> linear(x,y);
        QuadraticInterpolator<double> quadratic(x,y);
        CubicHermiteInterpolator<double> cubic(x,y,y);
        QuinticHermiteInterpolator<double> quintic(x,y,y,y);
        const double errors[]={max_error(linear,f,n),max_error(quadratic,f,n),
                               max_error(cubic,f,n),max_error(quintic,f,n)};
        for(unsigned j=0;j<4;++j) {
            CAPTURE(n,j,errors[j],previous[j]);
            REQUIRE(std::isfinite(errors[j]));
            REQUIRE(errors[j]>0.);
            if(n>4) REQUIRE(std::log2(previous[j]/errors[j])>=minimum_order[j]);
            previous[j]=errors[j];
        }
    }
}
