#include "interpolation.hpp"
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>

TEST_CASE("Anisotropic Lagrange reproduces tensor polynomial on irregular axes","[scientific][tensor]") {
    using namespace interpolation;
    const std::array<std::vector<double>,2> axes{{{-1.,-.6,.2,.9,2.},{0.,.1,.4,1.2,2.}}};
    const auto f=[](double x,double y){return (1+x*x)*(2+y*y*y);};
    std::vector<double> values;
    for(double x:axes[0]) for(double y:axes[1]) values.push_back(f(x,y));
    AnisotropicTensorLagrangeInterpolator<double,2,3> g(axes,values);
    for(double x:{-1.,-.8,.13,.7,1.7,2.})
        for(double y:{0.,.07,.3,.8,1.7,2.}) {
            const std::array<double,2> p{{x,y}};
            REQUIRE(std::abs(g.eval(p)-f(x,y))<1e-10);
            REQUIRE(std::abs(g.derivative(p,0)-2*x*(2+y*y*y))<1e-9);
            REQUIRE(std::abs(g.derivative(p,1)-3*y*y*(1+x*x))<1e-9);
            REQUIRE(std::abs(g.second_derivative(p,0,0)-2*(2+y*y*y))<1e-8);
            REQUIRE(std::abs(g.second_derivative(p,1,1)-6*y*(1+x*x))<1e-8);
            REQUIRE(std::abs(g.second_derivative(p,0,1)-6*x*y*y)<1e-8);
        }
}

TEST_CASE("Tensor Hermite reconstructed derivatives reproduce low-degree polynomials","[scientific][tensor]") {
    using namespace interpolation;
    const std::array<std::vector<double>,2> axes{{{-1.,-.6,.2,.9,2.},{0.,.1,.4,1.2,2.}}};
    const auto f=[](double x,double y){return (1+x*x)*(2+y*y);};
    std::vector<double> values;
    for(double x:axes[0]) for(double y:axes[1]) values.push_back(f(x,y));
    auto cubic=TensorHermiteInterpolator<double,2,1>::from_values(axes,values);
    auto quintic=TensorHermiteInterpolator<double,2,2>::from_values(axes,values);
    for(double x:{-.8,.13,.7,1.7})
        for(double y:{.07,.3,.8,1.7}) {
            const std::array<double,2> p{{x,y}};
            REQUIRE(std::abs(cubic.eval(p)-f(x,y))<1e-10);
            REQUIRE(std::abs(quintic.eval(p)-f(x,y))<1e-10);
            REQUIRE(std::abs(cubic.derivative(p,0)-2*x*(2+y*y))<1e-9);
            REQUIRE(std::abs(quintic.derivative(p,0)-2*x*(2+y*y))<1e-9);
            REQUIRE(std::abs(cubic.second_derivative(p,0,1)-4*x*y)<1e-8);
            REQUIRE(std::abs(quintic.second_derivative(p,0,1)-4*x*y)<1e-8);
        }
}


TEST_CASE("Anisotropic tensor convergence under simultaneous refinement","[scientific][tensor][convergence]") {
    using namespace interpolation;
    const auto exact=[](double x,double y){return std::exp(x+0.5*y);};
    double previous=0.;
    for(unsigned n:{4u,8u,16u,32u}) {
        std::array<std::vector<double>,2> axes;
        for(unsigned i=0;i<=n;++i) {
            axes[0].push_back(double(i)/n);
            axes[1].push_back(2.*i/n);
        }
        std::vector<double> values;
        for(double x:axes[0]) for(double y:axes[1]) values.push_back(exact(x,y));
        AnisotropicTensorLagrangeInterpolator<double,2,3> g(axes,values);
        double error=0.;
        for(unsigned i=0;i<n;++i) for(unsigned j=0;j<n;++j)
            for(double a:{.23,.51,.79}) for(double b:{.23,.51,.79}) {
                const double x=(i+a)/n, y=2.*(j+b)/n;
                const double residual=std::abs(g.eval({{x,y}})-exact(x,y));
                REQUIRE(std::isfinite(residual));
                error=std::max(error,residual);
            }
        CAPTURE(n,error,previous);
        REQUIRE(error>0.);
        // The quadratic axis limits the simultaneous refinement order to three.
        const double order=n>4 ? std::log2(previous/error) : 0.;
        std::ostringstream record;
        record.imbue(std::locale::classic());
        record << std::setprecision(std::numeric_limits<double>::max_digits10)
               << "SCIENTIFIC_CONVERGENCE,TensorLagrange," << n << ',' << error << ",3,2.7,";
        if(n>4) record << order;
        INFO(record.str());
        if(n>4) REQUIRE(order>=2.7);
        else REQUIRE(error>0.);
        previous=error;
    }
}


TEST_CASE("Tensor interpolation preserves affine fields on disparate coordinate scales","[scientific][tensor][robustness]") {
    using namespace interpolation;
    // Keep squared inverse widths representable for derivative kernels.
    for(int exponent:{-200,-100,0,100,200}) {
        const double sx=std::ldexp(1.,exponent);
        const double sy=std::ldexp(1.,-exponent);
        const std::array<std::vector<double>,2> axes{{
            {0.,sx,2.*sx,3.*sx},{0.,sy,2.*sy,3.*sy}}};
        std::vector<double> values;
        for(double x:axes[0]) for(double y:axes[1])
            values.push_back(1.+2.*(x/sx)-3.*(y/sy));
        MultilinearInterpolator<double,2> linear(axes,values);
        AnisotropicTensorLagrangeInterpolator<double,2,3> lagrange(axes,values);
        for(double u:{.25,1.25,2.75}) for(double v:{.25,1.25,2.75}) {
            const std::array<double,2> p{{u*sx,v*sy}};
            const double expected=1.+2.*u-3.*v;
            CAPTURE(exponent,u,v);
            REQUIRE(std::abs(linear.eval(p)-expected)<1e-11);
            REQUIRE(std::abs(lagrange.eval(p)-expected)<1e-11);
            REQUIRE(std::abs(linear.derivative(p,0)*sx-2.)<1e-10);
            REQUIRE(std::abs(linear.derivative(p,1)*sy+3.)<1e-10);
            REQUIRE(std::abs(lagrange.derivative(p,0)*sx-2.)<1e-10);
            REQUIRE(std::abs(lagrange.derivative(p,1)*sy+3.)<1e-10);
        }
    }
}


TEST_CASE("Tensor Hermite convergence with exact mixed nodal derivatives","[scientific][tensor][convergence]") {
    using namespace interpolation;
    const auto exact=[](double x,double y){return std::exp(x+0.5*y);};
    double previous[2]={};
    for(unsigned n:{4u,8u,16u}) {
        std::array<std::vector<double>,2> axes;
        for(unsigned i=0;i<=n;++i) {
            axes[0].push_back(double(i)/n);
            axes[1].push_back(2.*i/n);
        }
        std::vector<double> cubic_data,quintic_data;
        for(double x:axes[0]) for(double y:axes[1]) {
            const double f=exact(x,y);
            for(unsigned a=0;a<2;++a) for(unsigned b=0;b<2;++b)
                cubic_data.push_back(std::ldexp(f,-int(b)));
            for(unsigned a=0;a<3;++a) for(unsigned b=0;b<3;++b)
                quintic_data.push_back(std::ldexp(f,-int(b)));
        }
        TensorHermiteInterpolator<double,2,1> cubic(axes,cubic_data);
        TensorHermiteInterpolator<double,2,2> quintic(axes,quintic_data);
        double errors[2]={};
        for(unsigned i=0;i<n;++i) for(unsigned j=0;j<n;++j)
            for(double a:{.23,.51,.79}) for(double b:{.23,.51,.79}) {
                const double x=(i+a)/n,y=2.*(j+b)/n;
                const std::array<double,2> p{{x,y}};
                const double residuals[]={std::abs(cubic.eval(p)-exact(x,y)),
                                          std::abs(quintic.eval(p)-exact(x,y))};
                for(unsigned k=0;k<2;++k) {
                    REQUIRE(std::isfinite(residuals[k]));
                    errors[k]=std::max(errors[k],residuals[k]);
                }
            }
        const char* methods[]={"TensorCubicHermite","TensorQuinticHermite"};
        const unsigned theory[]={4,6};
        const double minimum[]={3.8,5.5};
        for(unsigned k=0;k<2;++k) {
            CAPTURE(n,k,errors[k],previous[k]);
            REQUIRE(errors[k]>0.);
            const double order=n>4 ? std::log2(previous[k]/errors[k]) : 0.;
            std::ostringstream record;
            record.imbue(std::locale::classic());
            record << std::setprecision(std::numeric_limits<double>::max_digits10)
                   << "SCIENTIFIC_CONVERGENCE," << methods[k] << ',' << n
                   << ',' << errors[k] << ',' << theory[k] << ',' << minimum[k] << ',';
            if(n>4) record << order;
            INFO(record.str());
            if(n>4) REQUIRE(order>=minimum[k]);
            else REQUIRE(errors[k]>0.);
            previous[k]=errors[k];
        }
    }
}


TEST_CASE("Tensor Hermite convergence with reconstructed nodal derivatives","[scientific][tensor][convergence]") {
    using namespace interpolation;
    const auto exact=[](double x,double y){return std::exp(x+0.5*y);};
    double previous[2]={};
    for(unsigned n:{8u,16u,32u}) {
        std::array<std::vector<double>,2> axes;
        for(unsigned i=0;i<=n;++i) {
            axes[0].push_back(double(i)/n);
            axes[1].push_back(2.*i/n);
        }
        std::vector<double> values;
        for(double x:axes[0]) for(double y:axes[1]) values.push_back(exact(x,y));
        auto cubic=TensorHermiteInterpolator<double,2,1>::from_values(axes,values);
        auto quintic=TensorHermiteInterpolator<double,2,2>::from_values(axes,values);
        double errors[2]={};
        for(unsigned i=0;i<n;++i) for(unsigned j=0;j<n;++j)
            for(double a:{.23,.51,.79}) for(double b:{.23,.51,.79}) {
                const double x=(i+a)/n,y=2.*(j+b)/n;
                const std::array<double,2> p{{x,y}};
                const double residuals[]={std::abs(cubic.eval(p)-exact(x,y)),
                                          std::abs(quintic.eval(p)-exact(x,y))};
                for(unsigned k=0;k<2;++k) {
                    REQUIRE(std::isfinite(residuals[k]));
                    errors[k]=std::max(errors[k],residuals[k]);
                }
            }
        const char* methods[]={"ReconstructedCubicHermite","ReconstructedQuinticHermite"};
        const unsigned theory[]={3,5};
        const double minimum[]={2.7,4.5};
        for(unsigned k=0;k<2;++k) {
            CAPTURE(n,k,errors[k],previous[k]);
            REQUIRE(errors[k]>0.);
            const double order=n>8 ? std::log2(previous[k]/errors[k]) : 0.;
            std::ostringstream record;
            record.imbue(std::locale::classic());
            record << std::setprecision(std::numeric_limits<double>::max_digits10)
                   << "SCIENTIFIC_CONVERGENCE," << methods[k] << ',' << n
                   << ',' << errors[k] << ',' << theory[k] << ',' << minimum[k] << ',';
            if(n>8) record << order;
            INFO(record.str());
            if(n>8) REQUIRE(order>=minimum[k]);
            else REQUIRE(errors[k]>0.);
            previous[k]=errors[k];
        }
    }
}


TEST_CASE("Tensor Hermite rejects invalid derivative requests and short reconstruction stencils","[scientific][tensor][robustness]") {
    using namespace interpolation;
    using G=TensorHermiteInterpolator<double,2,1>;
    const G::Axes axes{{{0.,.5,1.},{0.,.5,1.}}};
    auto g=G::from_values(axes,std::vector<double>(9,1.));
    const G::Point p{{.25,.25}};
    REQUIRE_THROWS_AS(g.partial(p,{{3,0}}),std::runtime_error);
    REQUIRE_THROWS_AS(g.partial(p,{{0,3}}),std::runtime_error);
    REQUIRE_THROWS_AS(g.derivative(p,2),std::runtime_error);
    REQUIRE_THROWS_AS(g.second_derivative(p,0,2),std::runtime_error);
    const G::Axes short_axes{{{0.,1.},{0.,.5,1.}}};
    REQUIRE_THROWS_AS(G::from_values(short_axes,std::vector<double>(6,1.)),std::runtime_error);
}
