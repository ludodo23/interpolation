#include <catch2/catch_test_macros.hpp>
#include "interpolation.hpp"

TEST_CASE("Quintic Hermite reproduces polynomials through degree five") {
    using namespace interpolation;
    auto ptr=[](std::vector<double> v) {
        return std::make_shared<const std::vector<double>>(std::move(v));
    };
    for(double h:{std::ldexp(1.,-20),1.,std::ldexp(1.,20)}) {
        for(int degree=0;degree<=5;++degree) {
            auto f=[=](double t,int order) {
                if(degree<order) return 0.;
                double c=1.;
                for(int j=0;j<order;++j) c*=degree-j;
                return c*std::pow(t,degree-order);
            };
            std::vector<double> x,y,d,dd;
            for(double t:{0.,0.25,1.}) {
                x.push_back(t*h); y.push_back(f(t,0));
                d.push_back(f(t,1)/h); dd.push_back(f(t,2)/h/h);
            }
            QuinticHermiteInterpolator<double> interp(ptr(x),ptr(y),ptr(d),ptr(dd),
                ExtrapolationMode::Polynomial);
            for(double t:{-0.125,0.,0.125,0.25,0.5,0.875,1.,1.125,
                    std::nextafter(0.25,0.),std::nextafter(0.25,1.)}) {
                const double tol=4096*std::numeric_limits<double>::epsilon();
                REQUIRE(std::abs(interp.eval(t*h)-f(t,0))<=tol);
                REQUIRE(std::abs(interp.derivative(t*h)*h-f(t,1))<=tol);
                REQUIRE(std::abs(interp.second_derivative(t*h)*h*h-f(t,2))<=tol);
            }
        }
    }
}
