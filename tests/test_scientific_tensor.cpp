#include "interpolation.hpp"
#include <catch2/catch_test_macros.hpp>
#include <cmath>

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
