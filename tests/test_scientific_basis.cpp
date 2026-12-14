#include "interpolation.hpp"
#include <catch2/catch_test_macros.hpp>
#include <cmath>

TEST_CASE("Clamped cubic B-spline reproduces a Bernstein polynomial","[scientific][bspline]") {
    using namespace interpolation;
    // On a single clamped span, the cubic B-spline basis is Bernstein.
    // The control coefficients for x^3 are (0,0,0,1).
    BSplineInterpolator<double> g({0,0,0,0,1,1,1,1},3,{0,0,0,1});
    for(unsigned i=0;i<=32;++i) {
        const double x=double(i)/32;
        REQUIRE(std::abs(g.eval(x)-x*x*x)<1e-12);
        REQUIRE(std::abs(g.derivative(x)-3*x*x)<1e-11);
        REQUIRE(std::abs(g.second_derivative(x)-6*x)<1e-10);
    }
}

TEST_CASE("Tensor B-spline reproduces an anisotropic polynomial","[scientific][bspline]") {
    using namespace interpolation;
    // Bernstein coefficients of x^2*y^3 on the unit square.
    std::vector<double> c(12,0.);
    c.back()=1.;
    TensorBSplineInterpolator<double,2> g(
        {{{0,0,0,1,1,1},{0,0,0,0,1,1,1,1}}},{{2,3}},c);
    for(double x:{0.,.17,.43,.81,1.})
        for(double y:{0.,.21,.56,.93,1.}) {
            const std::array<double,2> p{{x,y}};
            REQUIRE(std::abs(g.eval(p)-x*x*y*y*y)<1e-12);
            REQUIRE(std::abs(g.derivative(p,0)-2*x*y*y*y)<1e-11);
            REQUIRE(std::abs(g.derivative(p,1)-3*x*x*y*y)<1e-11);
            REQUIRE(std::abs(g.second_derivative(p,0,0)-2*y*y*y)<1e-10);
            REQUIRE(std::abs(g.second_derivative(p,1,1)-6*x*x*y)<1e-10);
            REQUIRE(std::abs(g.second_derivative(p,0,1)-6*x*y*y)<1e-10);
        }
}

#if defined(INTERPOLATION_WITH_EIGEN) && INTERPOLATION_WITH_EIGEN
TEST_CASE("Chebyshev series reproduces a cubic on a shifted interval","[scientific][chebyshev]") {
    using namespace interpolation;
    // T3(t)=4t^3-3t, t=(x-3)/2 on [1,5].
    Eigen::MatrixXd c=Eigen::MatrixXd::Zero(4,1);
    c(3,0)=1.;
    PiecewiseChebyshevInterpolator<double> g({1,5},{c},0.);
    for(unsigned i=0;i<=32;++i) {
        const double x=1.+double(i)/8;
        const double t=(x-3.)/2;
        REQUIRE(std::abs(g.eval(x)-(4*t*t*t-3*t))<1e-12);
        REQUIRE(std::abs(g.derivative(x)-(6*t*t-1.5))<1e-11);
        REQUIRE(std::abs(g.second_derivative(x)-6*t)<1e-10);
    }
}

TEST_CASE("B-spline least squares recovers exact cubic samples","[scientific][bspline][fit]") {
    using namespace interpolation;
    std::vector<double> x,y;
    for(unsigned i=0;i<=16;++i) {
        const double q=double(i)/16;
        x.push_back(q); y.push_back(1+2*q-3*q*q+q*q*q);
    }
    auto g=fit_bspline({0,0,0,0,1,1,1,1},3,x,y);
    for(unsigned i=0;i<32;++i) {
        const double q=(i+.37)/32;
        REQUIRE(std::abs(g.eval(q)-(1+2*q-3*q*q+q*q*q))<1e-11);
        REQUIRE(std::abs(g.derivative(q)-(2-6*q+3*q*q))<1e-10);
    }
}
#endif


TEST_CASE("B-spline rejects malformed knot vectors and nonfinite queries","[scientific][basis][robustness]") {
    using namespace interpolation;
    using G=BSplineInterpolator<double>;
    REQUIRE_THROWS_AS(G({0.,1.},2,{1.}),std::runtime_error);
    REQUIRE_THROWS_AS(G({0.,0.,1.,.5},1,{1.,2.}),std::runtime_error);
    REQUIRE_THROWS_AS(G({0.,0.,0.,1.},1,{1.,2.}),std::runtime_error);
    REQUIRE_THROWS_AS(G({0.,1.,1.,2.},1,{1.,2.}),std::runtime_error);
    G g({0.,0.,1.,1.},1,{1.,2.});
    const double nan=std::numeric_limits<double>::quiet_NaN();
    REQUIRE_THROWS_AS(g.eval(nan),std::runtime_error);
    REQUIRE_THROWS_AS(g.derivative(nan),std::runtime_error);
    REQUIRE_THROWS_AS(g.eval_de_boor(nan),std::runtime_error);
}
