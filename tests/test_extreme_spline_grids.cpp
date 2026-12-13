#include <catch2/catch_test_macros.hpp>
#include "interpolation.hpp"

TEST_CASE("Catmull-Rom preserves affine samples across overflowing spans") {
    auto x=std::make_shared<const std::vector<double>>(
        std::vector<double>{-1e308,0.,1e308});
    auto y=std::make_shared<const std::vector<double>>(
        std::vector<double>{-1.,0.,1.});
    interpolation::CatmullRomInterpolator<double> interp(x,y);
    REQUIRE(std::abs(interp.eval(-5e307)+0.5)<1e-14);
    REQUIRE(std::abs(interp.eval(5e307)-0.5)<1e-14);
}

TEST_CASE("Three-node not-a-knot spline avoids overflowing span") {
    interpolation::CubicSplineInterpolator<double> interp(
        {-1e308,0.,1e308},{0.,0.,1e308},
        interpolation::SplineBoundary::NotAKnot);
    REQUIRE(std::abs(interp.eval(-5e307)/1e308+0.125)<1e-14);
    REQUIRE(std::abs(interp.eval(5e307)/1e308-0.375)<1e-14);
}

TEST_CASE("Periodic spline avoids overflowing squared corner coefficient") {
    using I=interpolation::CubicSplineInterpolator<double>;
    I reference({0.,1.,2.,3.},{0.,1.,-1.,0.},
        interpolation::SplineBoundary::Periodic);
    I scaled({0.,1e160,2e160,3e160},{0.,1e160,-1e160,0.},
        interpolation::SplineBoundary::Periodic);
    for(double q:{0.5,1.5,2.5}) {
        REQUIRE(std::abs(scaled.eval(q*1e160)/1e160-reference.eval(q))<1e-14);
        REQUIRE(std::abs(scaled.derivative(q*1e160)-reference.derivative(q))<1e-14);
    }
}

TEST_CASE("Cubic spline rejects unrepresentable system widths") {
    using I=interpolation::CubicSplineInterpolator<double>;
    REQUIRE_THROWS(I({-1e308,0.,1e308},{0.,1.,2.}));
    REQUIRE_THROWS(I({0.,1e308},{0.,1.},0.,0.));
}
