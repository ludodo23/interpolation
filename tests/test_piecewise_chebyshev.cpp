#include <interpolation.hpp>

#if defined(INTERPOLATION_WITH_EIGEN) && INTERPOLATION_WITH_EIGEN
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <cmath>
#include <vector>

using interpolation::PiecewiseChebyshevInterpolator;
using interpolation::ExtrapolationMode;
using Catch::Approx;

TEST_CASE("Chebyshev recovers polynomial on nonuniform samples", "[chebyshev]") {
    std::vector<double> x{0,.1,.4,.7,1,1.3,1.8,2.4,3};
    std::vector<double> y;
    for(double q:x) y.push_back(1+2*q-3*q*q+q*q*q);
    auto p=PiecewiseChebyshevInterpolator<double>::fit({0,1,3},x,y,3);
    for(double q=0;q<=3;q+=.025) {
        CHECK(p.eval(q)==Approx(1+2*q-3*q*q+q*q*q).margin(1e-10));
        CHECK(p.derivative(q)==Approx(2-6*q+3*q*q).margin(1e-10));
        CHECK(p.second_derivative(q)==Approx(-6+6*q).margin(1e-10));
    }
}
TEST_CASE("Chebyshev vector adaptive approximation", "[chebyshev]") {
    using V=Eigen::VectorXd;
    auto f=[](double x)->V { V v(2); v<<std::sin(x),std::cos(x); return v; };
    auto p=PiecewiseChebyshevInterpolator<V>::approximate(f,0,10,5,1e-8);
    REQUIRE(p.xdata().size()>2);
    for(int i=0;i<=1000;++i) {
        double x=i*.01;
        CHECK((p.eval(x)-f(x)).norm()<3e-8);
    }
    for(double x:p.xdata()) CHECK((p.eval(x)-f(x)).norm()<1e-10);
}
TEST_CASE("Chebyshev preserves std::vector components", "[chebyshev]") {
    using V = std::vector<double>;
    const auto p = PiecewiseChebyshevInterpolator<V>::fit(
        {0., 2.}, {0., 1., 2.}, {{1., 4.}, {3., 1.}, {5., -2.}}, 1);

    const auto value = p.eval(0.5);
    REQUIRE(value.size() == 2);
    CHECK(value[0] == Approx(2.));
    CHECK(value[1] == Approx(2.5));

    const auto slope = p.derivative(0.5);
    REQUIRE(slope.size() == 2);
    CHECK(slope[0] == Approx(2.));
    CHECK(slope[1] == Approx(-3.));
}
TEST_CASE("Chebyshev coefficient convention and extrapolation", "[chebyshev]") {
    Eigen::MatrixXd c(3,1); c<<1,2,3;
    using P=PiecewiseChebyshevInterpolator<double>;
    P p({0,2},{c},0.);
    CHECK(p.eval(1)==Approx(-2));
    CHECK(p.derivative(1)==Approx(2));
    CHECK(p.second_derivative(1)==Approx(12));
    CHECK(p.eval(3)==Approx(6));
    CHECK(p.derivative(3)==0);
    P linear({0,2},{c},0.,ExtrapolationMode::Linear);
    CHECK(linear.eval(3)==Approx(20));
    CHECK(linear.derivative(3)==Approx(14));
    CHECK(linear.second_derivative(3)==0);
    P poly({0,2},{c},0.,ExtrapolationMode::Polynomial);
    CHECK(poly.eval(3)==Approx(26));
    P strict({0,2},{c},0.,ExtrapolationMode::Throw);
    CHECK_THROWS(strict.eval(3));
    CHECK_THROWS(strict.derivative(-1));
    CHECK_THROWS(p.eval(std::numeric_limits<double>::quiet_NaN()));
}
TEST_CASE("Chebyshev rejects invalid construction", "[chebyshev]") {
    using P=PiecewiseChebyshevInterpolator<double>;
    CHECK_THROWS(P::fit({0,1},{0,.5,1},{1,2,3},3));
    CHECK_THROWS(P::fit({0,1},{0,0,1},{1,2,3},2));
    CHECK_THROWS(P::approximate([](double x){return std::sin(x);},0,10,2,1e-14,0,0));
    Eigen::MatrixXd c(1,1); c<<1;
    CHECK_THROWS(P({0,0},{c},0.));
}
TEST_CASE("Chebyshev chooses right segment at internal knots", "[chebyshev]") {
    Eigen::MatrixXd a(1,1),b(1,1); a<<1; b<<2;
    PiecewiseChebyshevInterpolator<double> p({0,1,2},{a,b},0.);
    CHECK(p.eval(.999)==Approx(1));
    CHECK(p.eval(1)==Approx(2));
    CHECK(p.eval(2)==Approx(2));
}
#endif
