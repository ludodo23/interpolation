#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <interpolation.hpp>
#include <memory>
#include <vector>
#include <limits>

using namespace interpolation;
using Catch::Approx;

TEST_CASE("Hermite tangent extension and strict boundaries", "[hermite][extrapolation]") {
    auto x = std::make_shared<const std::vector<double>>(std::vector<double>{0,1,3});
    auto y = std::make_shared<const std::vector<double>>(std::vector<double>{0,1,9});
    auto d = std::make_shared<const std::vector<double>>(std::vector<double>{0,2,6});
    auto dd = std::make_shared<const std::vector<double>>(std::vector<double>{2,2,2});
    CubicHermiteInterpolator<double> c(x,y,d,ExtrapolationMode::Linear);
    QuinticHermiteInterpolator<double> q(x,y,d,dd,ExtrapolationMode::Linear);
    CatmullRomInterpolator<double> m(x,y,ExtrapolationMode::Linear);
    for(double z : {-1.0,4.0}) {
        const double expected = z < 0 ? 0 : 15;
        REQUIRE(c.eval(z) == Approx(expected));
        REQUIRE(q.eval(z) == Approx(expected));
        REQUIRE(c.derivative(z) == Approx(z < 0 ? 0 : 6));
        REQUIRE(q.derivative(z) == Approx(z < 0 ? 0 : 6));
        REQUIRE(c.second_derivative(z) == 0);
        REQUIRE(q.second_derivative(z) == 0);
    }
    REQUIRE(m.eval(-1) == Approx(-1));
    REQUIRE(m.eval(4) == Approx(13));
    for(auto mode : {ExtrapolationMode::None, ExtrapolationMode::Polynomial, ExtrapolationMode::Throw}) {
        QuinticHermiteInterpolator<double> p(x,y,d,dd,mode);
        REQUIRE(p.eval(0) == Approx(0));
        REQUIRE(p.eval(3) == Approx(9));
        REQUIRE_THROWS(p.eval(std::numeric_limits<double>::quiet_NaN()));
        if(mode == ExtrapolationMode::Throw) {
            REQUIRE_THROWS(p.eval(-1));
            REQUIRE_THROWS(p.derivative(4));
            REQUIRE_THROWS(p.second_derivative(-1));
        } else {
            REQUIRE(p.eval(4) == Approx(mode == ExtrapolationMode::None ? 9 : 16));
        }
    }
}

TEST_CASE("Quintic Hermite reproduces degree five on nonuniform knots", "[hermite][validation]") {
    auto x = std::make_shared<const std::vector<double>>(std::vector<double>{-1,-0.2,0.1,1.3,2});
    auto y = std::make_shared<std::vector<double>>();
    auto d = std::make_shared<std::vector<double>>();
    auto dd = std::make_shared<std::vector<double>>();
    auto f = [](double z){return z*z*z*z*z + 2*z*z - z + 1;};
    auto df = [](double z){return 5*z*z*z*z + 4*z - 1;};
    auto ddf = [](double z){return 20*z*z*z + 4;};
    for(double z : *x) { y->push_back(f(z)); d->push_back(df(z)); dd->push_back(ddf(z)); }
    QuinticHermiteInterpolator<double> q(x,y,d,dd);
    for(int i=0;i<=300;++i) {
        double z=-1+i/100.0;
        REQUIRE(q.eval(z) == Approx(f(z)).margin(1e-10));
        REQUIRE(q.derivative(z) == Approx(df(z)).margin(1e-9));
        REQUIRE(q.second_derivative(z) == Approx(ddf(z)).margin(1e-8));
    }
}
