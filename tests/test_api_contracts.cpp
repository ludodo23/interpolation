#include "interpolation.hpp"
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

using namespace interpolation;
using Catch::Approx;

TEST_CASE("Raw batch argument contract", "[api][batch]") {
    auto x = std::make_shared<std::vector<double>>(std::initializer_list<double>{0,1,3});
    auto y = std::make_shared<std::vector<double>>(std::initializer_list<double>{1,3,7});
    LinearInterpolator<double> f(x,y);
    double q[] = {0.5,2.0}, out[2]{};
    REQUIRE_NOTHROW(f.eval_batch(nullptr,0,nullptr));
    REQUIRE_THROWS(f.eval_batch(q,-1,out));
    REQUIRE_THROWS(f.eval_batch(nullptr,2,out));
    REQUIRE_THROWS(f.eval_batch(q,2,nullptr));
    f.eval_batch(q,2,out);
    REQUIRE(out[0] == Approx(2));
    REQUIRE(out[1] == Approx(5));
}

TEST_CASE("Linear and Catmull-Rom analytic derivatives", "[api][derivative]") {
    auto x = std::make_shared<std::vector<double>>(std::initializer_list<double>{0,1,3});
    auto y = std::make_shared<std::vector<double>>(std::initializer_list<double>{1,3,7});
    for (auto mode : {ExtrapolationMode::None,ExtrapolationMode::Linear,
                      ExtrapolationMode::Polynomial,ExtrapolationMode::Throw}) {
        LinearInterpolator<double> f(x,y,mode);
        CatmullRomInterpolator<double> g(x,y,mode);
        for(double q : {0.,0.5,1.,2.,3.}) {
            REQUIRE(f.derivative(q) == Approx(2));
            REQUIRE(g.derivative(q) == Approx(2));
            REQUIRE(f.second_derivative(q) == Approx(0).margin(1e-12));
            REQUIRE(g.second_derivative(q) == Approx(0).margin(1e-12));
        }
        for(double q : {-1.,4.}) {
            if(mode == ExtrapolationMode::Throw) {
                REQUIRE_THROWS(f.derivative(q));
                REQUIRE_THROWS(g.derivative(q));
                REQUIRE_THROWS(f.second_derivative(q));
                REQUIRE_THROWS(g.second_derivative(q));
            } else {
                const double expected = mode == ExtrapolationMode::None ? 0. : 2.;
                REQUIRE(f.derivative(q) == Approx(expected));
                REQUIRE(g.derivative(q) == Approx(expected));
                REQUIRE(f.second_derivative(q) == Approx(0).margin(1e-12));
                REQUIRE(g.second_derivative(q) == Approx(0).margin(1e-12));
            }
        }
        REQUIRE_THROWS(f.derivative(std::numeric_limits<double>::quiet_NaN()));
        REQUIRE_THROWS(g.second_derivative(std::numeric_limits<double>::infinity()));
    }
    auto z = std::make_shared<std::vector<double>>(std::initializer_list<double>{0,1,5});
    LinearInterpolator<double> f(x,z);
    REQUIRE(f.derivative(1.) == Approx(2));
}
