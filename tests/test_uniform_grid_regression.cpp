#include <catch2/catch_test_macros.hpp>
#include "interpolation.hpp"

TEST_CASE("Uniform search rejects relatively nonuniform tiny grids") {
    auto x = std::make_shared<const std::vector<double>>(
        std::vector<double>{0., 1e-20, 1e-16});
    REQUIRE_THROWS(interpolation::UniformGridIntervalSearch{x});
}

TEST_CASE("Uniform search agrees with binary search around knots") {
    for (double step : {0.125, 1e-20, 1e308}) {
        std::vector<double> knots;
        if (step == 1e308) knots = {-step, 0., step};
        else for (int i = 0; i <= 8; ++i) knots.push_back(i * step);
        auto x = std::make_shared<const std::vector<double>>(knots);
        interpolation::UniformGridIntervalSearch uniform(x);
        interpolation::BinarySearchInterval binary(x);
        for (double k : knots) {
            REQUIRE(uniform.find(k) == binary.find(k));
            for (double q : {std::nextafter(k, -std::numeric_limits<double>::infinity()),
                             std::nextafter(k, std::numeric_limits<double>::infinity())})
                REQUIRE(uniform.find(q) == binary.find(q));
        }
    }
}

TEST_CASE("Uniform search uses relative decimal precision tolerance") {
    const double tolerance = std::pow(
        10.0, -std::numeric_limits<double>::digits10);
    for (double step : {std::ldexp(1.0, -900), 1.0, std::ldexp(1.0, 900)}) {
        for (double direction : {-1.0, 1.0}) {
            auto grid = [=](double relative) {
                return std::make_shared<const std::vector<double>>(
                    std::vector<double>{0., step,
                        step + step * (1.0 + direction * relative)});
            };
            REQUIRE_NOTHROW(interpolation::UniformGridIntervalSearch{
                grid(tolerance * 0.5)});
            REQUIRE_THROWS(interpolation::UniformGridIntervalSearch{
                grid(tolerance * 2.0)});
        }
    }
}

TEST_CASE("Uniform search rejects extreme unequal widths") {
    auto x = std::make_shared<const std::vector<double>>(
        std::vector<double>{-1e-308, 0., 1e308});
    REQUIRE_THROWS(interpolation::UniformGridIntervalSearch{x});
}

TEST_CASE("Uniform search rejects nonfinite queries") {
    auto x = std::make_shared<const std::vector<double>>(
        std::vector<double>{0., 1., 2.});
    interpolation::UniformGridIntervalSearch uniform(x);
    REQUIRE_THROWS(uniform.find(std::numeric_limits<double>::infinity()));
    REQUIRE_THROWS(uniform.find(-std::numeric_limits<double>::infinity()));
    REQUIRE_THROWS(uniform.find(std::numeric_limits<double>::quiet_NaN()));
}
