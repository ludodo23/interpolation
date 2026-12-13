#include <catch2/catch_test_macros.hpp>
#include "interpolation.hpp"

TEST_CASE("Uniform search rejects relatively nonuniform tiny grids") {
    auto x = std::make_shared<const std::vector<double>>(
        std::vector<double>{0., 1e-20, 1e-16});
    REQUIRE_THROWS(interpolation::UniformGridIntervalSearch{x});
}

TEST_CASE("Uniform search agrees with binary search around knots") {
    for (double step : {0.1, 1e-20, 1e308}) {
        std::vector<double> knots;
        if (step == 1e308) knots = {-step, 0., step};
        else for (int i = 0; i <= 10; ++i) knots.push_back(i * step);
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
