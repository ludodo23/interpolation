#include <catch2/catch_test_macros.hpp>
#include "interpolation.hpp"

namespace {
struct Pair {
    double x, y;
    Pair operator*(double w) const { return {x*w, y*w}; }
    Pair operator+(const Pair& b) const { return {x+b.x, y+b.y}; }
};
}

TEST_CASE("IDW normalizes weights before accumulating large samples") {
    using IDW = interpolation::IDWInterpolator<double, 1>;
    const std::vector<IDW::Point> points{{{-1.}}, {{1.}}};
    for (double value : {1e308, -1e308}) {
        IDW interp(points, {value, value});
        REQUIRE(std::isfinite(interp.eval({{0.}})));
        REQUIRE(interp.eval({{0.}}) == value);
        REQUIRE(interp.eval({{-1.}}) == value);
    }
    IDW opposite(points, {1e308, -1e308});
    REQUIRE(opposite.eval({{0.}}) == 0.);
}

TEST_CASE("IDW normalized weights preserve ordinary unequal-distance results") {
    using IDW = interpolation::IDWInterpolator<double, 1>;
    const std::vector<IDW::Point> points{{{0.}}, {{3.}}};
    IDW interp(points, {10., 20.});
    REQUIRE(std::abs(interp.eval({{1.}}) - 12.) < 1e-12);
    IDW::Options options;
    options.neighbors = 1;
    IDW nearest(points, {10., 20.}, options);
    REQUIRE(nearest.eval({{1.}}) == 10.);
}

TEST_CASE("IDW supports large generic vector samples") {
    using IDW = interpolation::IDWInterpolator<Pair, 1>;
    const std::vector<IDW::Point> points{{{-1.}}, {{1.}}};
    IDW interp(points, {{1e308, -1e308}, {1e308, -1e308}});
    const auto value = interp.eval({{0.}});
    REQUIRE(value.x == 1e308);
    REQUIRE(value.y == -1e308);
}
