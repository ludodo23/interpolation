#include <thread>
#include <atomic>
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <vector>
#include <memory>
#include <cmath>
#include <cstddef>

#include "interpolation.hpp"

TEST_CASE("Cubic Hermite interpolation", "[hermite]")
{
    auto x = std::make_shared<const std::vector<double>>(
        std::vector<double>{0.0, 1.0, 2.0});
    auto y = std::make_shared<const std::vector<double>>(
        std::vector<double>{0.0, 1.0, 0.0});
    auto dy = std::make_shared<const std::vector<double>>(
        std::vector<double>{1.0, 0.0, -1.0});

    interpolation::CubicHermiteInterpolator<double> h(x, y, dy);

    REQUIRE(h.eval(0.0) == Catch::Approx(0.0));
    REQUIRE(h.eval(1.0) == Catch::Approx(1.0));
    REQUIRE(h.eval(2.0) == Catch::Approx(0.0));
}

namespace {

template <typename Hermite>
void check_hermite_extrapolation(const Hermite& constant, const Hermite& polynomial)
{
    // Both interpolators reproduce f(x) = x^3 + x^2 + 2x + 3 on [0, 3].
    for (double x : {-0.5, 3.5}) {
        CAPTURE(x);
        const double endpoint = x < 0.0 ? 0.0 : 3.0;
        CHECK(constant.eval(x) == constant.eval(endpoint));
        CHECK(constant.derivative(x) == 0.0);
        CHECK(constant.second_derivative(x) == 0.0);

        CHECK(polynomial.eval(x) == Catch::Approx(x*x*x + x*x + 2*x + 3));
        CHECK(polynomial.derivative(x) == Catch::Approx(3*x*x + 2*x + 2));
        CHECK(polynomial.second_derivative(x) == Catch::Approx(6*x + 2));
    }

    for (double x : {0.0, 1.5, 3.0}) {
        CAPTURE(x);
        CHECK(constant.eval(x) == Catch::Approx(x*x*x + x*x + 2*x + 3));
        CHECK(constant.derivative(x) == Catch::Approx(3*x*x + 2*x + 2));
        CHECK(constant.second_derivative(x) == Catch::Approx(6*x + 2));
    }
}

} // namespace

TEST_CASE("Hermite derivatives with constant extrapolation", "[hermite][extrapolation]")
{
    using interpolation::ExtrapolationMode;
    using Samples = const std::vector<double>;
    const auto x = std::make_shared<Samples>(Samples{0.0, 1.0, 3.0});
    const auto y = std::make_shared<Samples>(Samples{3.0, 7.0, 45.0});
    const auto dy = std::make_shared<Samples>(Samples{2.0, 7.0, 35.0});

    SECTION("Cubic Hermite") {
        using Hermite = interpolation::CubicHermiteInterpolator<double>;
        check_hermite_extrapolation(Hermite(x, y, dy),
                                    Hermite(x, y, dy, ExtrapolationMode::Polynomial));
    }

    SECTION("Quintic Hermite") {
        using Hermite = interpolation::QuinticHermiteInterpolator<double>;
        const auto d2y = std::make_shared<Samples>(Samples{2.0, 8.0, 20.0});
        check_hermite_extrapolation(Hermite(x, y, dy, d2y),
                                    Hermite(x, y, dy, d2y, ExtrapolationMode::Polynomial));
    }
}

namespace {

using Cubic = interpolation::CubicHermiteInterpolator<double>;
using Quintic = interpolation::QuinticHermiteInterpolator<double>;
using interpolation::ExtrapolationMode;

struct HermiteSample {
    double value;
    double slope;
    double curvature;
};

HermiteSample cubic_reference(double x)
{
    // x³ + x² + 2x + 3
    return {((x + 1.0) * x + 2.0) * x + 3.0,
            (3.0 * x + 2.0) * x + 2.0, 6.0 * x + 2.0};
}

HermiteSample quintic_reference(double x)
{
    // Add both a fourth- and a fifth-degree term to the cubic reference.
    const auto cubic = cubic_reference(x);
    const double x2 = x * x;
    return {cubic.value + x2 * x2 * (2.0 - x),
            cubic.slope + x2 * x * (8.0 - 5.0 * x),
            cubic.curvature + x2 * (24.0 - 20.0 * x)};
}

struct HermiteData {
    std::shared_ptr<const std::vector<double>> x;
    std::shared_ptr<const std::vector<double>> y;
    std::shared_ptr<const std::vector<double>> dy;
    std::shared_ptr<const std::vector<double>> d2y;

    template <typename Reference>
    HermiteData(const std::vector<double>& knots, Reference reference)
        : x(std::make_shared<const std::vector<double>>(knots))
    {
        auto values = std::make_shared<std::vector<double>>();
        auto slopes = std::make_shared<std::vector<double>>();
        auto curvatures = std::make_shared<std::vector<double>>();
        for (double knot : knots) {
            const auto sample = reference(knot);
            values->push_back(sample.value);
            slopes->push_back(sample.slope);
            curvatures->push_back(sample.curvature);
        }
        y = values;
        dy = slopes;
        d2y = curvatures;
    }
};

template <typename Hermite>
void check_hermite_sample(const Hermite& spline, double x, HermiteSample expected)
{
    CAPTURE(x);
    constexpr double tolerance = 1e-10;
    CHECK(spline.eval(x) == Catch::Approx(expected.value).margin(tolerance));
    CHECK(spline.derivative(x) == Catch::Approx(expected.slope).margin(tolerance));
    CHECK(spline.second_derivative(x) == Catch::Approx(expected.curvature).margin(tolerance));
}

template <typename Hermite, typename Reference>
void check_hermite_segments(const Hermite& spline, Reference reference)
{
    const auto& knots = spline.xdata();
    for (std::size_t i = 1; i < knots.size(); ++i) {
        CAPTURE(i);
        const double left = knots[i - 1];
        const double width = knots[i] - left;
        for (double fraction : {0.25, 0.5, 0.75}) {
            const double x = left + fraction * width;
            check_hermite_sample(spline, x, reference(x));
        }
    }
}

template <typename Hermite, typename Reference>
void check_hermite_endpoints(const Hermite& constant, const Hermite& polynomial,
                             Reference reference)
{
    const auto& knots = constant.xdata();
    for (bool left : {true, false}) {
        const double endpoint = left ? knots.front() : knots.back();
        const double neighbor = left ? knots[1] : knots[knots.size() - 2];
        CAPTURE(endpoint);

        for (double x : {endpoint, std::nextafter(endpoint, neighbor)}) {
            check_hermite_sample(constant, x, reference(x));
            check_hermite_sample(polynomial, x, reference(x));
        }

        const double beyond = endpoint + (endpoint - neighbor) / 8.0;
        for (double x : {std::nextafter(endpoint, beyond), beyond}) {
            CAPTURE(x);
            CHECK(constant.eval(x) == reference(endpoint).value);
            CHECK(constant.derivative(x) == 0.0);
            CHECK(constant.second_derivative(x) == 0.0);
            check_hermite_sample(polynomial, x, reference(x));
        }
    }
}

} // namespace

TEST_CASE("Hermite derivatives reproduce analytic polynomials on each segment",
          "[hermite][derivatives]")
{
    const std::vector<double> knots{-1.5, -0.5, 0.0, 2.5};
    SECTION("Cubic Hermite") {
        const HermiteData data(knots, cubic_reference);
        check_hermite_segments(Cubic(data.x, data.y, data.dy), cubic_reference);
    }
    SECTION("Quintic Hermite") {
        const HermiteData data(knots, quintic_reference);
        check_hermite_segments(Quintic(data.x, data.y, data.dy, data.d2y), quintic_reference);
    }
}

TEST_CASE("Hermite continuity at an interior knot", "[hermite][continuity]")
{
    // Isolate both segments to evaluate their one-sided limits exactly at x=0.
    // The full spline then exercises interval selection around the same join.
    constexpr double step = 1.0 / 1024.0;

    SECTION("Cubic Hermite is C1, with a possible jump in curvature") {
        const auto right = [](double x) {
            auto sample = cubic_reference(x);
            sample.value += 2.0 * x * x;
            sample.slope += 4.0 * x;
            sample.curvature += 4.0;
            return sample;
        };
        const HermiteData left_data({-2.0, 0.0}, cubic_reference);
        const HermiteData right_data({0.0, 3.0}, right);
        const HermiteData joined({-2.0, 0.0, 3.0}, [right](double x) {
            return x < 0.0 ? cubic_reference(x) : right(x);
        });
        const Cubic left_segment(left_data.x, left_data.y, left_data.dy);
        const Cubic right_segment(right_data.x, right_data.y, right_data.dy);
        const Cubic spline(joined.x, joined.y, joined.dy);

        check_hermite_sample(left_segment, 0.0, {3.0, 2.0, 2.0});
        check_hermite_sample(right_segment, 0.0, {3.0, 2.0, 6.0});
        check_hermite_sample(spline, -step, cubic_reference(-step));
        check_hermite_sample(spline, 0.0, {3.0, 2.0, 6.0}); // Right segment at the knot.
        check_hermite_sample(spline, step, right(step));
    }

    SECTION("Quintic Hermite is C2") {
        const auto right = [](double x) {
            auto sample = quintic_reference(x);
            const double x2 = x * x;
            sample.value += 4.0 * x2 * x;
            sample.slope += 12.0 * x2;
            sample.curvature += 24.0 * x;
            return sample;
        };
        const HermiteData left_data({-2.0, 0.0}, quintic_reference);
        const HermiteData right_data({0.0, 3.0}, right);
        const HermiteData joined({-2.0, 0.0, 3.0}, [right](double x) {
            return x < 0.0 ? quintic_reference(x) : right(x);
        });
        const Quintic left_segment(left_data.x, left_data.y, left_data.dy, left_data.d2y);
        const Quintic right_segment(right_data.x, right_data.y, right_data.dy, right_data.d2y);
        const Quintic spline(joined.x, joined.y, joined.dy, joined.d2y);

        const HermiteSample limit{3.0, 2.0, 2.0};
        check_hermite_sample(left_segment, 0.0, limit);
        check_hermite_sample(right_segment, 0.0, limit);
        check_hermite_sample(spline, -step, quintic_reference(-step));
        check_hermite_sample(spline, 0.0, limit);
        check_hermite_sample(spline, step, right(step));
    }
}

TEST_CASE("Hermite derivatives at and immediately around the endpoints",
          "[hermite][endpoints]")
{
    const std::vector<std::vector<double>> grids{{-1.5, 2.5}, {-1.5, -0.5, 0.0, 2.5}};
    SECTION("Cubic Hermite") {
        for (const auto& knots : grids) {
            CAPTURE(knots.size());
            const HermiteData data(knots, cubic_reference);
            check_hermite_endpoints(Cubic(data.x, data.y, data.dy),
                Cubic(data.x, data.y, data.dy, ExtrapolationMode::Polynomial), cubic_reference);
        }
    }
    SECTION("Quintic Hermite") {
        for (const auto& knots : grids) {
            CAPTURE(knots.size());
            const HermiteData data(knots, quintic_reference);
            check_hermite_endpoints(Quintic(data.x, data.y, data.dy, data.d2y),
                Quintic(data.x, data.y, data.dy, data.d2y, ExtrapolationMode::Polynomial),
                quintic_reference);
        }
    }
}

TEST_CASE("Cubic Hermite canon ball interpolation", "[hermite]")
{
    // # reference case build with scipy :
    // import numpy as np
    // from scipy.interpolate import CubicHermiteSpline

    // # Paramètres
    // g = 9.81
    // v0 = 50.0
    // theta = np.deg2rad(30)

    // # Temps de vol
    // t_flight = 2 * v0 * np.sin(theta) / g

    // # 50 points (référence)
    // t = np.linspace(0, t_flight, 50)

    // # Trajectoire exacte
    // x_ref = v0 * np.cos(theta) * t
    // y_ref = v0 * np.sin(theta) * t - 0.5 * g * t**2
    // dy_dx_ref = (v0 * np.sin(theta) - g * t) / (v0 * np.cos(theta))

    // # Sous-échantillonnage (1 point sur 2)
    // x = x_ref[::2]
    // y = y_ref[::2]
    // dy_dx = dy_dx_ref[::2]

    // # Spline Hermite
    // spline = CubicHermiteSpline(x, y, dy_dx)

    // # Reconstruction
    // y_res = spline(x_ref)

    // # Erreur
    // err = y_res - y_ref

    // # --- PRINT FORMAT C++ ---

    // def print_array(name, arr):
    //     print(f"std::vector<double> {name} = {{")
    //     for v in arr:
    //         print(f"    {v:.10f},")
    //     print("};\n")

    // # Sous-échantillonné
    // print_array("x", x)
    // print_array("y", y)
    // print_array("dy_dx", dy_dx)

    // # Référence
    // print_array("x_ref", x_ref)
    // print_array("y_ref", y_ref)
    // print_array("dy_dx_ref", dy_dx_ref)

    // # Résultat interpolation
    // print_array("y_res", y_res)

    // # Erreur
    // print_array("err", err)

    // # Bonus console
    // print("Max abs error:", np.max(np.abs(err)))
    // print("RMS error:", np.sqrt(np.mean(err**2)))

    std::vector<double> x = {
        0.0000000000,
        9.0081487423,
        18.0162974845,
        27.0244462268,
        36.0325949691,
        45.0407437114,
        54.0488924536,
        63.0570411959,
        72.0651899382,
        81.0733386804,
        90.0814874227,
        99.0896361650,
        108.0977849073,
        117.1059336495,
        126.1140823918,
        135.1222311341,
        144.1303798763,
        153.1385286186,
        162.1466773609,
        171.1548261031,
        180.1629748454,
        189.1711235877,
        198.1792723300,
        207.1874210722,
        216.1955698145,
    };

    std::vector<double> y = {
        0.0000000000,
        4.9885772196,
        9.5525946758,
        13.6920523686,
        17.4069502981,
        20.6972884642,
        23.5630668669,
        26.0042855063,
        28.0209443822,
        29.6130434949,
        30.7805828441,
        31.5235624300,
        31.8419822526,
        31.7358423117,
        31.2051426075,
        30.2498831399,
        28.8700639090,
        27.0656849147,
        24.8367461570,
        22.1832476359,
        19.1051893515,
        15.6025713038,
        11.6753934926,
        7.3236559181,
        2.5473585802,
    };

    std::vector<double> dy_dx = {

        0.5773502692,
        0.5302196350,
        0.4830890008,
        0.4359583665,
        0.3888277323,
        0.3416970981,
        0.2945664639,
        0.2474358297,
        0.2003051954,
        0.1531745612,
        0.1060439270,
        0.0589132928,
        0.0117826586,
        -0.0353479757,
        -0.0824786099,
        -0.1296092441,
        -0.1767398783,
        -0.2238705125,
        -0.2710011468,
        -0.3181317810,
        -0.3652624152,
        -0.4123930494,
        -0.4595236836,
        -0.5066543179,
        -0.5537849521,
    };

    std::vector<double> x_ref = {
        0.0000000000,
        4.5040743711,
        9.0081487423,
        13.5122231134,
        18.0162974845,
        22.5203718557,
        27.0244462268,
        31.5285205979,
        36.0325949691,
        40.5366693402,
        45.0407437114,
        49.5448180825,
        54.0488924536,
        58.5529668248,
        63.0570411959,
        67.5611155670,
        72.0651899382,
        76.5692643093,
        81.0733386804,
        85.5774130516,
        90.0814874227,
        94.5855617938,
        99.0896361650,
        103.5937105361,
        108.0977849073,
        112.6018592784,
        117.1059336495,
        121.6100080207,
        126.1140823918,
        130.6181567629,
        135.1222311341,
        139.6263055052,
        144.1303798763,
        148.6344542475,
        153.1385286186,
        157.6426029897,
        162.1466773609,
        166.6507517320,
        171.1548261031,
        175.6589004743,
        180.1629748454,
        184.6670492166,
        189.1711235877,
        193.6751979588,
        198.1792723300,
        202.6833467011,
        207.1874210722,
        211.6914954434,
        216.1955698145,
        220.6996441856,
    };

    std::vector<double> y_ref = {
        0.0000000000,
        2.5473585802,
        4.9885772196,
        7.3236559181,
        9.5525946758,
        11.6753934926,
        13.6920523686,
        15.6025713038,
        17.4069502981,
        19.1051893515,
        20.6972884642,
        22.1832476359,
        23.5630668669,
        24.8367461570,
        26.0042855063,
        27.0656849147,
        28.0209443822,
        28.8700639090,
        29.6130434949,
        30.2498831399,
        30.7805828441,
        31.2051426075,
        31.5235624300,
        31.7358423117,
        31.8419822526,
        31.8419822526,
        31.7358423117,
        31.5235624300,
        31.2051426075,
        30.7805828441,
        30.2498831399,
        29.6130434949,
        28.8700639090,
        28.0209443822,
        27.0656849147,
        26.0042855063,
        24.8367461570,
        23.5630668669,
        22.1832476359,
        20.6972884642,
        19.1051893515,
        17.4069502981,
        15.6025713038,
        13.6920523686,
        11.6753934926,
        9.5525946758,
        7.3236559181,
        4.9885772196,
        2.5473585802,
        -0.0000000000,
    };

    std::vector<double> dy_dx_ref = {
        0.5773502692,
        0.5537849521,
        0.5302196350,
        0.5066543179,
        0.4830890008,
        0.4595236836,
        0.4359583665,
        0.4123930494,
        0.3888277323,
        0.3652624152,
        0.3416970981,
        0.3181317810,
        0.2945664639,
        0.2710011468,
        0.2474358297,
        0.2238705125,
        0.2003051954,
        0.1767398783,
        0.1531745612,
        0.1296092441,
        0.1060439270,
        0.0824786099,
        0.0589132928,
        0.0353479757,
        0.0117826586,
        -0.0117826586,
        -0.0353479757,
        -0.0589132928,
        -0.0824786099,
        -0.1060439270,
        -0.1296092441,
        -0.1531745612,
        -0.1767398783,
        -0.2003051954,
        -0.2238705125,
        -0.2474358297,
        -0.2710011468,
        -0.2945664639,
        -0.3181317810,
        -0.3416970981,
        -0.3652624152,
        -0.3888277323,
        -0.4123930494,
        -0.4359583665,
        -0.4595236836,
        -0.4830890008,
        -0.5066543179,
        -0.5302196350,
        -0.5537849521,
        -0.5773502692,
    };

    std::vector<double> y_res = {
        0.0000000000,
        2.5473585802,
        4.9885772196,
        7.3236559181,
        9.5525946758,
        11.6753934926,
        13.6920523686,
        15.6025713038,
        17.4069502981,
        19.1051893515,
        20.6972884642,
        22.1832476359,
        23.5630668669,
        24.8367461570,
        26.0042855063,
        27.0656849147,
        28.0209443822,
        28.8700639090,
        29.6130434949,
        30.2498831399,
        30.7805828441,
        31.2051426075,
        31.5235624300,
        31.7358423117,
        31.8419822526,
        31.8419822526,
        31.7358423117,
        31.5235624300,
        31.2051426075,
        30.7805828441,
        30.2498831399,
        29.6130434949,
        28.8700639090,
        28.0209443822,
        27.0656849147,
        26.0042855063,
        24.8367461570,
        23.5630668669,
        22.1832476359,
        20.6972884642,
        19.1051893515,
        17.4069502981,
        15.6025713038,
        13.6920523686,
        11.6753934926,
        9.5525946758,
        7.3236559181,
        4.9885772196,
        2.5473585802,
        -0.0000000000,
    };
    auto x_ = std::make_shared<const std::vector<double>>(x);
    auto y_ = std::make_shared<const std::vector<double>>(y);
    auto dy_ = std::make_shared<const std::vector<double>>(dy_dx);

    interpolation::CubicHermiteInterpolator<double> h(x_, y_, dy_, interpolation::ExtrapolationMode::Polynomial);

    // The rounded fixture can leave a small residual at the final zero crossing.
    constexpr double absolute_tolerance = 1e-9;
    for (size_t i(0); i < x_ref.size(); ++i)
    {
        CAPTURE(i);
        const double actual = h.eval(x_ref.at(i));
        REQUIRE(actual == Catch::Approx(y_ref.at(i)).margin(absolute_tolerance));
        REQUIRE(actual == Catch::Approx(y_res.at(i)).margin(absolute_tolerance)); // Scipy
    }
}

TEST_CASE("Interval searches reject non-finite inputs", "[interval][validation]") {
    using namespace interpolation;
    using Samples = const std::vector<double>;
    const double inf = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    auto x = std::make_shared<Samples>(Samples{0., 1., 2.});
    UniformGridIntervalSearch uniform(x);
    BinarySearchInterval binary(x);
    LinearCachedIntervalSearch cached(x);
    for (double q : {inf, -inf, nan}) {
        CHECK_THROWS(uniform.find(q));
        CHECK_THROWS(binary.find(q));
        CHECK_THROWS(cached.find(q));
    }
    CHECK_THROWS(BinarySearchInterval(std::make_shared<Samples>(Samples{0., inf})));
    CHECK_THROWS(BinarySearchInterval(std::make_shared<Samples>(Samples{nan, 1.})));
}

TEST_CASE("Strict interpolation rejects out-of-domain queries", "[hermite][extrapolation]") {
    using namespace interpolation;
    auto x = std::make_shared<const std::vector<double>>(std::vector<double>{0., 1.});
    auto y = std::make_shared<const std::vector<double>>(std::vector<double>{0., 1.});
    auto dy = std::make_shared<const std::vector<double>>(std::vector<double>{1., 1.});
    CubicHermiteInterpolator<double> h(x, y, dy, ExtrapolationMode::Throw);
    LinearInterpolator<double> l(x, y, ExtrapolationMode::Throw);
    CHECK(h.eval(0.) == 0.);
    CHECK(h.eval(1.) == 1.);
    CHECK_THROWS(h.eval(-0.1));
    CHECK_THROWS(h.derivative(1.1));
    CHECK_THROWS(h.second_derivative(-0.1));
    CHECK_THROWS(l.eval(1.1));
}

TEST_CASE("Cached interval search agrees with binary search for nonmonotonic queries", "[interval][regression]") {
    auto x = std::make_shared<const std::vector<double>>(std::vector<double>{0., 1., 3., 7., 8.});
    interpolation::LinearCachedIntervalSearch cached(x);
    interpolation::BinarySearchInterval binary(x);
    for (double q : {8., 0., 3., 7.5, 1., -1., 2., 9., 4.}) {
        CHECK(cached.find(q) == binary.find(q));
    }
}

TEST_CASE("Shared cached search is correct under concurrent queries", "[interval][thread]") {
    auto x = std::make_shared<const std::vector<double>>(std::vector<double>{0.,1.,3.,7.,8.});
    interpolation::LinearCachedIntervalSearch cached(x);
    interpolation::BinarySearchInterval binary(x);
    std::atomic<bool> ok{true};
    std::vector<std::thread> workers;
    const double queries[] = {-1.,0.,1.,2.,3.,4.,7.,8.,9.};
    for (unsigned j=0;j<8;++j) workers.emplace_back([&,j] {
        for (unsigned i=0;i<20000;++i) {
            double q=queries[(i+j)%9];
            if (cached.find(q)!=binary.find(q)) ok.store(false);
        }
    });
    for (auto& worker:workers) worker.join();
    CHECK(ok.load());
    auto copy=cached;
    CHECK(copy.find(4.)==binary.find(4.));
    copy=cached;
    CHECK(copy.find(8.)==binary.find(8.));
}


namespace {
template<class H,class Reference>
void check_hermite_linear_and_throw(const H& linear,const H& strict,Reference reference) {
    for(double edge:{linear.xdata().front(),linear.xdata().back()}) {
        const auto expected=reference(edge);
        check_hermite_sample(linear,edge,expected);
        check_hermite_sample(strict,edge,expected);
        for(double distance:{.125,.5}) {
            const double q=edge+(edge==linear.xdata().front()?-distance:distance);
            check_hermite_sample(linear,q,{expected.value+(q-edge)*expected.slope,expected.slope,0.});
            CHECK_THROWS_AS(strict.eval(q),std::runtime_error);
            CHECK_THROWS_AS(strict.derivative(q),std::runtime_error);
            CHECK_THROWS_AS(strict.second_derivative(q),std::runtime_error);
        }
    }
}
}
TEST_CASE("Hermite tangent extension and strict rejection at both boundaries",
          "[hermite][extrapolation][regression]") {
    const std::vector<double> knots{-1.5,-.5,0.,2.5};
    const HermiteData c(knots,cubic_reference),q(knots,quintic_reference);
    check_hermite_linear_and_throw(
        Cubic(c.x,c.y,c.dy,ExtrapolationMode::Linear),
        Cubic(c.x,c.y,c.dy,ExtrapolationMode::Throw),cubic_reference);
    check_hermite_linear_and_throw(
        Quintic(q.x,q.y,q.dy,q.d2y,ExtrapolationMode::Linear),
        Quintic(q.x,q.y,q.dy,q.d2y,ExtrapolationMode::Throw),quintic_reference);
}
