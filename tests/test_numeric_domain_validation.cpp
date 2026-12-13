#include <catch2/catch_test_macros.hpp>
#include "interpolation.hpp"

namespace {
using namespace interpolation;
using Samples=std::shared_ptr<const std::vector<double>>;
Samples samples(std::vector<double> v) {
    return std::make_shared<const std::vector<double>>(std::move(v));
}
template<class Search>
void check_search() {
    const double inf=std::numeric_limits<double>::infinity();
    const double nan=std::numeric_limits<double>::quiet_NaN();
    const double m=std::numeric_limits<double>::max();
    for(const auto& v:std::vector<std::vector<double>>{
        {},{0.},{0.,0.},{1.,0.},{nan,1.},{0.,nan},{0.,inf},{-inf,0.},{-m,m}})
        REQUIRE_THROWS(Search(samples(v)));
    Search search(samples({0.,1.,2.}));
    for(double q:{nan,inf,-inf}) REQUIRE_THROWS(search.find(q));
    REQUIRE(search.find(0.)==0);
    REQUIRE(search.find(2.)==1);
}
}
TEST_CASE("All interval searches reject invalid grids and nonfinite queries") {
    check_search<interpolation::BinarySearchInterval>();
    check_search<interpolation::LinearCachedIntervalSearch>();
    check_search<interpolation::UniformGridIntervalSearch>();
}
TEST_CASE("Strict and constant extrapolation remain distinct at both bounds") {
    using namespace interpolation;
    auto x=samples({0.,1.}), y=samples({0.,1.});
    auto d=samples({1.,1.}), dd=samples({0.,0.});
    LinearInterpolator<double> linear(x,y,ExtrapolationMode::Throw);
    CubicHermiteInterpolator<double> cubic(x,y,d,ExtrapolationMode::Throw);
    QuinticHermiteInterpolator<double> quintic(x,y,d,dd,ExtrapolationMode::Throw);
    QuinticHermiteInterpolator<double> clamped(x,y,d,dd,ExtrapolationMode::None);
    for(double q:{-1.,2.}) {
        REQUIRE_THROWS(linear.eval(q));
        REQUIRE_THROWS(cubic.eval(q));
        REQUIRE_THROWS(cubic.derivative(q));
        REQUIRE_THROWS(quintic.eval(q));
        REQUIRE_THROWS(quintic.derivative(q));
        REQUIRE_THROWS(quintic.second_derivative(q));
        REQUIRE(clamped.eval(q)==(q<0.?0.:1.));
        REQUIRE(clamped.derivative(q)==0.);
        REQUIRE(clamped.second_derivative(q)==0.);
    }
    for(double q:{0.,1.}) {
        REQUIRE(quintic.eval(q)==q);
        REQUIRE(quintic.derivative(q)==1.);
    }
}
