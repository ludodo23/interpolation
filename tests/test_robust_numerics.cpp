#include <catch2/catch_test_macros.hpp>
#include "interpolation.hpp"

TEST_CASE("Shared numerical primitives handle extreme finite coordinates") {
    using namespace interpolation::core;
    const double m=std::numeric_limits<double>::max();
    const double tiny=std::numeric_limits<double>::min();
    REQUIRE(normalized_difference(m,-m,m)==2.);
    REQUIRE(normalized_difference(-m,m,m)==-2.);
    REQUIRE(normalized_difference(tiny,0.,tiny)==1.);
    REQUIRE(std::isinf(normalized_difference(m,-m,tiny)));
    REQUIRE(mean_width(m,m)==m);
    REQUIRE(mean_width(tiny,tiny)==tiny);
    REQUIRE(divided_difference(-m,m,-m,m)==1.);
    REQUIRE(scaled_difference(m,m,8.)==0.);
    REQUIRE(scaled_difference(-m,m,0.25)==m*0.5);
    const std::vector<double> weights{1.,1.};
    REQUIRE(normalized_weighted_sum<double>(weights,2.,
        [=](size_t){return m;})==m);
}
TEST_CASE("Linear extrapolation normalizes overflowing coordinate differences") {
    const double m=std::numeric_limits<double>::max();
    auto x=std::make_shared<const std::vector<double>>(std::vector<double>{-m,0.});
    auto y=std::make_shared<const std::vector<double>>(std::vector<double>{0.,1.});
    interpolation::LinearInterpolator<double> interp(x,y,interpolation::ExtrapolationMode::Polynomial);
    REQUIRE(interp.eval(m)==2.);
}

TEST_CASE("Scalar differences preserve representable results") {
    using namespace interpolation::core;
    const double m=std::numeric_limits<double>::max();
    const double next=std::nextafter(1.,2.);
    REQUIRE(divided_difference(-m,m,0.,4.)==m*0.5);
    REQUIRE(divided_difference(m,-m,0.,4.)==-m*0.5);
    REQUIRE(scaled_difference(1.,next,0.3)==(next-1.)*0.3);
    REQUIRE(divided_difference(0.,m,-m,m)==0.5);
}

static_assert(interpolation::lerp(2.,2.,4.)==2.,"constexpr constant extrapolation");
static_assert(interpolation::lerp(1.,3.,0.5)==2.,"constexpr affine interpolation");

TEST_CASE("Scalar affine interpolation preserves extreme constants and endpoints") {
    const double m=std::numeric_limits<double>::max();
    for(double t:{-2.,0.,0.5,1.,2.}) {
        REQUIRE(interpolation::lerp(m,m,t)==m);
        REQUIRE(interpolation::lerp(-m,-m,t)==-m);
    }
    REQUIRE(interpolation::lerp(-m,m,0.5)==0.);
    REQUIRE(interpolation::lerp(-m,m,0.)==-m);
    REQUIRE(interpolation::lerp(-m,m,1.)==m);
    const double tiny=std::numeric_limits<double>::denorm_min();
    REQUIRE(interpolation::lerp(tiny,tiny,0.5)==tiny);
}
