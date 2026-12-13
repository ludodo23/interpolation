#include <catch2/catch_test_macros.hpp>
#include "interpolation.hpp"

TEST_CASE("Adaptive sparse grid continues past a saturated dominant block") {
    using I = interpolation::AdaptiveSparseGridInterpolator<double,2>;
    I::Options options;
    options.initial_level=1;
    options.max_level=2;
    options.tolerance=0.;
    options.max_evaluations=100;
    size_t calls=0;
    auto f=[&](const I::Point& p) {
        ++calls;
        return p[0]*p[0]*p[0]*p[0]+p[1]*p[1]/128.;
    };
    const auto interp=I::from_function({{0.,0.}},{{1.,1.}},f,options);
    REQUIRE(interp.diagnostics().status==interpolation::SparseGridStatus::LevelLimit);
    REQUIRE(interp.diagnostics().evaluations==17);
    REQUIRE(calls==17);
    REQUIRE(interp.diagnostics().frontier_indicator>0.);
    REQUIRE(interp.eval({{0.,0.25}})==0.25*0.25/128.);
}

TEST_CASE("Adaptive sparse grid indicator does not guarantee global accuracy") {
    using I = interpolation::AdaptiveSparseGridInterpolator<double,1>;
    I::Options options;
    options.initial_level=1;
    options.max_level=4;
    options.tolerance=0.;
    // Vanishes exactly at every initial node, but not between them.
    auto f=[](const I::Point& p) {
        const double x=p[0];
        return x*(x-0.5)*(x-1.);
    };
    const auto interp=I::from_function({{0.}},{{1.}},f,options);
    REQUIRE(interp.diagnostics().status==interpolation::SparseGridStatus::ToleranceReached);
    REQUIRE(interp.diagnostics().frontier_indicator==0.);
    REQUIRE(interp.diagnostics().evaluations==3);
    REQUIRE(interp.eval({{0.25}})==0.);
    REQUIRE(f({{0.25}})!=0.);
}

TEST_CASE("Adaptive sparse grid preserves evaluation budget termination") {
    using I = interpolation::AdaptiveSparseGridInterpolator<double,2>;
    I::Options options;
    options.initial_level=1;
    options.max_level=2;
    options.tolerance=0.;
    options.max_evaluations=8;
    const auto interp=I::from_function({{0.,0.}},{{1.,1.}},
        [](const I::Point& p){return p[0]*p[0]+p[1]*p[1];},options);
    REQUIRE(interp.diagnostics().status==interpolation::SparseGridStatus::EvaluationBudget);
    REQUIRE(interp.diagnostics().evaluations==8);
    REQUIRE(interp.diagnostics().frontier_indicator>0.);
}
