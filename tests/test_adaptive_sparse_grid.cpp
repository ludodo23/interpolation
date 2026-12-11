#include <interpolation.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
using namespace interpolation;
using Catch::Approx;
TEST_CASE("Adaptive sparse grid stops on multiaffine functions") {
    using I=AdaptiveSparseGridInterpolator<double,2>;
    auto f=[](const I::Point& p){return (1+p[0])*(2-p[1]);};
    auto s=I::from_function({{0,0}},{{1,1}},f);
    CHECK(s.diagnostics().status==SparseGridStatus::ToleranceReached);
    CHECK(s.diagnostics().evaluations==8);
    CHECK(s.eval({{.3,.4}})==Approx(f({{.3,.4}})));
}
TEST_CASE("Adaptive sparse grid refines dominant dimension") {
    using I=AdaptiveSparseGridInterpolator<double,2>;
    I::Options o;o.tolerance=1e-4;o.max_level=10;
    auto f=[](const I::Point& p){return p[0]*p[0]+p[1];};
    auto s=I::from_function({{0,0}},{{1,1}},f,o);
    CHECK(s.diagnostics().status==SparseGridStatus::ToleranceReached);
    CHECK(s.eval({{.37,.61}})==Approx(f({{.37,.61}})).margin(1e-4));
    for(const auto& n:s.nodes()) CHECK(s.eval(n.point)==Approx(f(n.point)).margin(1e-12));
    core::SparseGrid<2> full({{0,0}},{{1,1}},7);
    CHECK(s.nodes().size()<full.size());
}
TEST_CASE("Adaptive sparse grid reports limits without exceeding budget") {
    using I=AdaptiveSparseGridInterpolator<double,2>;
    auto f=[](const I::Point& p){return p[0]*p[0]+p[1]*p[1];};
    I::Options o;o.tolerance=0;o.max_evaluations=8;
    auto s=I::from_function({{0,0}},{{1,1}},f,o);
    CHECK(s.diagnostics().status==SparseGridStatus::EvaluationBudget);
    CHECK(s.diagnostics().evaluations==8);
    o.max_evaluations=100;o.max_level=1;
    auto t=I::from_function({{0,0}},{{1,1}},f,o);
    CHECK(t.diagnostics().status==SparseGridStatus::LevelLimit);
    CHECK(t.diagnostics().frontier_indicator>0);
    o.max_evaluations=3;
    CHECK_THROWS(I::from_function({{0,0}},{{1,1}},f,o));
}
TEST_CASE("Adaptive sparse grid accepts custom surplus norm") {
    using I=AdaptiveSparseGridInterpolator<double,1>;
    auto s=I::from_function({{0}},{{1}},[](const I::Point& p){return p[0];},
        [](double x){return 2*std::abs(x);});
    CHECK(s.eval({{.2}})==Approx(.2));
}
