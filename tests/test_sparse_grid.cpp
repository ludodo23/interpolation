#include <interpolation.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
using namespace interpolation;
using Catch::Approx;
TEST_CASE("Sparse grid nested node counts and nodal exactness") {
    using I=SparseGridInterpolator<double,2>;
    auto g=std::make_shared<I::Grid>(I::Point{{0,0}},I::Point{{1,1}},3);
    REQUIRE(g->size()==37);
    auto f=[](const I::Point& p){return std::sin(p[0])+p[1]*p[1];};
    auto s=I::from_function(g,f);
    for(const auto& n:g->nodes()) CHECK(s.eval(n.point)==Approx(f(n.point)).margin(1e-12));
    CHECK(g->size()<81);
}
TEST_CASE("Sparse grid reproduces multiaffine fields and extensions") {
    using I=SparseGridInterpolator<double,3>;
    auto g=std::make_shared<I::Grid>(I::Point{{-1,0,2}},I::Point{{2,3,4}},2);
    auto f=[](const I::Point& p){return (1+p[0])*(2-p[1])*(1+p[2]);};
    auto s=I::from_function(g,f,ExtrapolationMode::Linear);
    CHECK(s.eval({{.3,.7,2.4}})==Approx(f({{.3,.7,2.4}})));
    CHECK(s.eval({{3,-1,5}})==Approx(f({{3,-1,5}})));
    auto c=I::from_function(g,f);
    CHECK(c.eval({{3,-1,5}})==Approx(f({{2,0,4}})));
    auto t=I::from_function(g,f,ExtrapolationMode::Throw);
    CHECK_THROWS(t.eval({{3,0,3}}));
}
TEST_CASE("Sparse grid anisotropic budget and convergence") {
    using I=SparseGridInterpolator<double,2>;
    auto a=std::make_shared<I::Grid>(I::Point{{0,0}},I::Point{{1,1}},4,I::Grid::Levels{{1,2}});
    auto b=std::make_shared<I::Grid>(I::Point{{0,0}},I::Point{{1,1}},2);
    auto c=std::make_shared<I::Grid>(I::Point{{0,0}},I::Point{{1,1}},4);
    CHECK(a->size()<c->size());
    for(const auto& n:a->nodes()) CHECK(n.levels[0]+2*n.levels[1]<=4);
    auto f=[](const I::Point& p){return p[0]*p[0]+p[1]*p[1];};
    auto s=I::from_function(b,f),t=I::from_function(c,f);
    I::Point q{{.31,.43}};
    CHECK(std::abs(t.eval(q)-f(q))<std::abs(s.eval(q)-f(q)));
}
TEST_CASE("Sparse grid rejects invalid input") {
    using G=core::SparseGrid<2>;
    CHECK_THROWS((G({{0,0}},{{1,1}},31)));
    CHECK_THROWS((G({{0,0}},{{1,0}},2)));
    CHECK_THROWS((G({{0,0}},{{1,1}},2,{{0,1}})));
    CHECK_THROWS((G({{0,0}},{{1,1}},2,{{1,1}},3)));
    auto g=std::make_shared<G>(G::Point{{0,0}},G::Point{{1,1}},1);
    CHECK_THROWS((SparseGridInterpolator<double,2>(g,{1})));
}
