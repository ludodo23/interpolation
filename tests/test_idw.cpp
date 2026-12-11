#include <interpolation.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
using namespace interpolation;
using Catch::Approx;
TEST_CASE("IDW exact nodes and weighted average") {
    using I=IDWInterpolator<double,2>;
    I s({{{0,0}},{{2,0}},{{0,2}}},{1,3,5});
    CHECK(s.eval({{0,0}})==1);
    CHECK(s.eval({{1,1}})==Approx(3));
    CHECK(s.eval({{1,0}})==Approx(25./11));
    CHECK(s.eval({{100,100}})>1);
    CHECK(s.eval({{100,100}})<5);
}
TEST_CASE("IDW metric scales and deterministic nearest neighbor") {
    using I=IDWInterpolator<double,2>;
    I::Options o;o.neighbors=1;
    I s({{{0,0}},{{2,0}}},{1,3},o);
    CHECK(s.eval({{1,0}})==1);
    CHECK(s.eval({{1.1,0}})==3);
    I t({{{2,0}},{{0,1}}},{1,3},o,{{10,1}});
    CHECK(t.eval({{0,0}})==1);
    o.radius=.1;
    I r({{{0,0}}},{7},o);
    CHECK_THROWS(r.eval({{1,0}}));
    CHECK(r.eval({{0,0}})==7);
}
TEST_CASE("IDW rejects invalid geometry and options") {
    using I=IDWInterpolator<double,2>;
    CHECK_THROWS((I({{{0,0}},{{0,0}}},{1,2})));
    CHECK_THROWS((I({{{0,0}}},{1,2})));
    CHECK_THROWS((I({{{0,0}}},{1},I::Options{},{{0,1}})));
    I::Options o;o.power=0;
    CHECK_THROWS((I({{{0,0}}},{1},o)));
    I s({{{0,0}}},{1});
    CHECK_THROWS(s.eval({{0,std::numeric_limits<double>::infinity()}}));
}
TEST_CASE("IDW stable near sample and in four dimensions") {
    using I=IDWInterpolator<double,4>;
    I s({{{0,0,0,0}},{{1,1,1,1}}},{2,4});
    CHECK(s.eval({{1e-200,0,0,0}})==Approx(2));
    CHECK(s.eval({{.5,.5,.5,.5}})==Approx(3));
    auto v=s.eval_batch(std::vector<I::Point>{{{0,0,0,0}},{{1,1,1,1}}});
    REQUIRE(v.size()==2);CHECK(v[0]==2);CHECK(v[1]==4);
}
namespace {
struct Pair {
    double x,y;
    Pair(double a,double b):x(a),y(b){}
    Pair operator*(double s) const {return {x*s,y*s};}
    Pair operator+(const Pair& p) const {return {x+p.x,y+p.y};}
};
}
TEST_CASE("IDW supports nondefault constructible vector values") {
    IDWInterpolator<Pair,1> s({{{0}},{{2}}},{Pair(1,2),Pair(3,4)});
    auto v=s.eval({{1}});
    CHECK(v.x==Approx(2));CHECK(v.y==Approx(3));
}
