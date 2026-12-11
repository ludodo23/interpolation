#include <interpolation.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
using namespace interpolation;
using Catch::Approx;

TEST_CASE("Tetrahedral interpolation reproduces affine fields in all six regions") {
    using I=TetrahedralInterpolator<double>;
    I::Axes axes{{{0,1,3},{0,2,5},{0,4,6}}};
    std::vector<double> y;
    for(double x:axes[0]) for(double t:axes[1]) for(double z:axes[2])
        y.push_back(1+2*x-3*t+4*z);
    I i(axes,y,ExtrapolationMode::Polynomial);
    std::array<double,3> t{{.2,.4,.8}};
    do {
        I::Point p{{t[0],2*t[1],4*t[2]}};
        CHECK(i.eval(p)==Approx(1+2*p[0]-3*p[1]+4*p[2]));
        auto g=i.gradient(p);
        CHECK(g[0]==Approx(2));CHECK(g[1]==Approx(-3));CHECK(g[2]==Approx(4));
    } while(std::next_permutation(t.begin(),t.end()));
    CHECK(i.eval({{4,6,7}})==Approx(19));
    I c(axes,y);
    CHECK(c.eval({{4,6,7}})==Approx(16));
    CHECK(c.derivative({{4,1,1}},0)==0);
    I e(axes,y,ExtrapolationMode::Throw);
    CHECK_THROWS(e.eval({{4,1,1}}));
}
TEST_CASE("Rectilinear simplex is continuous on internal and cell faces") {
    using I=TetrahedralInterpolator<double>;
    I::Axes axes{{{0,1,2},{0,1},{0,1}}};
    std::vector<double> y;
    for(double x:axes[0]) for(double t:axes[1]) for(double z:axes[2])
        y.push_back(x*t+2*t*z+3*x*z);
    I i(axes,y);
    CHECK(i.eval({{.4,.4,.7}})==Approx(i.eval({{.4+1e-9,.4,.7}})).margin(1e-8));
    CHECK(i.eval({{1,.4,.7}})==Approx(i.eval({{1-1e-9,.4,.7}})).margin(1e-8));
    CHECK(i.eval({{1,.4,.7}})==Approx(i.eval({{1+1e-9,.4,.7}})).margin(1e-8));
}
TEST_CASE("Explicit triangle mesh handles orientation and shared faces") {
    using I=TriangularMeshInterpolator<double>;
    std::vector<I::Point> v{{{0,0}},{{2,0}},{{0,1}},{{2,1}}};
    std::vector<I::Cell> c{{{0,1,2}},{{3,1,2}}};
    I i(v,c,{1,5,4,8});
    for(I::Point p:std::vector<I::Point>{{{.2,.2}},{{1,.5}},{{1.8,.8}}}) {
        CHECK(i.eval(p)==Approx(1+2*p[0]+3*p[1]));
        auto g=i.gradient(p);CHECK(g[0]==Approx(2));CHECK(g[1]==Approx(3));
    }
    CHECK_THROWS(i.eval({{3,2}}));
    I e(v,c,{1,5,4,8},ExtrapolationMode::Linear);
    CHECK(e.eval({{3,2}})==Approx(13));
    CHECK_THROWS((I(v,{{{0,1,1}}},{1,5,4,8})));
    CHECK_THROWS((I(v,{{{0,1,9}}},{1,5,4,8})));
    CHECK_THROWS((I(v,c,{1,5,4,8},ExtrapolationMode::None)));
    CHECK_THROWS(i.eval({{0,std::numeric_limits<double>::quiet_NaN()}}));
}
TEST_CASE("Barycentric map supports tetrahedra and rejects degeneracy") {
    using M=core::BarycentricMap<3>;
    M::Vertices v{{{{0,0,0}},{{2,0,0}},{{0,3,0}},{{0,0,4}}}};
    M m(v);
    auto w=m.coordinates({{.5,.75,1}});
    for(double q:w) CHECK(q==Approx(.25));
    v[3]={{1,1,0}};
    CHECK_THROWS((M(v)));
}
