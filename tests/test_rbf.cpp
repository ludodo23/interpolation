#include <interpolation.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
using namespace interpolation;
using Catch::Approx;
TEST_CASE("RBF coefficient evaluation without Eigen") {
    using I=RBFInterpolator<double,1>;
    auto c=std::make_shared<I::Cloud>(std::vector<I::Point>{{{0}},{{1}}});
    I s(c,{2.,3.},{});
    CHECK(s.eval({{0}})==Approx(2+3*std::exp(-1.)));
    CHECK(s.eval({{.5}})==Approx(5*std::exp(-.25)));
    CHECK(core::rbf_value(RBFKernel::ThinPlateSpline,0,1,3)==0);
    CHECK(core::rbf_value(RBFKernel::WendlandC2,1,1,3)==0);
    CHECK_THROWS((I(c,{1.},{})));
}
#if defined(INTERPOLATION_WITH_EIGEN) && INTERPOLATION_WITH_EIGEN
TEST_CASE("RBF exact interpolation across kernel families") {
    using I=RBFInterpolator<double,2>;
    std::vector<I::Point> p{{{0,0}},{{1,0}},{{0,1}},{{1,1}},{{.4,.6}},{{.8,.3}}};
    std::vector<double> y{1,2,4,0,3,-1};
    for(auto k:{RBFKernel::Gaussian,RBFKernel::Multiquadric,
        RBFKernel::InverseMultiquadric,RBFKernel::ThinPlateSpline,
        RBFKernel::Polyharmonic,RBFKernel::WendlandC2}) {
        I::Options o;o.kernel=k;
        auto s=I::fit(p,y,o);
        for(size_t i=0;i<p.size();++i) CHECK(s.eval(p[i])==Approx(y[i]).margin(1e-9));
    }
}
TEST_CASE("RBF affine reproduction and regularization") {
    using I=RBFInterpolator<double,2>;
    std::vector<I::Point> p{{{0,0}},{{2,0}},{{0,3}},{{1,1}}};
    std::vector<double> y;for(auto q:p)y.push_back(1+2*q[0]-3*q[1]);
    I::Options o;o.kernel=RBFKernel::ThinPlateSpline;o.regularization=.1;
    auto s=I::fit(p,y,o,{{2,3}});
    CHECK(s.eval({{.3,.4}})==Approx(.4).margin(1e-10));
    CHECK(s.eval({{3,4}})==Approx(-5));
    CHECK_THROWS(I::fit(std::vector<I::Point>{{{0,0}},{{1,0}},{{2,0}}},{1,2,3},o));
    o.kernel=RBFKernel::Gaussian;
    auto r=I::fit(p,{1,2,4,8},o);
    CHECK(std::abs(r.eval(p[0])-1)>1e-6);
}
namespace {
struct Pair {
    double x,y;
    Pair(double a,double b):x(a),y(b){}
    Pair operator*(double s) const {return {x*s,y*s};}
    Pair operator+(const Pair& p) const {return {x+p.x,y+p.y};}
};
}
TEST_CASE("RBF generic vector fit") {
    using I=RBFInterpolator<Pair,1>;
    auto s=I::fit(std::vector<I::Point>{{{0}},{{1}}},{Pair(1,2),Pair(3,4)});
    auto v=s.eval({{1}});
    CHECK(v.x==Approx(3));CHECK(v.y==Approx(4));
}
#endif
