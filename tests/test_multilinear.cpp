#include <interpolation.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
using namespace interpolation;
using Catch::Approx;

namespace {
template<size_t N>
void check_multiaffine() {
    using Grid=core::RectilinearGrid<N>;
    typename Grid::Axes axes;
    for(size_t d=0;d<N;++d) axes[d]={-1.,.2+double(d)*.1,2.};
    Grid g(axes);
    std::vector<double> y(g.size());
    for(size_t i=0;i<y.size();++i) {
        double v=1;
        for(size_t d=0;d<N;++d)
            v*=2+axes[d][(i/g.strides()[d])%g.shape()[d]];
        y[i]=v;
    }
    MultilinearInterpolator<double,N> p(axes,y,ExtrapolationMode::Polynomial);
    for(double q:{-1.5,-1.,-.3,.2,.9,2.,2.5}) {
        typename Grid::Point x;
        x.fill(q);
        double expected=1;
        for(size_t d=0;d<N;++d) expected*=2+q;
        CHECK(p.eval(x)==Approx(expected).margin(1e-10));
        auto grad=p.gradient(x);
        for(size_t d=0;d<N;++d)
            CHECK(grad[d]==Approx(expected/(2+q)).margin(1e-10));
    }
}
struct Pair {
    double a,b;
    Pair(double x,double y):a(x),b(y){}
    Pair operator*(double s) const {return {a*s,b*s};}
    Pair operator+(const Pair& p) const {return {a+p.a,b+p.b};}
};
}

TEST_CASE("Multilinear reproduces multiaffine functions in 1D to 4D") {
    check_multiaffine<1>(); check_multiaffine<2>();
    check_multiaffine<3>(); check_multiaffine<4>();
}
TEST_CASE("Rectilinear grid layout and validation") {
    using G=core::RectilinearGrid<2>;
    G::Axes axes{{{0,1},{0,2,4}}};
    G g(axes);
    CHECK(g.size()==6);
    CHECK(g.strides()[0]==3);
    CHECK(g.strides()[1]==1);
    CHECK(g.flat_index({{1,2}})==5);
    CHECK_THROWS(g.flat_index({{2,0}}));
    CHECK_THROWS((BilinearInterpolator<double>(axes,{1,2})));
    auto bad=axes; bad[1]={0,0};
    CHECK_THROWS((G(bad)));
    bad=axes; bad[0]={0,std::numeric_limits<double>::infinity()};
    CHECK_THROWS((G(bad)));
    core::RectilinearGrid<64>::Axes huge;
    for(auto& a:huge) a={0,1};
    CHECK_THROWS((core::RectilinearGrid<64>(huge)));
}
TEST_CASE("Multilinear extrapolation and one-sided derivatives") {
    using P=BilinearInterpolator<double>;
    P::Axes axes{{{0,1,2},{0,2}}};
    std::vector<double> y{0,0,1,3,4,12}; // x^2*(1+y)
    P c(axes,y), l(axes,y,ExtrapolationMode::Linear),
      p(axes,y,ExtrapolationMode::Polynomial), e(axes,y,ExtrapolationMode::Throw);
    CHECK(c.eval({{3,1}})==Approx(8));
    auto grad=c.gradient({{3,1}});
    CHECK(grad[0]==0); CHECK(grad[1]==Approx(4));
    CHECK(l.eval({{3,1}})==Approx(14));
    CHECK(p.eval({{3,1}})==Approx(14));
    CHECK(c.derivative({{1,1}},0)==Approx(6));
    CHECK(c.derivative({{2,1}},0)==Approx(6));
    CHECK_THROWS(e.eval({{3,1}}));
    CHECK_THROWS(e.gradient({{0,-1}}));
    CHECK_THROWS(c.derivative({{0,0}},2));
    CHECK_THROWS(c.eval({{0,std::numeric_limits<double>::quiet_NaN()}}));
    CHECK_THROWS(c.eval({{0,std::numeric_limits<double>::infinity()}}));
}
TEST_CASE("Multilinear generic values and shared immutable grids") {
    using P=BilinearInterpolator<Pair>;
    auto g=std::make_shared<P::Grid>(P::Axes{{{0,1},{0,2}}});
    auto y=std::make_shared<std::vector<Pair>>();
    for(double x:{0.,1.}) for(double t:{0.,2.}) y->emplace_back(x*t,x+t);
    P p(g,y);
    auto v=p.eval({{.5,1}});
    CHECK(v.a==Approx(.5)); CHECK(v.b==Approx(1.5));
    auto grad=p.gradient({{.5,1}});
    CHECK(grad[0].a==Approx(1)); CHECK(grad[1].a==Approx(.5));
    auto batch=p.eval_batch(std::vector<P::Point>{{{0,0}},{{1,2}}});
    REQUIRE(batch.size()==2); CHECK(batch[1].a==Approx(2));
}
