#include <interpolation.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
using namespace interpolation;
using Catch::Approx;

namespace {
template<size_t N,size_t P>
void reproduce_tensor() {
    using I=TensorLagrangeInterpolator<double,N,P>;
    typename I::Axes axes;
    for(size_t d=0;d<N;++d) {
        for(size_t j=0;j<P+3;++j) axes[d].push_back(.2*j+.07*j*j);
    }
    typename I::Grid grid(axes);
    std::vector<double> y(grid.size());
    for(size_t i=0;i<y.size();++i) {
        y[i]=1;
        for(size_t d=0;d<N;++d) {
            double x=axes[d][(i/grid.strides()[d])%grid.shape()[d]];
            y[i]*=std::pow(1+x,int(P));
        }
    }
    I p(axes,y,ExtrapolationMode::Polynomial);
    for(double q:{-.1,0.,.27,.55,.95,1.4}) {
        typename I::Point x;x.fill(q);
        double f=std::pow(1+q,int(N*P));
        CHECK(p.eval(x)==Approx(f).epsilon(1e-9));
        auto g=p.gradient(x);
        for(size_t d=0;d<N;++d) {
            CHECK(g[d]==Approx(f*P/(1+q)).epsilon(1e-9));
            CHECK(p.second_derivative(x,d,d)==Approx(f*P*(P-1)/((1+q)*(1+q))).margin(1e-7));
        }
        if(N>1) CHECK(p.second_derivative(x,0,1)==Approx(f*P*P/((1+q)*(1+q))).epsilon(1e-9));
    }
}
struct Pair {
    double a,b;
    Pair(double x,double y):a(x),b(y){}
    Pair operator*(double s) const {return {a*s,b*s};}
    Pair operator+(const Pair& p) const {return {a+p.a,b+p.b};}
};
}

TEST_CASE("Tensor Lagrange reproduces tensor polynomials") {
    reproduce_tensor<2,2>(); reproduce_tensor<2,3>();
    reproduce_tensor<3,2>(); reproduce_tensor<3,3>();
    reproduce_tensor<4,3>();
    STATIC_REQUIRE(BiquadraticInterpolator<double>::stencil_size()==9);
    STATIC_REQUIRE(TricubicInterpolator<double>::stencil_size()==64);
}

TEST_CASE("Tensor Lagrange supports anisotropic degrees and generic values") {
    using I=AnisotropicTensorLagrangeInterpolator<Pair,1,3>;
    I::Axes axes{{{0,2},{0,.4,1,2}}};
    auto grid=std::make_shared<I::Grid>(axes);
    auto y=std::make_shared<std::vector<Pair>>();
    for(double x:axes[0]) for(double t:axes[1]) y->emplace_back(x*t*t*t,x+t);
    I p(grid,y);
    auto v=p.eval({{1,.5}});
    CHECK(v.a==Approx(.125)); CHECK(v.b==Approx(1.5));
    auto g=p.gradient({{1,.5}});
    CHECK(g[0].a==Approx(.125)); CHECK(g[1].a==Approx(.75));
    CHECK(p.second_derivative({{1,.5}},0,1).a==Approx(.75));
    auto batch=p.eval_batch(std::vector<I::Point>{{{0,0}},{{2,2}}});
    REQUIRE(batch.size()==2);CHECK(batch[1].a==Approx(16));
}

TEST_CASE("Tensor Lagrange extrapolation and validation") {
    using I=BiquadraticInterpolator<double>;
    I::Axes axes{{{0,1,2},{0,1,2}}};
    std::vector<double> y;
    for(double x:axes[0]) for(double t:axes[1]) y.push_back(x*x*t*t);
    I c(axes,y),l(axes,y,ExtrapolationMode::Linear),
      p(axes,y,ExtrapolationMode::Polynomial),e(axes,y,ExtrapolationMode::Throw);
    CHECK(c.eval({{3,1}})==Approx(4));
    CHECK(c.derivative({{3,1}},0)==0);
    CHECK(c.derivative({{3,1}},1)==Approx(8));
    CHECK(l.eval({{3,3}})==Approx(64));
    CHECK(l.derivative({{3,3}},0)==Approx(32));
    CHECK(l.second_derivative({{3,3}},0,1)==Approx(16));
    CHECK(l.second_derivative({{3,3}},0,0)==0);
    CHECK(p.eval({{3,3}})==Approx(81));
    CHECK_THROWS(e.eval({{3,1}}));
    CHECK_THROWS(c.derivative({{0,0}},2));
    CHECK_THROWS(c.partial({{0,0}},{{3,0}}));
    CHECK_THROWS(c.eval({{0,std::numeric_limits<double>::quiet_NaN()}}));
    auto bad=axes;bad[0]={0,1};
    CHECK_THROWS((I(bad,std::vector<double>(6))));
    CHECK_THROWS((I(axes,std::vector<double>(8))));
}

TEST_CASE("Tensor Lagrange remains continuous across stencil changes") {
    using I=BiquadraticInterpolator<double>;
    I::Axes axes{{{0,1,2,3},{0,.5,2,4}}};
    std::vector<double> y;
    for(double x:axes[0]) for(double t:axes[1]) y.push_back(x*x*x+t*t*t);
    I p(axes,y);
    CHECK(p.eval({{1,.3}})==Approx(p.eval({{1-1e-9,.3}})).margin(1e-7));
    CHECK(p.eval({{.3,.5}})==Approx(p.eval({{.3,.5-1e-9}})).margin(1e-7));
}


TEST_CASE("Tensor Lagrange exterior derivatives follow separable extension rules",
          "[tensor][extrapolation][regression]") {
    using I=BiquadraticInterpolator<double>;
    I::Axes axes{{{0,1,2},{0,1,2}}};
    std::vector<double> data;
    const auto f=[](double q){return 1.+q+q*q;};
    for(double x:axes[0]) for(double y:axes[1]) data.push_back(f(x)*f(y));
    for(auto mode:{ExtrapolationMode::None,ExtrapolationMode::Linear,
                   ExtrapolationMode::Polynomial,ExtrapolationMode::Throw}) {
        I g(axes,data,mode);
        for(double x:{-.5,.5,2.5}) for(double y:{-.5,.5,2.5}) {
            if(x==.5 && y==.5) continue;
            const std::array<double,2> q{{x,y}};
            CAPTURE(x,y,static_cast<int>(mode));
            if(mode==ExtrapolationMode::Throw) {
                CHECK_THROWS(g.eval(q));
                for(size_t a=0;a<2;++a) {
                    CHECK_THROWS(g.derivative(q,a));
                    for(size_t b=0;b<2;++b) CHECK_THROWS(g.second_derivative(q,a,b));
                }
                continue;
            }
            const auto reference=[&](double t) {
                const double e=std::max(0.,std::min(2.,t));
                if(t==e || mode==ExtrapolationMode::Polynomial)
                    return std::array<double,3>{{f(t),1.+2.*t,2.}};
                if(mode==ExtrapolationMode::Linear)
                    return std::array<double,3>{{f(e)+(t-e)*(1.+2.*e),1.+2.*e,0.}};
                return std::array<double,3>{{f(e),0.,0.}};
            };
            const auto a=reference(x),b=reference(y);
            CHECK(g.eval(q)==Approx(a[0]*b[0]).margin(1e-10));
            CHECK(g.derivative(q,0)==Approx(a[1]*b[0]).margin(1e-10));
            CHECK(g.derivative(q,1)==Approx(a[0]*b[1]).margin(1e-10));
            CHECK(g.second_derivative(q,0,0)==Approx(a[2]*b[0]).margin(1e-10));
            CHECK(g.second_derivative(q,1,1)==Approx(a[0]*b[2]).margin(1e-10));
            CHECK(g.second_derivative(q,0,1)==Approx(a[1]*b[1]).margin(1e-10));
            CHECK(g.second_derivative(q,1,0)==Approx(a[1]*b[1]).margin(1e-10));
        }
    }
}
