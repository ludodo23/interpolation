#include <interpolation.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
using namespace interpolation;
using Catch::Approx;

namespace {
template<unsigned R>
void check_exact() {
    using I=TensorHermiteInterpolator<double,2,R>;
    typename I::Axes axes{{{0,.3,1.4},{0,.7,2}}};
    const int p=2*R+1;
    auto f=[p](double x,unsigned d) {
        double v=1;
        for(unsigned j=0;j<d;++j) v*=p-j;
        return v*std::pow(1+x,p-int(d));
    };
    std::vector<double> data;
    for(double x:axes[0]) for(double y:axes[1])
        for(unsigned a=0;a<=R;++a) for(unsigned b=0;b<=R;++b)
            data.push_back(f(x,a)*f(y,b));
    I i(axes,data,ExtrapolationMode::Polynomial);
    for(double x:{-.1,0.,.299999999,.3,.8,1.4,1.5})
        for(double y:{.2,.7,1.5})
            for(unsigned a=0;a<=2;++a) for(unsigned b=0;b<=2;++b)
                CHECK(i.partial({{x,y}},{{a,b}})==Approx(f(x,a)*f(y,b)).epsilon(1e-8).margin(1e-8));
}
}
TEST_CASE("Tensor Hermite exact cubic and quintic reproduction") {
    check_exact<1>();check_exact<2>();
}
TEST_CASE("Tensor Hermite estimates shared mixed derivatives on nonuniform axes") {
    using I=BiquinticHermiteInterpolator<double>;
    I::Axes axes{{{0,.2,.6,1.2,2},{0,.3,.8,1.5,2}}};
    std::vector<double> y;
    for(double x:axes[0]) for(double t:axes[1]) y.push_back(x*x*x*x*t*t);
    auto i=I::from_values(axes,y);
    CHECK(i.eval({{.9,.7}})==Approx(std::pow(.9,4)*.49));
    CHECK(i.second_derivative({{.9,.7}},0,1)==Approx(8*std::pow(.9,3)*.7));
    CHECK(i.partial({{.9,.7}},{{2,2}})==Approx(24*.81));
    CHECK_THROWS((I::from_values(axes,std::vector<double>(2))));
    CHECK_THROWS((I::from_values(I::Axes{{{0,1},{0,1}}},std::vector<double>(4))));
}
TEST_CASE("Tensor Hermite extrapolation and shape validation") {
    using I=BicubicHermiteInterpolator<double>;
    I::Axes axes{{{0,1},{0,1}}};
    std::vector<double> data;
    for(double x:axes[0]) for(double y:axes[1])
        data.insert(data.end(),{x*x*y*y,2*x*x*y,2*x*y*y,4*x*y});
    I c(axes,data),l(axes,data,ExtrapolationMode::Linear),
      p(axes,data,ExtrapolationMode::Polynomial),e(axes,data,ExtrapolationMode::Throw);
    CHECK(c.eval({{2,.5}})==Approx(.25));
    CHECK(c.derivative({{2,.5}},0)==0);
    CHECK(l.eval({{2,2}})==Approx(9));
    CHECK(l.second_derivative({{2,2}},0,1)==Approx(4));
    CHECK(l.second_derivative({{2,2}},0,0)==0);
    CHECK(p.eval({{2,2}})==Approx(16));
    CHECK_THROWS(e.eval({{2,0}}));
    CHECK_THROWS(c.partial({{0,0}},{{3,0}}));
    CHECK_THROWS((I(axes,std::vector<double>(15))));
}
TEST_CASE("Tricubic Hermite reproduces mixed derivatives") {
    using I=TricubicHermiteInterpolator<double>;
    I::Axes axes{{{0,1},{0,1},{0,1}}};
    std::vector<double> data;
    for(double x:axes[0]) for(double y:axes[1]) for(double z:axes[2])
        for(unsigned a=0;a<2;++a) for(unsigned b=0;b<2;++b) for(unsigned c=0;c<2;++c)
            data.push_back((a?1:x)*(b?1:y)*(c?1:z));
    I i(axes,data);
    CHECK(i.eval({{.2,.3,.4}})==Approx(.024));
    CHECK(i.partial({{.2,.3,.4}},{{1,1,1}})==Approx(1));
}


namespace {
template<unsigned R>
void check_tensor_hermite_exterior() {
    using I=TensorHermiteInterpolator<double,2,R>;
    typename I::Axes axes{{{0,.5,1},{0,.5,1}}};
    const auto f=[](double t,unsigned d) {
        return d==0?1.+t+t*t:(d==1?1.+2.*t:2.);
    };
    std::vector<double> data;
    for(double x:axes[0]) for(double y:axes[1])
        for(unsigned a=0;a<=R;++a) for(unsigned b=0;b<=R;++b)
            data.push_back(f(x,a)*f(y,b));
    for(auto mode:{ExtrapolationMode::None,ExtrapolationMode::Linear,
                   ExtrapolationMode::Polynomial,ExtrapolationMode::Throw}) {
        I g(axes,data,mode);
        for(double x:{-.25,.25,1.25}) for(double y:{-.25,.25,1.25}) {
            if(x==.25 && y==.25) continue;
            CAPTURE(R,x,y,static_cast<int>(mode));
            const auto reference=[&](double t,unsigned d) {
                const double edge=std::max(0.,std::min(1.,t));
                if(t==edge || mode==ExtrapolationMode::Polynomial) return f(t,d);
                if(mode==ExtrapolationMode::Linear)
                    return d==0?f(edge,0)+(t-edge)*f(edge,1):(d==1?f(edge,1):0.);
                return d==0?f(edge,0):0.;
            };
            for(unsigned a=0;a<=2;++a) for(unsigned b=0;b<=2;++b) {
                CAPTURE(a,b);
                if(mode==ExtrapolationMode::Throw)
                    CHECK_THROWS_AS(g.partial({{x,y}},{{a,b}}),std::runtime_error);
                else
                    CHECK(std::abs(g.partial({{x,y}},{{a,b}})-reference(x,a)*reference(y,b))<=1e-10);
            }
        }
    }
}
}
TEST_CASE("Tensor Hermite exterior mixed partials follow axiswise extension",
          "[tensor][hermite][extrapolation][regression]") {
    check_tensor_hermite_exterior<1>();
    check_tensor_hermite_exterior<2>();
}
