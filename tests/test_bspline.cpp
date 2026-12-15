#include <interpolation.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
using namespace interpolation;
using Catch::Approx;

TEST_CASE("Clamped cubic B-spline reproduces cubic Bezier polynomial") {
    BSplineInterpolator<double> s({0,0,0,0,2,2,2,2},3,{0,0,0,8});
    for(double x:{0.,.2,.7,1.,1.9,2.}) {
        CHECK(s.eval(x)==Approx(x*x*x).margin(1e-12));
        CHECK(s.eval_de_boor(x)==Approx(s.eval(x)).margin(1e-12));
        CHECK(s.derivative(x)==Approx(3*x*x).margin(1e-12));
        CHECK(s.second_derivative(x)==Approx(6*x).margin(1e-12));
    }
}
TEST_CASE("B-spline basis partitions unity on nonuniform repeated knots") {
    core::BSplineBasis b({0,0,0,0,.2,.7,.7,1,1,1,1},3);
    BSplineInterpolator<double> s(b.knots(),3,{1,2,-1,4,3,2,0});
    for(double x:{0.,.1,.2,.4,.7,.9,1.}) {
        for(unsigned o=0;o<=2;++o) {
            auto w=b.weights(x,o);
            CHECK(std::accumulate(w.values.begin(),w.values.end(),0.)==Approx(o?0.:1.).margin(1e-10));
        }
        CHECK(s.eval(x)==Approx(s.eval_de_boor(x)).margin(1e-12));
    }
}
TEST_CASE("Tensor B-spline supports different degrees and mixed derivatives") {
    TensorBSplineInterpolator<double,2> s({{{0,0,1,1},{0,0,0,1,1,1}}},{{1,2}},
        {0,0,0,0,0,1});
    CHECK(s.eval({{.3,.4}})==Approx(.048));
    CHECK(s.derivative({{.3,.4}},0)==Approx(.16));
    CHECK(s.second_derivative({{.3,.4}},0,1)==Approx(.8));
    CHECK(s.second_derivative({{.3,.4}},1,1)==Approx(.6));
}
TEST_CASE("B-spline extrapolation and validation") {
    std::vector<double> k{0,0,0,1,1,1};
    BSplineInterpolator<double> c(k,2,{0,0,1}),
        l(k,2,{0,0,1},ExtrapolationMode::Linear),
        p(k,2,{0,0,1},ExtrapolationMode::Polynomial),
        e(k,2,{0,0,1},ExtrapolationMode::Throw);
    CHECK(c.eval(2)==Approx(1));CHECK(c.derivative(2)==0);
    CHECK(l.eval(2)==Approx(3));CHECK(l.second_derivative(2)==0);
    CHECK(p.eval(2)==Approx(4));CHECK_THROWS(e.eval(2));
    CHECK_THROWS((BSplineInterpolator<double>(k,2,{0,1})));
    CHECK_THROWS((core::BSplineBasis({0,0,0,0,1,1,1},2)));
}
#if defined(INTERPOLATION_WITH_EIGEN) && INTERPOLATION_WITH_EIGEN
TEST_CASE("B-spline QR fitting reproduces quadratic and rejects rank deficiency") {
    auto s=fit_bspline({0,0,0,1,1,1},2,{0,.25,.5,.75,1},{0,.0625,.25,.5625,1});
    CHECK(s.eval(.3)==Approx(.09));
    CHECK_THROWS(fit_bspline({0,0,0,1,1,1},2,{0,0,0},{1,1,1}));
}
#endif


TEST_CASE("B-spline exterior values and derivatives agree with analytic Bezier reference",
          "[bspline][extrapolation][regression]") {
    // Bernstein coefficients of 1+x+x^2 on [0,1].
    const std::vector<double> knots{0,0,0,1,1,1}, coeff{1,1.5,3};
    const auto f=[](double x){return 1.+x+x*x;};
    const auto df=[](double x){return 1.+2.*x;};
    for(auto mode:{ExtrapolationMode::None,ExtrapolationMode::Linear,
                   ExtrapolationMode::Polynomial,ExtrapolationMode::Throw}) {
        BSplineInterpolator<double> s(knots,2,coeff,mode);
        for(double edge:{0.,1.}) {
            CAPTURE(edge,static_cast<int>(mode));
            CHECK(std::abs(s.eval(edge)-f(edge))<=1e-12);
            CHECK(std::abs(s.derivative(edge)-df(edge))<=1e-12);
            CHECK(std::abs(s.second_derivative(edge)-2.)<=1e-12);
            for(double distance:{.25,1.}) {
                const double q=edge+(edge==0.?-distance:distance);
                CAPTURE(q);
                if(mode==ExtrapolationMode::Throw) {
                    CHECK_THROWS_AS(s.eval(q),std::runtime_error);
                    CHECK_THROWS_AS(s.derivative(q),std::runtime_error);
                    CHECK_THROWS_AS(s.second_derivative(q),std::runtime_error);
                } else {
                    const bool p=mode==ExtrapolationMode::Polynomial;
                    const bool l=mode==ExtrapolationMode::Linear;
                    CHECK(std::abs(s.eval(q)-(p?f(q):f(edge)+(l?(q-edge)*df(edge):0.)))<=1e-12);
                    CHECK(std::abs(s.derivative(q)-(p?df(q):(l?df(edge):0.)))<=1e-12);
                    CHECK(std::abs(s.second_derivative(q)-(p?2.:0.))<=1e-12);
                }
            }
        }
    }
}
