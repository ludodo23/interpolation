#include <interpolation.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
using namespace interpolation;
using Catch::Approx;

TEST_CASE("Quadratic spline reproduces quadratic with initial slope") {
    QuadraticSplineInterpolator<double> s({0,.3,1,2},{1,1.69,4,9},2.);
    for(double x:{0.,.1,.3,.7,1.,1.9,2.}) {
        CHECK(s.eval(x)==Approx((1+x)*(1+x)));
        CHECK(s.derivative(x)==Approx(2+2*x));
        CHECK(s.second_derivative(x)==Approx(2));
    }
}
TEST_CASE("Clamped and not-a-knot cubic splines reproduce cubic") {
    std::vector<double> x{0,.2,.7,1.5,2},y;
    for(double q:x) y.push_back(q*q*q-2*q+1);
    CubicSplineInterpolator<double> a(x,y,-2.,10.);
    CubicSplineInterpolator<double> b(x,y,SplineBoundary::NotAKnot);
    for(double q:{0.,.1,.2,.5,.7,1.,1.5,2.}) {
        for(auto s:{&a,&b}) {
            CHECK(s->eval(q)==Approx(q*q*q-2*q+1).margin(1e-12));
            CHECK(s->derivative(q)==Approx(3*q*q-2).margin(1e-12));
            CHECK(s->second_derivative(q)==Approx(6*q).margin(1e-11));
        }
    }
}
TEST_CASE("Natural spline has continuous first and second derivatives") {
    std::vector<double> x{0,.2,.7,1.5,2},y{1,2,-1,3,4};
    CubicSplineInterpolator<double> s(x,y);
    CHECK(s.second_derivative(0)==Approx(0).margin(1e-12));
    CHECK(s.second_derivative(2)==Approx(0).margin(1e-12));
    for(size_t i=0;i<x.size();++i) CHECK(s.eval(x[i])==Approx(y[i]));
    for(double q:{.2,.7,1.5}) {
        CHECK(s.derivative(q-1e-9)==Approx(s.derivative(q+1e-9)).margin(1e-6));
        CHECK(s.second_derivative(q-1e-9)==Approx(s.second_derivative(q+1e-9)).margin(1e-6));
    }
}
TEST_CASE("Periodic spline matches derivatives at seam") {
    CubicSplineInterpolator<double> s({0,.5,1.7,3,4},{0,1,-1,.4,0},SplineBoundary::Periodic);
    CHECK(s.eval(0)==Approx(s.eval(4)).margin(1e-12));
    CHECK(s.derivative(0)==Approx(s.derivative(4)).margin(1e-12));
    CHECK(s.second_derivative(0)==Approx(s.second_derivative(4)).margin(1e-12));
}
TEST_CASE("Spline small grids and extrapolation") {
    CubicSplineInterpolator<double> a({0,1},{0,1},SplineBoundary::NotAKnot);
    CHECK(a.eval(.5)==Approx(.5));
    CubicSplineInterpolator<double> b({0,1,2},{0,1,4},SplineBoundary::NotAKnot);
    CHECK(b.eval(.5)==Approx(.25));
    QuadraticSplineInterpolator<double> c({0,1},{0,1},0.);
    QuadraticSplineInterpolator<double> l({0,1},{0,1},0.,ExtrapolationMode::Linear);
    QuadraticSplineInterpolator<double> p({0,1},{0,1},0.,ExtrapolationMode::Polynomial);
    CHECK(c.eval(2)==Approx(1));CHECK(c.derivative(2)==0);
    CHECK(l.eval(2)==Approx(3));CHECK(l.second_derivative(2)==0);
    CHECK(p.eval(2)==Approx(4));
    CHECK_THROWS(c.eval(std::numeric_limits<double>::quiet_NaN()));
    CHECK_THROWS((CubicSplineInterpolator<double>({0,0},{1,2})));
    CHECK_THROWS((CubicSplineInterpolator<double>({0,1},{1,2},SplineBoundary::Clamped)));
}


namespace {
template<class S, class F, class D, class DD>
void check_spline_extensions(const S& spline, interpolation::ExtrapolationMode mode,
                             F f, D df, DD ddf) {
    using interpolation::ExtrapolationMode;
    for(double edge : {0., 2.}) {
        CAPTURE(edge, static_cast<int>(mode));
        CHECK(spline.eval(edge) == Catch::Approx(f(edge)).margin(1e-11));
        CHECK(spline.derivative(edge) == Catch::Approx(df(edge)).margin(1e-11));
        CHECK(spline.second_derivative(edge) == Catch::Approx(ddf(edge)).margin(1e-10));
        for(double distance : {0.25, 1.}) {
            const double q = edge + (edge == 0. ? -distance : distance);
            CAPTURE(q);
            if(mode == ExtrapolationMode::Throw) {
                CHECK_THROWS_AS(spline.eval(q), std::runtime_error);
                CHECK_THROWS_AS(spline.derivative(q), std::runtime_error);
                CHECK_THROWS_AS(spline.second_derivative(q), std::runtime_error);
            } else {
                const bool polynomial = mode == ExtrapolationMode::Polynomial;
                const bool linear = mode == ExtrapolationMode::Linear;
                CHECK(spline.eval(q) == Catch::Approx(polynomial ? f(q) :
                    f(edge) + (linear ? (q-edge)*df(edge) : 0.)).margin(1e-11));
                CHECK(spline.derivative(q) == Catch::Approx(polynomial ? df(q) :
                    (linear ? df(edge) : 0.)).margin(1e-11));
                CHECK(spline.second_derivative(q) == Catch::Approx(polynomial ? ddf(q) : 0.).margin(1e-10));
            }
        }
    }
}
}

TEST_CASE("Spline extrapolation preserves value and derivative contracts at both boundaries",
          "[spline][extrapolation][regression]") {
    using namespace interpolation;
    const std::vector<double> x{0., .25, 1.25, 2.};
    const auto f=[](double q){return 1.+2.*q+3.*q*q;};
    const auto df=[](double q){return 2.+6.*q;};
    const auto ddf=[](double){return 6.;};
    const auto g=[](double q){return 1.+2.*q+3.*q*q+q*q*q;};
    const auto dg=[](double q){return 2.+6.*q+3.*q*q;};
    const auto ddg=[](double q){return 6.+6.*q;};
    std::vector<double> y,z;
    for(double q:x) {y.push_back(f(q)); z.push_back(g(q));}
    for(auto mode:{ExtrapolationMode::None, ExtrapolationMode::Linear,
                   ExtrapolationMode::Polynomial, ExtrapolationMode::Throw}) {
        QuadraticSplineInterpolator<double> quadratic(x,y,df(x.front()),mode);
        CubicSplineInterpolator<double> clamped(x,z,dg(x.front()),dg(x.back()),mode);
        CubicSplineInterpolator<double> notaknot(x,z,SplineBoundary::NotAKnot,mode);
        check_spline_extensions(quadratic,mode,f,df,ddf);
        check_spline_extensions(clamped,mode,g,dg,ddg);
        check_spline_extensions(notaknot,mode,g,dg,ddg);
    }
}
