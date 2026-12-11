#include <interpolation.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <limits>

using namespace interpolation;
using Catch::Approx;

namespace {
struct Pair {
    double a,b;
    Pair(double x,double y):a(x),b(y){}
    Pair operator*(double s) const { return {a*s,b*s}; }
    Pair operator+(const Pair& p) const { return {a+p.a,b+p.b}; }
};
}

TEST_CASE("Quadratic reproduces polynomials on nonuniform grids") {
    auto x=std::make_shared<std::vector<double>>(std::initializer_list<double>{-2,-.4,.1,1.7,4});
    auto y=std::make_shared<std::vector<double>>();
    for(double t:*x) y->push_back(2*t*t-3*t+5);
    QuadraticInterpolator<double> q(x,y,ExtrapolationMode::Polynomial);
    for(double t=-3;t<=5;t+=.03125) {
        CHECK(q.eval(t)==Approx(2*t*t-3*t+5).margin(1e-10));
        CHECK(q.derivative(t)==Approx(4*t-3).margin(1e-10));
        CHECK(q.second_derivative(t)==Approx(4).margin(1e-10));
    }
    for(double t:*x) CHECK(q.eval(t)==Approx(2*t*t-3*t+5));
    auto batch=q.eval_batch(std::vector<double>{0,1,2});
    REQUIRE(batch.size()==3);
    CHECK(batch[2]==Approx(7));
}

TEST_CASE("Quadratic extrapolation policies and shared search") {
    auto x=std::make_shared<std::vector<double>>(std::initializer_list<double>{0,1,3});
    auto y=std::make_shared<std::vector<double>>(std::initializer_list<double>{0,1,9});
    auto search=std::make_shared<BinarySearchInterval>(x);
    QuadraticInterpolator<double> c(y,search);
    QuadraticInterpolator<double> l(y,search,ExtrapolationMode::Linear);
    QuadraticInterpolator<double> p(x,y,true);
    QuadraticInterpolator<double> e(x,y,ExtrapolationMode::Throw);
    for(double t:{-1.,4.}) {
        const double edge=t<0?0:3;
        CHECK(c.eval(t)==Approx(edge*edge));
        CHECK(c.derivative(t)==0);
        CHECK(c.second_derivative(t)==0);
        CHECK(l.eval(t)==Approx(edge*edge+2*edge*(t-edge)).margin(1e-12));
        CHECK(l.derivative(t)==Approx(2*edge).margin(1e-12));
        CHECK(l.second_derivative(t)==0);
        CHECK(p.eval(t)==Approx(t*t));
        CHECK_THROWS(e.eval(t));
        CHECK_THROWS(e.derivative(t));
        CHECK_THROWS(e.second_derivative(t));
    }
    CHECK(c.derivative(3)==Approx(6));
    CHECK(c.second_derivative(0)==Approx(2));
    CHECK_THROWS(c.eval(std::numeric_limits<double>::quiet_NaN()));
    CHECK_THROWS(c.derivative(std::numeric_limits<double>::infinity()));
}

TEST_CASE("Quadratic supports non-default-constructible vector values") {
    auto x=std::make_shared<std::vector<double>>(std::initializer_list<double>{0,1,2,4});
    auto y=std::make_shared<std::vector<Pair>>();
    for(double t:*x) y->emplace_back(t*t,3*t+2);
    QuadraticInterpolator<Pair> q(x,y);
    auto v=q.eval(1.5);
    CHECK(v.a==Approx(2.25));
    CHECK(v.b==Approx(6.5));
    CHECK(q.derivative(1.5).a==Approx(3));
    CHECK(q.second_derivative(1.5).b==Approx(0).margin(1e-12));
    CHECK(q.derivative(-1).a==0);
}

TEST_CASE("Quadratic validates grids and uses right-hand knot derivatives") {
    auto x=std::make_shared<std::vector<double>>(std::initializer_list<double>{0,1,2,3});
    auto y=std::make_shared<std::vector<double>>(std::initializer_list<double>{0,1,8,27});
    QuadraticInterpolator<double> q(x,y);
    CHECK(q.eval(2)==Approx(8));
    CHECK(q.eval(2-1e-8)==Approx(8).margin(1e-6));
    CHECK(q.derivative(2)==Approx(13));
    CHECK(q.second_derivative(2)==Approx(12));
    auto shortx=std::make_shared<std::vector<double>>(2,0.);
    (*shortx)[1]=1;
    auto shorty=std::make_shared<std::vector<double>>(2,0.);
    CHECK_THROWS((QuadraticInterpolator<double>(shortx,shorty)));
    auto badx=std::make_shared<std::vector<double>>(*x);
    (*badx)[2]=1;
    CHECK_THROWS((QuadraticInterpolator<double>(badx,y)));
    CHECK_THROWS((QuadraticInterpolator<double>(x,shorty)));
}
