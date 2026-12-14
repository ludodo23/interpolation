#include "interpolation.hpp"
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

using namespace interpolation;
using Catch::Approx;

TEST_CASE("Raw batch argument contract", "[api][batch]") {
    auto x = std::make_shared<std::vector<double>>(std::initializer_list<double>{0,1,3});
    auto y = std::make_shared<std::vector<double>>(std::initializer_list<double>{1,3,7});
    LinearInterpolator<double> f(x,y);
    double q[] = {0.5,2.0}, out[2]{};
    REQUIRE_NOTHROW(f.eval_batch(nullptr,0,nullptr));
    REQUIRE_THROWS(f.eval_batch(q,-1,out));
    REQUIRE_THROWS(f.eval_batch(nullptr,2,out));
    REQUIRE_THROWS(f.eval_batch(q,2,nullptr));
    f.eval_batch(q,2,out);
    REQUIRE(out[0] == Approx(2));
    REQUIRE(out[1] == Approx(5));
}

TEST_CASE("Linear and Catmull-Rom analytic derivatives", "[api][derivative]") {
    auto x = std::make_shared<std::vector<double>>(std::initializer_list<double>{0,1,3});
    auto y = std::make_shared<std::vector<double>>(std::initializer_list<double>{1,3,7});
    for (auto mode : {ExtrapolationMode::None,ExtrapolationMode::Linear,
                      ExtrapolationMode::Polynomial,ExtrapolationMode::Throw}) {
        LinearInterpolator<double> f(x,y,mode);
        CatmullRomInterpolator<double> g(x,y,mode);
        for(double q : {0.,0.5,1.,2.,3.}) {
            REQUIRE(f.derivative(q) == Approx(2));
            REQUIRE(g.derivative(q) == Approx(2));
            REQUIRE(f.second_derivative(q) == Approx(0).margin(1e-12));
            REQUIRE(g.second_derivative(q) == Approx(0).margin(1e-12));
        }
        for(double q : {-1.,4.}) {
            if(mode == ExtrapolationMode::Throw) {
                REQUIRE_THROWS(f.derivative(q));
                REQUIRE_THROWS(g.derivative(q));
                REQUIRE_THROWS(f.second_derivative(q));
                REQUIRE_THROWS(g.second_derivative(q));
            } else {
                const double expected = mode == ExtrapolationMode::None ? 0. : 2.;
                REQUIRE(f.derivative(q) == Approx(expected));
                REQUIRE(g.derivative(q) == Approx(expected));
                REQUIRE(f.second_derivative(q) == Approx(0).margin(1e-12));
                REQUIRE(g.second_derivative(q) == Approx(0).margin(1e-12));
            }
        }
        REQUIRE_THROWS(f.derivative(std::numeric_limits<double>::quiet_NaN()));
        REQUIRE_THROWS(g.second_derivative(std::numeric_limits<double>::infinity()));
    }
    auto z = std::make_shared<std::vector<double>>(std::initializer_list<double>{0,1,5});
    LinearInterpolator<double> f(x,z);
    REQUIRE(f.derivative(1.) == Approx(2));
}

TEST_CASE("Catmull-Rom nonlinear segment and extensions", "[api][derivative]") {
    auto x = std::make_shared<std::vector<double>>(std::initializer_list<double>{0,1,2});
    auto y = std::make_shared<std::vector<double>>(std::initializer_list<double>{0,1,4});
    // First segment: p(t)=t-t*t+t*t*t, from endpoint slopes 1 and 2.
    CatmullRomInterpolator<double> f(x,y,ExtrapolationMode::Polynomial);
    for(double t : {-0.5,0.,0.25,0.5,0.75}) {
        REQUIRE(f.eval(t) == Approx(t-t*t+t*t*t).margin(1e-12));
        REQUIRE(f.derivative(t) == Approx(1-2*t+3*t*t));
        REQUIRE(f.second_derivative(t) == Approx(-2+6*t).margin(1e-12));
    }
    // Second segment: p(t)=1+2*t+2*t*t-t*t*t, t=x-1.
    for(double t : {0.,0.25,0.5,1.,1.5}) {
        REQUIRE(f.eval(1+t) == Approx(1+2*t+2*t*t-t*t*t));
        REQUIRE(f.derivative(1+t) == Approx(2+4*t-3*t*t));
        REQUIRE(f.second_derivative(1+t) == Approx(4-6*t).margin(1e-12));
    }
    CatmullRomInterpolator<double> g(x,y,ExtrapolationMode::Linear);
    REQUIRE(g.derivative(-0.5) == Approx(1));
    REQUIRE(g.derivative(2.5) == Approx(3));
    REQUIRE(g.second_derivative(-0.5) == 0.);
    REQUIRE(g.second_derivative(2.5) == 0.);
}

namespace {
struct Value {
    double a,b;
    Value(double x,double y):a(x),b(y) {}
    Value operator+(const Value& v) const { return {a+v.a,b+v.b}; }
    Value operator-(const Value& v) const { return {a-v.a,b-v.b}; }
    Value operator*(double s) const { return {a*s,b*s}; }
    Value operator/(double s) const { return {a/s,b/s}; }
};
}
TEST_CASE("Derivative API accepts non-default-constructible values", "[api][generic]") {
    auto x = std::make_shared<std::vector<double>>(std::initializer_list<double>{0,1,3});
    auto y = std::make_shared<std::vector<Value>>(std::initializer_list<Value>{{1,2},{3,-1},{7,-7}});
    LinearInterpolator<Value> f(x,y);
    CatmullRomInterpolator<Value> g(x,y);
    for(auto v : {f.derivative(0.5),g.derivative(0.5)}) {
        REQUIRE(v.a == Approx(2));
        REQUIRE(v.b == Approx(-3));
    }
    for(auto v : {f.derivative(-1),g.derivative(-1),f.second_derivative(2),g.second_derivative(2)}) {
        REQUIRE(v.a == Approx(0).margin(1e-12));
        REQUIRE(v.b == Approx(0).margin(1e-12));
    }
}

double interpolation_odr_peer();

TEST_CASE("Header definitions link across translation units", "[api][odr]") {
    auto x = std::make_shared<std::vector<double>>(std::initializer_list<double>{0,1});
    auto y = std::make_shared<std::vector<double>>(std::initializer_list<double>{1,3});
    LinearInterpolator<double> f(x,y);
    REQUIRE(interpolation_odr_peer() == Approx(3.5));
    REQUIRE(interpolation_odr_peer() == Approx(f.eval(0.25)+f.derivative(0.25)));
}

namespace {
struct TwoSidedValue {
    double a,b;
    TwoSidedValue(double x,double y):a(x),b(y) {}
    TwoSidedValue operator+(const TwoSidedValue& v) const {return {a+v.a,b+v.b};}
    TwoSidedValue operator-(const TwoSidedValue& v) const {return {a-v.a,b-v.b};}
    TwoSidedValue operator*(double s) const {return {a*s,b*s};}
    friend TwoSidedValue operator*(double s,const TwoSidedValue& v) {return v*s;}
    TwoSidedValue operator/(double s) const {return {a/s,b/s};}
};
}
TEST_CASE("Generic values support both scalar multiplication conventions", "[api][generic]") {
    using V=TwoSidedValue;
    const V a(1,2), b(3,-1), d(2,-3);
    const V left=0.75*a+0.25*b, right=a*0.75+b*0.25;
    REQUIRE(left.a==Approx(right.a));
    REQUIRE(left.b==Approx(right.b));
    auto x=std::make_shared<std::vector<double>>(std::initializer_list<double>{0,1});
    auto y=std::make_shared<std::vector<V>>(std::initializer_list<V>{a,b});
    auto slopes=std::make_shared<std::vector<V>>(2,d);
    LinearInterpolator<V> linear(x,y);
    CubicHermiteInterpolator<V> cubic(x,y,slopes);
    for(const V v:{linear.eval(0.25),cubic.eval(0.25)}) {
        REQUIRE(v.a==Approx(left.a));
        REQUIRE(v.b==Approx(left.b));
    }
}
