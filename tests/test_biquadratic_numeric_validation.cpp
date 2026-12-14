#include <catch2/catch_test_macros.hpp>
#include "interpolation.hpp"

namespace {
struct Pair {
    double a,b;
    Pair operator+(const Pair& p) const {return {a+p.a,b+p.b};}
    Pair operator*(double s) const {return {a*s,b*s};}
};
double monomial(double x,int p,int d=0) {
    if(p<d) return 0.;
    return (d?p:1.)*std::pow(x,p-d);
}
}
TEST_CASE("Biquadratic reproduces tensor polynomials on nonuniform axes") {
    using namespace interpolation;
    using I=BiquadraticInterpolator<double>;
    const I::Axes axes{{{0.,0.125,0.5,1.},{-1.,-0.25,0.25,1.}}};
    const double tol=2048*std::numeric_limits<double>::epsilon();
    for(int i=0;i<=2;++i) for(int j=0;j<=2;++j) {
        std::vector<double> v;
        for(double x:axes[0]) for(double y:axes[1])
            v.push_back(monomial(x,i)*monomial(y,j));
        I interp(axes,v,ExtrapolationMode::Polynomial);
        for(double x:{-0.125,0.,0.125,0.375,0.5,1.,1.125})
            for(double y:{-1.125,-1.,-0.25,0.,0.25,1.,1.125}) {
                const I::Point p{{x,y}};
                REQUIRE(std::abs(interp.eval(p)-monomial(x,i)*monomial(y,j))<=tol);
                REQUIRE(std::abs(interp.derivative(p,0)-monomial(x,i,1)*monomial(y,j))<=tol);
                REQUIRE(std::abs(interp.derivative(p,1)-monomial(x,i)*monomial(y,j,1))<=tol);
            }
    }
}
TEST_CASE("Biquadratic validates shape and supports generic vector values") {
    using namespace interpolation;
    using I=BiquadraticInterpolator<Pair>;
    const I::Axes axes{{{0.,0.25,1.},{0.,0.5,1.}}};
    std::vector<Pair> v;
    for(double x:axes[0]) for(double y:axes[1]) v.push_back({x*x+y,2*x-y*y});
    I interp(axes,v,ExtrapolationMode::Throw);
    const I::Point p{{0.5,0.25}};
    const auto value=interp.eval(p);
    const double tol=128*std::numeric_limits<double>::epsilon();
    REQUIRE(std::abs(value.a-0.5)<=tol);
    REQUIRE(std::abs(value.b-0.9375)<=tol);
    REQUIRE(std::abs(interp.derivative(p,0).a-1.)<=tol);
    REQUIRE(std::abs(interp.derivative(p,1).b+0.5)<=tol);
    REQUIRE_THROWS(interp.eval(I::Point{{-1.,0.}}));
    REQUIRE_THROWS(interp.eval(I::Point{{0.,2.}}));
    v.pop_back();
    REQUIRE_THROWS(I(axes,v));
    const I::Axes short_axes{{{0.,1.},{0.,0.5,1.}}};
    REQUIRE_THROWS(I(short_axes,std::vector<Pair>(6,Pair{0.,0.})));
}
