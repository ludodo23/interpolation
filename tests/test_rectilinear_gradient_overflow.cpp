#include <catch2/catch_test_macros.hpp>
#include "interpolation.hpp"

namespace {
struct GradientPair {
    double x, y;
    GradientPair operator*(double w) const { return {x*w,y*w}; }
    GradientPair operator+(const GradientPair& b) const { return {x+b.x,y+b.y}; }
};

template<class Interpolator>
void check_scalar_gradients() {
    typename Interpolator::Axes axes{{{0.,0.125},{0.,0.125}}};
    typename Interpolator::Point p{{0.0625,0.0625}};
    Interpolator constant(axes,{1e308,1e308,1e308,1e308});
    const auto g=constant.gradient(p);
    REQUIRE(g[0]==0.);
    REQUIRE(g[1]==0.);
    REQUIRE(constant.derivative(p,0)==0.);
    REQUIRE(constant.derivative(p,1)==0.);
    Interpolator affine(axes,{0.,0.25,0.125,0.375});
    const auto a=affine.gradient(p);
    REQUIRE(a[0]==1.);
    REQUIRE(a[1]==2.);
    typename Interpolator::Axes wide{{{0.,4.},{0.,4.}}};
    Interpolator opposite(wide,{-1e308,-1e308,1e308,1e308});
    const auto w=opposite.gradient({{2.,2.}});
    REQUIRE(w[0]==5e307);
    REQUIRE(w[1]==0.);
}

template<class Interpolator>
void check_vector_gradients() {
    typename Interpolator::Axes axes{{{0.,0.125},{0.,0.125}}};
    const GradientPair v{1e308,-1e308};
    Interpolator constant(axes,{v,v,v,v});
    const auto g=constant.gradient({{0.0625,0.0625}});
    for(const auto& d:g) {
        REQUIRE(d.x==0.);
        REQUIRE(d.y==0.);
    }
}
}

TEST_CASE("Multilinear gradients avoid intermediate overflow") {
    check_scalar_gradients<interpolation::MultilinearInterpolator<double,2>>();
    check_vector_gradients<interpolation::MultilinearInterpolator<GradientPair,2>>();
}

TEST_CASE("Rectilinear simplex gradients avoid intermediate overflow") {
    check_scalar_gradients<interpolation::RectilinearSimplexInterpolator<double,2>>();
    check_vector_gradients<interpolation::RectilinearSimplexInterpolator<GradientPair,2>>();
}
