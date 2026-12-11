#include <interpolation.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
using namespace interpolation;
using Catch::Approx;
TEST_CASE("B-spline basis partition and de Boor agreement") {
    std::vector<double> k{0,0,0,0,.2,.6,.6,1,1,1,1};
    core::BSplineBasis b(k,3);
    BSplineInterpolator<double> s(k,3,{1,2,-1,3,4,0,2});
    for(double x:{0.,.1,.2,.4,.6,.8,1.}) {
        for(unsigned o=0;o<=2;++o) {
            auto w=b.weights(x,o);
            CHECK(std::accumulate(w.values.begin(),w.values.end(),0.)==
                Approx(o?0.:1.).margin(1e-10));
        }
        CHECK(s.eval(x)==Approx(s.eval_de_boor(x)).margin(1e-12));
    }
}
TEST_CASE("Quadratic Bezier special case and extensions") {
    std::vector<double> k{0,0,0,1,1,1};
    BSplineInterpolator<double> s(k,2,{0,0,1},ExtrapolationMode::Polynomial);
    for(double x:{-.2,0.,.3,1.,1.2}) {
        CHECK(s.eval(x)==Approx(x*x).margin(1e-12));
        CHECK(s.derivative(x)==Approx(2*x).margin(1e-12));
        CHECK(s.second_derivative(x)==Approx(2));
    }
    BSplineInterpolator<double> l(k,2,{0,0,1},ExtrapolationMode::Linear);
    CHECK(l.eval(2)==Approx(3));CHECK(l.second_derivative(2)==0);
    BSplineInterpolator<double> c(k,2,{0,0,1});
    CHECK(c.eval(2)==Approx(1));CHECK(c.derivative(2)==0);
    CHECK_THROWS((BSplineInterpolator<double>(k,2,{1,2})));
    CHECK_THROWS((core::BSplineBasis({0,0,0,0,1,1},2)));
}
TEST_CASE("Tensor B-spline mixed derivatives") {
    using I=TensorBSplineInterpolator<double,2>;
    I s({{{0,0,0,1,1,1},{0,0,1,1}}},{{2,1}},{0,0,0,0,0,1});
    CHECK(s.eval({{.3,.4}})==Approx(.036));
    CHECK(s.derivative({{.3,.4}},0)==Approx(.24));
    CHECK(s.second_derivative({{.3,.4}},0,1)==Approx(.6));
}
#if defined(INTERPOLATION_WITH_EIGEN) && INTERPOLATION_WITH_EIGEN
TEST_CASE("B-spline scalar and tensor collocation") {
    auto s=fit_bspline({0,0,0,1,1,1},2,{0,.3,.7,1},{0,.09,.49,1});
    CHECK(s.eval(.4)==Approx(.16));
    std::array<std::vector<double>,2> axes{{{0,.3,.7,1},{0,.5,1}}};
    std::vector<double> y;
    for(double x:axes[0]) for(double t:axes[1]) y.push_back(x*x*t);
    auto q=fit_tensor_bspline<2>({{{0,0,0,1,1,1},{0,0,1,1}}},{{2,1}},axes,y);
    CHECK(q.eval({{.4,.6}})==Approx(.096));
    CHECK_THROWS(fit_bspline({0,0,0,1,1,1},2,{0,0,0},{1,1,1}));
}
#endif
