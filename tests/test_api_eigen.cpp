#include "interpolation.hpp"
#include <catch2/catch_test_macros.hpp>

#if defined(INTERPOLATION_WITH_EIGEN) && INTERPOLATION_WITH_EIGEN
namespace {
template<class V>
void check_vector_1d() {
    using namespace interpolation;
    V a(2), b(2), slope(2), zero(2);
    a << 1., 2.;
    b << 5., -4.;
    slope << 2., -3.;
    zero.setZero();
    const V middle = a + slope;
    auto x = std::make_shared<std::vector<double>>(std::initializer_list<double>{0,1,2});
    auto y = std::make_shared<std::vector<V>>(std::initializer_list<V>{a,middle,b});
    auto d = std::make_shared<std::vector<V>>(3,slope);
    auto dd = std::make_shared<std::vector<V>>(3,zero);
    LinearInterpolator<V> linear(x,y);
    QuadraticInterpolator<V> quadratic(x,y);
    CubicHermiteInterpolator<V> cubic(x,y,d);
    QuinticHermiteInterpolator<V> quintic(x,y,d,dd);
    CatmullRomInterpolator<V> catmull(x,y);
    QuadraticSplineInterpolator<V> qs(*x,*y,slope);
    CubicSplineInterpolator<V> cs(*x,*y);
    BSplineInterpolator<V> bs({0,0,1,2,2},1,*y);
    const V expected = a + slope*0.25;
    const auto check = [&](const auto& f) {
        REQUIRE((f.eval(0.25)-expected).norm() < 1e-10);
        REQUIRE((f.derivative(0.25)-slope).norm() < 1e-10);
        REQUIRE(f.second_derivative(0.25).norm() < 1e-10);
        REQUIRE(f.derivative(-1.).norm() < 1e-10);
    };
    check(linear); check(quadratic); check(cubic); check(quintic);
    check(catmull); check(qs); check(cs); check(bs);
}
}
TEST_CASE("Eigen fixed and dynamic vector values in 1D", "[api][eigen]") {
    check_vector_1d<Eigen::Vector2d>();
    check_vector_1d<Eigen::VectorXd>();
}
#endif
