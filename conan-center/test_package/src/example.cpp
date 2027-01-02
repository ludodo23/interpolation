#include <interpolation.hpp>
#include <cmath>
#include <memory>
#include <vector>

#if EXPECT_EIGEN
#if !defined(INTERPOLATION_WITH_EIGEN) || !INTERPOLATION_WITH_EIGEN
#error Expected Eigen support
#endif
#else
#if defined(INTERPOLATION_WITH_EIGEN) && INTERPOLATION_WITH_EIGEN
#error Unexpected Eigen support
#endif
#endif
#if defined(INTERPOLATION_ENABLE_TRACY) || defined(TRACY_ENABLE)
#error Development profiling leaked into consumer
#endif

int main() {
    auto x = std::make_shared<std::vector<double>>(std::initializer_list<double>{0., 1.});
    auto y = std::make_shared<std::vector<double>>(std::initializer_list<double>{1., 3.});
    interpolation::LinearInterpolator<double> linear(x,y);
    if (std::abs(linear.eval(0.25)-1.5)>1e-12) return 1;
#if EXPECT_EIGEN
    auto v = std::make_shared<std::vector<Eigen::Vector2d>>();
    v->push_back(Eigen::Vector2d(1.,2.));
    v->push_back(Eigen::Vector2d(3.,4.));
    interpolation::LinearInterpolator<Eigen::Vector2d> vector_linear(x,v);
    if ((vector_linear.eval(0.25)-Eigen::Vector2d(1.5,2.5)).norm()>1e-12) return 2;
#endif
    return 0;
}
