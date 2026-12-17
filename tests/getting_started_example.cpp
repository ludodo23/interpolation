#include "interpolation.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
#ifdef INTERPOLATION_WITH_EIGEN
#include <Eigen/Dense>
#endif

using namespace interpolation;

static void check(double actual, double expected)
{
    if (!std::isfinite(actual) || std::abs(actual - expected) > 1e-12)
        throw std::runtime_error("Getting started example mismatch");
}

int main()
{
    auto x = std::make_shared<const std::vector<double>>(std::vector<double>{0.0, 1.0, 2.0, 3.0});
    auto y = std::make_shared<const std::vector<double>>(std::vector<double>{0.0, 1.0, 4.0, 9.0});
    LinearInterpolator<double> interp(x, y);
    check(interp.eval(1.5), 2.5);
    std::vector<double> xs = {0.5, 1.5, 2.5};
    auto ys = interp.eval_batch(xs);
    if (ys.size() != xs.size()) return 1;
    check(ys[0], 0.5);
    check(ys[1], 2.5);
    check(ys[2], 6.5);
    check(interp.eval(-1.0), 0.0);
    LinearInterpolator<double> extrap(x, y, ExtrapolationMode::Polynomial);
    check(extrap.eval(-1.0), -1.0);
    CatmullRomInterpolator<double> spline(x, y);
    check(spline.eval(1.5), 2.25);
    auto slopes = std::make_shared<const std::vector<double>>(
        std::vector<double>{0.0, 2.0, 4.0, 6.0});
    CubicHermiteInterpolator<double> hermite(x, y, slopes);
    check(hermite.eval(1.5), 2.25);
    auto search = std::make_shared<BinarySearchInterval>(x);
    LinearInterpolator<double> binary(y, search);
    check(binary.eval(1.5), 2.5);
    auto uniform = std::make_shared<UniformGridIntervalSearch>(x);
    LinearInterpolator<double> regular(y, uniform);
    check(regular.eval(1.5), 2.5);
#ifdef INTERPOLATION_WITH_EIGEN
    using Vec3 = Eigen::Vector3d;
    auto vx = std::make_shared<const std::vector<double>>(std::vector<double>{0.0, 1.0, 2.0});
    auto vy = std::make_shared<const std::vector<Vec3>>(std::vector<Vec3>{
        Vec3(0, 0, 0), Vec3(1, 2, 3), Vec3(2, 4, 6)});
    CatmullRomInterpolator<Vec3> vector_spline(vx, vy);
    Vec3 val = vector_spline.eval(0.5);
    check(val[0], 0.5);
    check(val[1], 1.0);
    check(val[2], 1.5);
#endif
    std::cout << interpolation::version() << '\n';
}
