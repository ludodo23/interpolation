#include "interpolation.hpp"

double interpolation_odr_peer() {
    auto x = std::make_shared<std::vector<double>>(std::initializer_list<double>{0,1});
    auto y = std::make_shared<std::vector<double>>(std::initializer_list<double>{1,3});
    interpolation::LinearInterpolator<double> f(x,y);
    return f.eval(0.25) + f.derivative(0.25);
}
