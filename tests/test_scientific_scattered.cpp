#include "interpolation.hpp"
#include <catch2/catch_test_macros.hpp>
#include <cmath>

TEST_CASE("IDW agrees with independent inverse-square weights","[scientific][scattered]") {
    using namespace interpolation;
    using G=IDWInterpolator<double,2>;
    const std::vector<G::Point> points{{{0,0}},{{2,0}},{{0,3}},{{2,3}}};
    const std::vector<double> values{1.,-2.,4.,8.};
    G g(points,values);
    for(double x:{.2,.7,1.3,1.8})
        for(double y:{.1,.8,1.7,2.9}) {
            long double numerator=0,denominator=0;
            for(size_t i=0;i<points.size();++i) {
                const long double dx=static_cast<long double>(x)-points[i][0];
                const long double dy=static_cast<long double>(y)-points[i][1];
                const long double w=1/(dx*dx+dy*dy);
                numerator+=w*values[i];denominator+=w;
            }
            const double actual=g.eval({{x,y}});
            REQUIRE(std::abs(actual-static_cast<double>(numerator/denominator))<1e-12);
            REQUIRE(actual>=-2.);
            REQUIRE(actual<=8.);
        }
    for(size_t i=0;i<points.size();++i) REQUIRE(g.eval(points[i])==values[i]);
}

#if defined(INTERPOLATION_WITH_EIGEN) && INTERPOLATION_WITH_EIGEN
TEST_CASE("Polynomial augmented RBF reproduces affine fields off nodes","[scientific][scattered]") {
    using namespace interpolation;
    using G=RBFInterpolator<double,2>;
    const std::vector<G::Point> points{{{0,0}},{{2,0}},{{0,3}},{{2,3}},{{.4,1.7}},{{1.3,.8}}};
    const auto f=[](double x,double y){return 1+2*x-3*y;};
    std::vector<double> values;
    for(const auto& p:points) values.push_back(f(p[0],p[1]));
    for(auto kernel:{RBFKernel::Gaussian,RBFKernel::ThinPlateSpline}) {
        G::Options options;
        options.kernel=kernel;
        options.polynomial_degree=1;
        auto g=G::fit(points,values,options);
        for(double x:{.2,.7,1.3,1.8})
            for(double y:{.1,.8,1.7,2.9})
                REQUIRE(std::abs(g.eval({{x,y}})-f(x,y))<1e-10);
    }
}
#endif

TEST_CASE("Sparse grids reproduce affine fields on a shifted anisotropic domain","[scientific][sparse]") {
    using namespace interpolation;
    using G=SparseGridInterpolator<double,2>;
    using A=AdaptiveSparseGridInterpolator<double,2>;
    const G::Point lo{{-2,1}},hi{{3,7}};
    const auto f=[](const G::Point& p){return 1+2*p[0]-3*p[1];};
    auto grid=std::make_shared<G::Grid>(lo,hi,3);
    auto fixed=G::from_function(grid,f);
    A::Options options;
    options.tolerance=1e-10;
    auto adaptive=A::from_function(lo,hi,f,options);
    for(unsigned i=0;i<=8;++i)
        for(unsigned j=0;j<=8;++j) {
            const G::Point p{{-2+5.*i/8,1+6.*j/8}};
            REQUIRE(std::abs(fixed.eval(p)-f(p))<1e-10);
            REQUIRE(std::abs(adaptive.eval(p)-f(p))<1e-10);
        }
}
