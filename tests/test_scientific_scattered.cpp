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


TEST_CASE("Radial kernels agree with analytic references and reject invalid parameters","[scientific][scattered][robustness]") {
    using namespace interpolation;
    for(double r:{0.,.25,.75,1.,2.}) {
        const double t=2.*r;
        CAPTURE(r);
        REQUIRE(std::abs(core::rbf_value(RBFKernel::Multiquadric,r,2.,3)+std::sqrt(1.+t*t))<1e-14);
        REQUIRE(std::abs(core::rbf_value(RBFKernel::InverseMultiquadric,r,2.,3)-1./std::sqrt(1.+t*t))<1e-14);
        for(unsigned order:{1u,2u,3u,4u,5u}) {
            double reference=0.;
            if(r>0.) {
                reference=std::pow(r,int(order));
                if(order%2==0) reference*=std::log(r);
                if(order==1 || order>=4) reference=-reference;
            }
            CAPTURE(order);
            REQUIRE(std::abs(core::rbf_value(RBFKernel::Polyharmonic,r,2.,order)-reference)<1e-12);
            REQUIRE(core::rbf_min_polynomial_degree(RBFKernel::Polyharmonic,order)==order/2);
        }
    }
    REQUIRE(core::rbf_min_polynomial_degree(RBFKernel::Multiquadric,3)==0);
    REQUIRE(core::rbf_min_polynomial_degree(RBFKernel::ThinPlateSpline,3)==1);
    REQUIRE(core::rbf_min_polynomial_degree(RBFKernel::Gaussian,3)==0);
    REQUIRE_THROWS_AS(core::rbf_value(RBFKernel::Gaussian,-1.,1.,3),std::runtime_error);
    REQUIRE_THROWS_AS(core::rbf_value(RBFKernel::Gaussian,1.,0.,3),std::runtime_error);
    REQUIRE_THROWS_AS(core::rbf_value(RBFKernel::Polyharmonic,1.,1.,0),std::runtime_error);
    REQUIRE_THROWS_AS(core::rbf_value(RBFKernel::Polyharmonic,1.,1.,6),std::runtime_error);
}

TEST_CASE("Adaptive sparse grid rejects invalid options and unresolved domains","[scientific][sparse][robustness]") {
    using namespace interpolation;
    using A=AdaptiveSparseGridInterpolator<double,1>;
    const A::Point lo{{0.}},hi{{1.}};
    const auto f=[](const A::Point& p){return p[0];};
    A::Options options;
    options.tolerance=-1.;
    REQUIRE_THROWS_AS(A::from_function(lo,hi,f,options),std::runtime_error);
    options=A::Options{};
    options.max_evaluations=0;
    REQUIRE_THROWS_AS(A::from_function(lo,hi,f,options),std::runtime_error);
    options=A::Options{};
    REQUIRE_THROWS_AS(A::from_function(hi,lo,f,options),std::runtime_error);
    options.mode=ExtrapolationMode::Throw;
    auto g=A::from_function(lo,hi,f,options);
    REQUIRE_THROWS_AS(g.eval({{-0.1}}),std::runtime_error);
    REQUIRE_THROWS_AS(g.eval({{1.1}}),std::runtime_error);
}


#if defined(INTERPOLATION_WITH_EIGEN) && INTERPOLATION_WITH_EIGEN
TEST_CASE("RBF polynomial augmentation reproduces quadratics and rejects deficient systems","[scientific][scattered][robustness]") {
    using namespace interpolation;
    using G=RBFInterpolator<double,2>;
    const std::vector<G::Point> points{{{0,0}},{{1,0}},{{2,0}},{{0,1}},{{0,2}},{{1,1}}};
    const auto f=[](double x,double y){return 1.+2.*x-3.*y+x*x+2.*x*y-y*y;};
    std::vector<double> values;
    for(const auto& p:points) values.push_back(f(p[0],p[1]));
    G::Options options;
    options.kernel=RBFKernel::Polyharmonic;
    options.polyharmonic_order=5;
    options.polynomial_degree=-1;
    auto g=G::fit(points,values,options);
    for(double x:{.2,.7,1.3}) for(double y:{.1,.8,1.5})
        REQUIRE(std::abs(g.eval({{x,y}})-f(x,y))<1e-10);
    options.polynomial_degree=1;
    REQUIRE_THROWS_AS(G::fit(points,values,options),std::runtime_error);
    options.kernel=RBFKernel::ThinPlateSpline;
    options.polynomial_degree=0;
    REQUIRE_THROWS_AS(G::fit(points,values,options),std::runtime_error);
    options.polynomial_degree=1;
    const std::vector<G::Point> collinear{{{0,0}},{{1,0}},{{2,0}},{{3,0}}};
    REQUIRE_THROWS_AS(G::fit(collinear,std::vector<double>{0.,1.,2.,3.},options),std::runtime_error);
}
#endif
