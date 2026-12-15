#include "interpolation.hpp"
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <limits>
#include <locale>
#include <memory>
#include <vector>

namespace {
using Samples = std::shared_ptr<std::vector<double>>;
template<class F>
Samples sample(const Samples& x, F f) {
    auto y=std::make_shared<std::vector<double>>();
    for(double q:*x) y->push_back(f(q));
    return y;
}
Samples uniform_grid(unsigned n) {
    auto x=std::make_shared<std::vector<double>>();
    for(unsigned i=0;i<=n;++i) x->push_back(double(i)/n);
    return x;
}
template<class I,class F>
double max_error(const I& interp,F exact,unsigned n) {
    double error=0.;
    // Interior off-node probes, including every cell.
    for(unsigned i=0;i<n;++i)
        for(double t:{0.23,0.51,0.79}) {
            const double q=(i+t)/n;
            const double residual=std::abs(interp.eval(q)-exact(q));
            REQUIRE(std::isfinite(residual));
            error=std::max(error,residual);
        }
    return error;
}
}

TEST_CASE("Polynomial reproduction on nonuniform one-dimensional grids","[scientific][1d]") {
    using namespace interpolation;
    auto x=std::make_shared<std::vector<double>>(std::initializer_list<double>{-1.,-.7,.1,.4,1.3,2.});
    const auto p=[](double q){return 1.+2.*q-3.*q*q+q*q*q;};
    const auto dp=[](double q){return 2.-6.*q+3.*q*q;};
    const auto ddp=[](double q){return -6.+6.*q;};
    auto y=sample(x,p),d=sample(x,dp),dd=sample(x,ddp);
    CubicHermiteInterpolator<double> cubic(x,y,d);
    QuinticHermiteInterpolator<double> quintic(x,y,d,dd);
    const auto quadratic=[](double q){return 1.+2.*q-3.*q*q;};
    QuadraticInterpolator<double> lagrange(x,sample(x,quadratic));
    LinearInterpolator<double> linear(x,sample(x,[](double q){return 1.+2.*q;}));
    for(unsigned i=0;i+1<x->size();++i)
        for(double t:{0.,.23,.51,.79,1.}) {
            const double q=(*x)[i]+t*((*x)[i+1]-(*x)[i]);
            REQUIRE(std::abs(linear.eval(q)-(1.+2.*q))<1e-12);
            REQUIRE(std::abs(lagrange.eval(q)-quadratic(q))<1e-12);
            REQUIRE(std::abs(lagrange.derivative(q)-(2.-6.*q))<1e-11);
            REQUIRE(std::abs(cubic.eval(q)-p(q))<1e-12);
            REQUIRE(std::abs(cubic.derivative(q)-dp(q))<1e-11);
            REQUIRE(std::abs(cubic.second_derivative(q)-ddp(q))<1e-10);
            REQUIRE(std::abs(quintic.eval(q)-p(q))<1e-12);
            REQUIRE(std::abs(quintic.derivative(q)-dp(q))<1e-11);
            REQUIRE(std::abs(quintic.second_derivative(q)-ddp(q))<1e-10);
        }
}

TEST_CASE("Smooth function convergence of local one-dimensional methods","[scientific][convergence]") {
    using namespace interpolation;
    const auto f=[](double q){return std::exp(q);};
    double previous[4]={};
    const char* methods[]={"Linear","Quadratic","CubicHermite","QuinticHermite"};
    const unsigned theoretical_order[]={2,3,4,6};
    const double minimum_order[]={1.8,2.7,3.8,5.5};
    for(unsigned n:{4u,8u,16u}) {
        auto x=uniform_grid(n),y=sample(x,f);
        LinearInterpolator<double> linear(x,y);
        QuadraticInterpolator<double> quadratic(x,y);
        CubicHermiteInterpolator<double> cubic(x,y,y);
        QuinticHermiteInterpolator<double> quintic(x,y,y,y);
        const double errors[]={max_error(linear,f,n),max_error(quadratic,f,n),
                               max_error(cubic,f,n),max_error(quintic,f,n)};
        for(unsigned j=0;j<4;++j) {
            CAPTURE(n,j,errors[j],previous[j]);
            REQUIRE(std::isfinite(errors[j]));
            REQUIRE(errors[j]>0.);
            const double order=n>4 ? std::log2(previous[j]/errors[j]) : 0.;
            // Stable machine-readable measurement in the Catch2 success report.
            std::ostringstream record;
            record.imbue(std::locale::classic());
            record << std::setprecision(std::numeric_limits<double>::max_digits10)
                   << "SCIENTIFIC_CONVERGENCE," << methods[j] << ',' << n
                   << ',' << errors[j] << ',' << theoretical_order[j]
                   << ',' << minimum_order[j] << ',';
            if(n>4) record << order;
            INFO(record.str());
            if(n>4) REQUIRE(order>=minimum_order[j]);
            else REQUIRE(errors[j]>0.);
            previous[j]=errors[j];
        }
    }
}

TEST_CASE("Spline reproduction and boundary conditions on irregular grids","[scientific][spline]") {
    using namespace interpolation;
    const std::vector<double> x{-1.,-.7,.1,.4,1.3,2.};
    const auto p=[](double q){return 1.+2.*q-3.*q*q+q*q*q;};
    const auto dp=[](double q){return 2.-6.*q+3.*q*q;};
    const auto ddp=[](double q){return -6.+6.*q;};
    std::vector<double> y,z;
    for(double q:x) {y.push_back(p(q));z.push_back(1.+2.*q-3.*q*q);}
    CubicSplineInterpolator<double> clamped(x,y,dp(x.front()),dp(x.back()));
    CubicSplineInterpolator<double> nak(x,y,SplineBoundary::NotAKnot);
    QuadraticSplineInterpolator<double> quadratic(x,z,2.-6.*x.front());
    CubicSplineInterpolator<double> natural(x,y);
    REQUIRE(std::abs(natural.second_derivative(x.front()))<1e-10);
    REQUIRE(std::abs(natural.second_derivative(x.back()))<1e-10);
    for(size_t i=0;i+1<x.size();++i)
        for(double t:{0.,.23,.51,.79,1.}) {
            const double q=x[i]+t*(x[i+1]-x[i]);
            for(const auto* g:{&clamped,&nak}) {
                REQUIRE(std::abs(g->eval(q)-p(q))<1e-11);
                REQUIRE(std::abs(g->derivative(q)-dp(q))<1e-10);
                REQUIRE(std::abs(g->second_derivative(q)-ddp(q))<1e-9);
            }
            REQUIRE(std::abs(quadratic.eval(q)-(1.+2.*q-3.*q*q))<1e-11);
            REQUIRE(std::abs(quadratic.derivative(q)-(2.-6.*q))<1e-10);
            REQUIRE(std::abs(quadratic.second_derivative(q)+6.)<1e-9);
        }
    auto sx=std::make_shared<std::vector<double>>(x);
    CatmullRomInterpolator<double> catmull(sx,std::make_shared<std::vector<double>>(y));
    for(size_t i=1;i+1<x.size();++i) {
        const double left=std::nextafter(x[i],x[i-1]);
        const double right=std::nextafter(x[i],x[i+1]);
        REQUIRE(std::abs(catmull.eval(left)-catmull.eval(right))<1e-11);
        REQUIRE(std::abs(catmull.derivative(left)-catmull.derivative(right))<1e-10);
        REQUIRE(std::abs(natural.eval(left)-natural.eval(right))<1e-11);
        REQUIRE(std::abs(natural.derivative(left)-natural.derivative(right))<1e-10);
        REQUIRE(std::abs(natural.second_derivative(left)-natural.second_derivative(right))<1e-9);
    }
}

TEST_CASE("Periodic cubic spline matches endpoint derivatives","[scientific][spline]") {
    using namespace interpolation;
    const std::vector<double> x{0.,.1,.25,.5,.8,1.};
    std::vector<double> y;
    for(double q:x) y.push_back(std::sin(2.*std::acos(-1.)*q));
    y.back()=y.front();
    CubicSplineInterpolator<double> g(x,y,SplineBoundary::Periodic);
    for(size_t i=0;i<x.size();++i) REQUIRE(std::abs(g.eval(x[i])-y[i])<1e-12);
    REQUIRE(std::abs(g.derivative(x.front())-g.derivative(x.back()))<1e-10);
    REQUIRE(std::abs(g.second_derivative(x.front())-g.second_derivative(x.back()))<1e-9);
}


TEST_CASE("Linear interpolation respects absolute data perturbation bound","[scientific][conditioning]") {
    using namespace interpolation;
    auto x=std::make_shared<std::vector<double>>(std::initializer_list<double>{0.,.001,.1,.7,1.});
    auto y=sample(x,[](double q){return std::exp(q);});
    constexpr double delta=1e-6;
    auto z=std::make_shared<std::vector<double>>(*y);
    for(size_t i=0;i<z->size();++i) (*z)[i]+=i%2 ? -delta : delta;
    LinearInterpolator<double> base(x,y), perturbed(x,z);
    for(size_t i=0;i+1<x->size();++i)
        for(double t:{0.,.23,.51,.79,1.}) {
            const double q=(*x)[i]+t*((*x)[i+1]-(*x)[i]);
            const double change=perturbed.eval(q)-base.eval(q);
            const double reference=(i%2 ? -delta : delta)*(1.-2.*t);
            REQUIRE(std::abs(change-reference)<2e-15);
            REQUIRE(std::abs(change)<=delta+2e-15);
        }
}

TEST_CASE("Quadratic interpolation amplifies perturbations on clustered nodes","[scientific][conditioning]") {
    using namespace interpolation;
    for(double h:{.1,.01,.001,.0001}) {
        auto x=std::make_shared<std::vector<double>>(std::initializer_list<double>{0.,h,1.});
        constexpr double q=.5, delta=1e-6;
        const double weights[]={ (q-h)*(q-1.)/h,
                                 q*(q-1.)/(h*(h-1.)),
                                 q*(q-h)/(1.-h) };
        auto y=std::make_shared<std::vector<double>>(3,0.);
        for(size_t i=0;i<3;++i) (*y)[i]=std::copysign(delta,weights[i]);
        QuadraticInterpolator<double> g(x,y);
        const double lebesgue=std::abs(weights[0])+std::abs(weights[1])+std::abs(weights[2]);
        const double measured=std::abs(g.eval(q))/delta;
        CAPTURE(h,lebesgue,measured);
        REQUIRE(std::isfinite(measured));
        REQUIRE(std::abs(measured-lebesgue)<=1e-12*lebesgue);
        std::ostringstream record;
        record.imbue(std::locale::classic());
        record << std::setprecision(std::numeric_limits<double>::max_digits10)
               << "SCIENTIFIC_CONDITIONING," << h << ',' << lebesgue << ',' << measured;
        INFO(record.str());
        REQUIRE(measured>1.);
    }
}


TEST_CASE("Linear interpolation is invariant under extreme coordinate scaling","[scientific][robustness]") {
    using namespace interpolation;
    // Powers of two make the transformed nodes and probes exactly representable.
    for(int exponent:{-500,-250,0,250,500}) {
        const double scale=std::ldexp(1.,exponent);
        auto x=std::make_shared<std::vector<double>>(std::initializer_list<double>{
            -scale,0.,scale,2.*scale});
        auto y=std::make_shared<std::vector<double>>(std::initializer_list<double>{
            -1.,1.,3.,5.});
        LinearInterpolator<double> g(x,y);
        for(double t:{-1.,-.75,-.25,0.,.25,.75,1.,1.5,2.}) {
            const double q=t*scale;
            CAPTURE(exponent,t);
            REQUIRE(std::abs(g.eval(q)-(1.+2.*t))<1e-12);
            const double normalized=g.derivative(q)*scale;
            REQUIRE(std::isfinite(normalized));
            REQUIRE(std::abs(normalized-2.)<1e-12);
        }
    }
}

TEST_CASE("Linear interpolation rejects nonrepresentable interval width","[scientific][robustness]") {
    using namespace interpolation;
    const double m=std::numeric_limits<double>::max();
    auto x=std::make_shared<std::vector<double>>(std::initializer_list<double>{-m,m});
    auto y=std::make_shared<std::vector<double>>(std::initializer_list<double>{-1.,1.});
    // Finite knots alone are insufficient: IntervalSearch requires finite widths.
    REQUIRE_THROWS_AS(LinearInterpolator<double>(x,y), std::runtime_error);
}


TEST_CASE("Cubic spline convergence with compatible boundary conditions","[scientific][spline][convergence]") {
    using namespace interpolation;
    const auto f=[](double q){return std::exp(q);};
    const double pi=std::acos(-1.);
    const auto periodic=[pi](double q){return std::cos(2.*pi*q);};
    const auto natural=[pi](double q){return std::sin(pi*q);};
    const char* methods[]={"ClampedSpline","NotAKnotSpline","NaturalSpline","PeriodicSpline"};
    double previous[4]={};
    for(unsigned n:{8u,16u,32u}) {
        auto x=uniform_grid(n);
        auto y=sample(x,f), p=sample(x,periodic), z=sample(x,natural);
        p->back()=p->front();
        z->front()=z->back()=0.;
        CubicSplineInterpolator<double> clamped(*x,*y,1.,std::exp(1.));
        CubicSplineInterpolator<double> nak(*x,*y,SplineBoundary::NotAKnot);
        CubicSplineInterpolator<double> nat(*x,*z);
        CubicSplineInterpolator<double> per(*x,*p,SplineBoundary::Periodic);
        const double errors[]={max_error(clamped,f,n),max_error(nak,f,n),
                               max_error(nat,natural,n),max_error(per,periodic,n)};
        for(unsigned j=0;j<4;++j) {
            CAPTURE(n,j,errors[j],previous[j]);
            REQUIRE(errors[j]>0.);
            const double order=n>8 ? std::log2(previous[j]/errors[j]) : 0.;
            std::ostringstream record;
            record.imbue(std::locale::classic());
            record << std::setprecision(std::numeric_limits<double>::max_digits10)
                   << "SCIENTIFIC_CONVERGENCE," << methods[j] << ',' << n
                   << ',' << errors[j] << ",4,3.5,";
            if(n>8) record << order;
            INFO(record.str());
            if(n>8) REQUIRE(order>=3.5);
            else REQUIRE(errors[j]>0.);
            previous[j]=errors[j];
        }
    }
}


TEST_CASE("Spline tridiagonal solver reproduces a known solution and rejects invalid pivots","[scientific][spline][robustness]") {
    using namespace interpolation;
    const std::vector<double> a{0.,-1.,-1.}, b{4.,4.,4.}, c{-1.,-1.,0.};
    const auto solution=core::spline_tridiagonal(a,b,c,std::vector<double>{2.,4.,10.});
    for(size_t i=0;i<3;++i) REQUIRE(std::abs(solution[i]-double(i+1))<1e-14);
    REQUIRE_THROWS_AS(core::spline_tridiagonal(a,{0.,4.,4.},c,std::vector<double>{2.,4.,10.}),std::runtime_error);
    REQUIRE_THROWS_AS(core::spline_tridiagonal(a,{1.,1.,4.},c,std::vector<double>{2.,4.,10.}),std::runtime_error);
    REQUIRE_THROWS_AS(core::spline_tridiagonal(a,{std::numeric_limits<double>::infinity(),4.,4.},c,std::vector<double>{2.,4.,10.}),std::runtime_error);
}

TEST_CASE("Cubic splines reject nonrepresentable knot intervals","[scientific][spline][robustness]") {
    using namespace interpolation;
    const double m=std::numeric_limits<double>::max();
    const double tiny=std::numeric_limits<double>::min()/16.;
    const std::vector<double> y{0.,1.,2.};
    REQUIRE_THROWS_AS(CubicSplineInterpolator<double>(std::vector<double>{-m,m/2,m},y),std::runtime_error);
    REQUIRE_THROWS_AS(CubicSplineInterpolator<double>(std::vector<double>{0.,tiny,1.},y),std::runtime_error);
}
