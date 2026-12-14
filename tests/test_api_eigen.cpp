#include "interpolation.hpp"
#include <catch2/catch_test_macros.hpp>

#if defined(INTERPOLATION_WITH_EIGEN) && INTERPOLATION_WITH_EIGEN
namespace {
template<class V>
void check_vector_1d() {
    using namespace interpolation;
    V a, b, slope, zero;
    a.resize(2); b.resize(2); slope.resize(2); zero.resize(2);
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
namespace {
template<class V>
void check_vector_nd() {
    using namespace interpolation;
    V a, dx, dy;
    a.resize(2); dx.resize(2); dy.resize(2);
    a << 1.,2.; dx << 2.,-3.; dy << -1.,4.;
    const auto value = [&](double x,double y)->V { return a+dx*x+dy*y; };
    const std::array<std::vector<double>,2> axes{{{0,1,2,3,4},{0,1,2,3,4}}};
    std::vector<V> values;
    for(double x:axes[0]) for(double y:axes[1]) values.push_back(value(x,y));
    const std::array<double,2> p{{0.25,0.75}};
    const V expected=value(p[0],p[1]);
    MultilinearInterpolator<V,2> linear(axes,values);
    TensorLagrangeInterpolator<V,2,2> lagrange(axes,values);
    auto hermite=TensorHermiteInterpolator<V,2,1>::from_values(axes,values);
    auto quintic=TensorHermiteInterpolator<V,2,2>::from_values(axes,values);
    RectilinearSimplexInterpolator<V,2> simplex(axes,values);
    TensorBSplineInterpolator<V,2> bs({{{0,0,1,2,3,4,4},{0,0,1,2,3,4,4}}},{{1,1}},values);
    const auto check=[&](const auto& f) {
        REQUIRE((f.eval(p)-expected).norm()<1e-10);
        REQUIRE((f.derivative(p,0)-dx).norm()<1e-10);
        REQUIRE((f.derivative(p,1)-dy).norm()<1e-10);
    };
    check(linear); check(lagrange); check(hermite); check(quintic); check(simplex); check(bs);
    const auto batch=[&](const auto& g) {
        const std::array<double,2> points[] = {p, {{1.5,2.5}}};
        V out[2];
        REQUIRE_NOTHROW(g.eval_batch(nullptr,0,nullptr));
        REQUIRE_THROWS(g.eval_batch(nullptr,1,out));
        REQUIRE_THROWS(g.eval_batch(points,1,nullptr));
        g.eval_batch(points,2,out);
        for(size_t i=0;i<2;++i)
            REQUIRE((out[i]-value(points[i][0],points[i][1])).norm()<1e-10);
    };
    batch(linear); batch(lagrange); batch(hermite); batch(quintic);
    Eigen::MatrixXd coeff(2,2);
    coeff.row(0)=value(1,0).transpose();
    coeff.row(1)=dx.transpose();
    PiecewiseChebyshevInterpolator<V> cheb({0,2},{coeff},a);
    REQUIRE((cheb.eval(0.25)-value(0.25,0)).norm()<1e-10);
    REQUIRE((cheb.derivative(0.25)-dx).norm()<1e-10);
    const double queries[]={0.25,1.5};
    V out[2];
    REQUIRE_NOTHROW(cheb.eval_batch(nullptr,0,nullptr));
    REQUIRE_THROWS(cheb.eval_batch(queries,-1,out));
    REQUIRE_THROWS(cheb.eval_batch(nullptr,1,out));
    REQUIRE_THROWS(cheb.eval_batch(queries,1,nullptr));
    cheb.eval_batch(queries,2,out);
    for(size_t i=0;i<2;++i)
        REQUIRE((out[i]-value(queries[i],0)).norm()<1e-10);
}
}
TEST_CASE("Eigen vector values in tensor and Chebyshev families", "[api][eigen]") {
    check_vector_nd<Eigen::Vector2d>();
    check_vector_nd<Eigen::VectorXd>();
}
namespace {
template<class V>
void check_vector_scattered() {
    using namespace interpolation;
    using P=std::array<double,2>;
    V a,dx,dy;
    a.resize(2); dx.resize(2); dy.resize(2);
    a<<1.,2.; dx<<2.,-3.; dy<<-1.,4.;
    const auto f=[&](const P& p)->V {return a+dx*p[0]+dy*p[1];};
    const std::vector<P> vertices{{{0,0}},{{1,0}},{{0,1}}};
    const std::vector<V> values{f(vertices[0]),f(vertices[1]),f(vertices[2])};
    const P p{{0.25,0.25}};
    SimplexInterpolator<V,2> simplex(vertices,{{{0,1,2}}},values);
    REQUIRE((simplex.eval(p)-f(p)).norm()<1e-10);
    REQUIRE((simplex.derivative(p,0)-dx).norm()<1e-10);
    const std::vector<V> nodes{values[0],f(P{{0.5,0}}),f(P{{0,0.5}}),
                               values[1],f(P{{0.5,0.5}}),values[2]};
    SimplexLagrangeInterpolator<V,2,2> quadratic(vertices,{{{0,1,2}}},{{{0,1,2,3,4,5}}},nodes);
    REQUIRE((quadratic.eval(p)-f(p)).norm()<1e-10);
    IDWInterpolator<V,2> idw(vertices,values);
    auto rbf=RBFInterpolator<V,2>::fit(vertices,values);
    V out[3];
    REQUIRE_NOTHROW(idw.eval_batch(nullptr,0,nullptr));
    REQUIRE_THROWS(idw.eval_batch(nullptr,1,out));
    REQUIRE_THROWS(idw.eval_batch(vertices.data(),1,nullptr));
    idw.eval_batch(vertices.data(),vertices.size(),out);
    for(size_t i=0;i<vertices.size();++i)
        REQUIRE((out[i]-values[i]).norm()<1e-10);
    for(size_t i=0;i<vertices.size();++i) {
        REQUIRE((idw.eval(vertices[i])-values[i]).norm()<1e-10);
        REQUIRE((rbf.eval(vertices[i])-values[i]).norm()<1e-10);
    }
    const P lo{{0,0}},hi{{1,1}};
    using Sparse=SparseGridInterpolator<V,2>;
    auto grid=std::make_shared<typename Sparse::Grid>(lo,hi,2);
    auto sparse=Sparse::from_function(grid,f);
    REQUIRE((sparse.eval(p)-f(p)).norm()<1e-10);
    using Adaptive=AdaptiveSparseGridInterpolator<V,2>;
    auto adaptive=Adaptive::from_function(lo,hi,f,[](const V& v){return v.norm();});
    REQUIRE((adaptive.eval(p)-f(p)).norm()<1e-10);
}
}
TEST_CASE("Eigen vector values in scattered and sparse families", "[api][eigen]") {
    check_vector_scattered<Eigen::Vector2d>();
    check_vector_scattered<Eigen::VectorXd>();
}
TEST_CASE("Eigen three-component values and anisotropic tensor derivatives", "[api][eigen]") {
    using namespace interpolation;
    using V=Eigen::Vector3d;
    using P=std::array<double,3>;
    const V a(1,2,3), dx(2,-3,1), dy(-1,4,2), dz(3,1,-2);
    const auto f=[&](const P& p)->V {return a+dx*p[0]+dy*p[1]+dz*p[2];};
    const std::array<std::vector<double>,3> axes{{{0,1,2,3,4},{0,1,2,3,4},{0,1,2,3,4}}};
    std::vector<V> values;
    for(double x:axes[0]) for(double y:axes[1]) for(double z:axes[2])
        values.push_back(f(P{{x,y,z}}));
    const P p{{0.25,0.5,0.75}};
    MultilinearInterpolator<V,3> linear(axes,values);
    AnisotropicTensorLagrangeInterpolator<V,2,3,1> anisotropic(axes,values);
    TensorLagrangeInterpolator<V,3,3> cubic(axes,values);
    auto hermite=TensorHermiteInterpolator<V,3,1>::from_values(axes,values);
    auto quintic=TensorHermiteInterpolator<V,3,2>::from_values(axes,values);
    const auto check=[&](const auto& g) {
        REQUIRE((g.eval(p)-f(p)).norm()<1e-10);
        REQUIRE((g.derivative(p,0)-dx).norm()<1e-10);
        REQUIRE((g.derivative(p,1)-dy).norm()<1e-10);
        REQUIRE((g.derivative(p,2)-dz).norm()<1e-10);
    };
    check(linear); check(anisotropic); check(cubic); check(hermite); check(quintic);
    REQUIRE((dx*2.0-2.0*dx).norm()==0.0);
    const std::vector<P> vertices{{{0,0,0}},{{1,0,0}},{{0,1,0}},{{0,0,1}}};
    SimplexInterpolator<V,3> tetra(vertices,{{{0,1,2,3}}},
        {f(vertices[0]),f(vertices[1]),f(vertices[2]),f(vertices[3])});
    REQUIRE((tetra.eval(P{{0.1,0.2,0.3}})-f(P{{0.1,0.2,0.3}})).norm()<1e-10);
}
namespace {
template<size_t N,unsigned Degree>
void check_simplex_vector_degree() {
    using namespace interpolation;
    using V=Eigen::Vector3d;
    using F=SimplexLagrangeInterpolator<V,N,Degree>;
    using P=typename F::Point;
    std::vector<P> vertices(N+1,P{});
    typename F::Cell cell{};
    for(size_t i=0;i<=N;++i) {
        cell[i]=i;
        if(i) vertices[i][i-1]=1.;
    }
    const auto f=[](const P& p)->V {
        V v(1.,2.,3.);
        for(size_t i=0;i<N;++i) v+=V(2.,-3.,4.)*(double(i+1)*p[i]);
        return v;
    };
    // Independent descending barycentric composition enumeration.
    std::vector<V> values;
    typename F::NodalCell nodes;
    std::array<unsigned,N+1> alpha{};
    const auto enumerate=[&](const auto& self,size_t d,unsigned remaining)->void {
        if(d==N) {
            alpha[d]=remaining;
            P p{};
            for(size_t i=0;i<N;++i) p[i]=double(alpha[i+1])/Degree;
            nodes.push_back(values.size()); values.push_back(f(p));
            return;
        }
        for(unsigned k=remaining;;--k) {
            alpha[d]=k; self(self,d+1,remaining-k);
            if(k==0) break;
        }
    };
    enumerate(enumerate,0,Degree);
    F g(vertices,{cell},{nodes},values);
    P p{}; p.fill(0.1);
    REQUIRE((g.eval(p)-f(p)).norm()<1e-10);
    for(size_t i=0;i<N;++i)
        REQUIRE((g.derivative(p,i)-V(2.,-3.,4.)*double(i+1)).norm()<1e-10);
}
}
TEST_CASE("Eigen values in higher order simplices", "[api][eigen]") {
    check_simplex_vector_degree<2,3>();
    check_simplex_vector_degree<3,2>();
    check_simplex_vector_degree<3,3>();
}
namespace {
template<class V>
void check_mixed_vector_derivatives() {
    using namespace interpolation;
    using P=std::array<double,2>;
    V a,b,c,d;
    a.resize(2); b.resize(2); c.resize(2); d.resize(2);
    a<<1.,2.; b<<2.,-3.; c<<-1.,4.; d<<3.,-2.;
    const auto f=[&](double x,double y)->V {return a+b*x+c*y+d*x*y;};
    const std::array<std::vector<double>,2> axes{{{0,1,2,3,4},{0,1,2,3,4}}};
    std::vector<V> values;
    for(double x:axes[0]) for(double y:axes[1]) values.push_back(f(x,y));
    TensorLagrangeInterpolator<V,2,2> lagrange(axes,values);
    auto cubic=TensorHermiteInterpolator<V,2,1>::from_values(axes,values);
    auto quintic=TensorHermiteInterpolator<V,2,2>::from_values(axes,values);
    TensorBSplineInterpolator<V,2> bs({{{0,0,1,2,3,4,4},{0,0,1,2,3,4,4}}},{{1,1}},values);
    const auto check=[&](const auto& g) {
        for(const P p : {P{{0.25,0.75}},P{{1.5,2.25}},P{{3.5,3.75}}}) {
            REQUIRE((g.eval(p)-f(p[0],p[1])).norm()<1e-10);
            REQUIRE((g.second_derivative(p,0,1)-d).norm()<1e-10);
            REQUIRE((g.second_derivative(p,1,0)-d).norm()<1e-10);
            REQUIRE(g.second_derivative(p,0,0).norm()<1e-10);
            REQUIRE(g.second_derivative(p,1,1).norm()<1e-10);
            REQUIRE((g.partial(p,{{1,1}})-d).norm()<1e-10);
        }
    };
    check(lagrange); check(cubic); check(quintic); check(bs);
}
}
TEST_CASE("Eigen mixed tensor derivatives reproduce bilinear vector fields", "[api][eigen]") {
    check_mixed_vector_derivatives<Eigen::Vector2d>();
    check_mixed_vector_derivatives<Eigen::VectorXd>();
}
#endif
