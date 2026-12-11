#include <interpolation.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
using namespace interpolation;
using Catch::Approx;

template<size_t N,unsigned P>
void check_simplex_polynomial() {
    using I=SimplexLagrangeInterpolator<double,N,P>;
    typename I::Basis basis;
    std::vector<typename I::Point> vertices(N+1);
    for(size_t d=0;d<N;++d) vertices[d+1][d]=2.+d;
    typename I::Cell cell{};
    for(size_t d=0;d<=N;++d) cell[d]=d;
    typename I::NodalCell nodes;
    std::vector<double> values;
    for(const auto& a:basis.indices()) {
        double s=1;
        for(size_t d=0;d<N;++d) s+=(d+1)*(2.+d)*a[d+1]/P;
        nodes.push_back(values.size());
        values.push_back(std::pow(s,int(P)));
    }
    I i(vertices,{cell},{nodes},values);
    for(size_t j=0;j<basis.size();++j) {
        typename I::Point p{};
        for(size_t d=0;d<N;++d) p[d]=(2.+d)*basis.indices()[j][d+1]/P;
        CHECK(i.eval(p)==Approx(values[j]).margin(1e-10));
    }
    typename I::Point p{};p.fill(.1);
    double s=1;for(size_t d=0;d<N;++d) s+=(d+1)*p[d];
    CHECK(i.eval(p)==Approx(std::pow(s,int(P))));
    auto g=i.gradient(p);
    for(size_t d=0;d<N;++d)
        CHECK(g[d]==Approx(P*(d+1)*std::pow(s,int(P)-1)));
    p.fill(-1);
    CHECK_THROWS(i.eval(p));
    I e(vertices,{cell},{nodes},values,ExtrapolationMode::Polynomial);
    s=1;for(size_t d=0;d<N;++d) s+=(d+1)*p[d];
    CHECK(e.eval(p)==Approx(std::pow(s,int(P))).margin(1e-9));
    nodes.pop_back();
    CHECK_THROWS((I(vertices,{cell},{nodes},values)));
}
TEST_CASE("Higher order simplex Lagrange reproduces total-degree polynomials") {
    check_simplex_polynomial<1,3>();
    check_simplex_polynomial<2,2>();
    check_simplex_polynomial<2,3>();
    check_simplex_polynomial<3,2>();
    check_simplex_polynomial<3,3>();
    check_simplex_polynomial<4,2>();
}
TEST_CASE("Simplex basis partition of unity and cardinality") {
    core::SimplexLagrangeBasis<3,3> b;
    REQUIRE(b.size()==20);
    for(size_t j=0;j<b.size();++j) {
        std::array<double,4> l{};
        for(size_t d=0;d<4;++d) l[d]=b.indices()[j][d]/3.;
        for(size_t k=0;k<b.size();++k)
            CHECK(b.weight(k,l)==Approx(j==k?1.:0.).margin(1e-12));
    }
    std::array<double,4> l{{.1,.2,.3,.4}},dl{{-1,1,0,0}};
    double s=0,d=0;
    for(size_t k=0;k<b.size();++k) {s+=b.weight(k,l);d+=b.weight(k,l,&dl);}
    CHECK(s==Approx(1));CHECK(d==Approx(0).margin(1e-12));
}
TEST_CASE("Quadratic triangles share edge values with reversed orientation") {
    using I=QuadraticTriangleInterpolator<double>;
    // Basis order: 200,110,101,020,011,002.
    I i({{{0,0}},{{1,0}},{{0,1}},{{1,1}}},
        {{{0,1,2}},{{3,2,1}}},
        {{0,4,5,1,6,2},{3,7,8,2,6,1}},
        {0,1,2,4,.25,.5,.75,2.25,2.5});
    CHECK(i.eval({{.5,.5}})==Approx(.75));
    CHECK(i.eval({{.5,.5-1e-9}})==Approx(.75).margin(1e-7));
    CHECK(i.eval({{.5,.5+1e-9}})==Approx(.75).margin(1e-7));
}
