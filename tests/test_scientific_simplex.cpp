#include "interpolation.hpp"
#include <catch2/catch_test_macros.hpp>
#include <cmath>

TEST_CASE("Quadratic triangle reproduces a nonseparable polynomial","[scientific][simplex]") {
    using namespace interpolation;
    using G=SimplexLagrangeInterpolator<double,2,2>;
    const std::vector<G::Point> vertices{{{1,2}},{{3,2}},{{2,5}}};
    const std::vector<G::Point> nodes{{{1,2}},{{2,2}},{{1.5,3.5}},{{3,2}},{{2.5,3.5}},{{2,5}}};
    const auto f=[](double x,double y){return 1+2*x-3*y+x*x+2*x*y-4*y*y;};
    std::vector<double> values;
    for(const auto& p:nodes) values.push_back(f(p[0],p[1]));
    G g(vertices,{{{0,1,2}}},{{{0,1,2,3,4,5}}},values);
    for(unsigned i=0;i<=8;++i)
        for(unsigned j=0;j<=8-i;++j) {
            const double a=double(i)/8,b=double(j)/8;
            const G::Point p{{1+2*a+b,2+3*b}};
            const double x=p[0],y=p[1];
            REQUIRE(std::abs(g.eval(p)-f(x,y))<1e-10);
            REQUIRE(std::abs(g.derivative(p,0)-(2+2*x+2*y))<1e-10);
            REQUIRE(std::abs(g.derivative(p,1)-(-3+2*x-8*y))<1e-10);
        }
}

TEST_CASE("Affine field is reproduced across adjacent triangles and rectilinear simplices","[scientific][simplex]") {
    using namespace interpolation;
    using G=SimplexInterpolator<double,2>;
    const std::vector<G::Point> vertices{{{0,0}},{{2,0}},{{0,3}},{{2,3}}};
    const auto f=[](double x,double y){return 1+2*x-3*y;};
    std::vector<double> values;
    for(const auto& p:vertices) values.push_back(f(p[0],p[1]));
    G mesh(vertices,{{{0,1,3}},{{0,3,2}}},values);
    const std::array<std::vector<double>,2> axes{{{0,.4,2},{0,1.1,3}}};
    std::vector<double> grid_values;
    for(double x:axes[0]) for(double y:axes[1]) grid_values.push_back(f(x,y));
    RectilinearSimplexInterpolator<double,2> grid(axes,grid_values);
    for(unsigned i=0;i<=8;++i)
        for(unsigned j=0;j<=8;++j) {
            const G::Point p{{double(i)/4,3.*j/8}};
            REQUIRE(std::abs(mesh.eval(p)-f(p[0],p[1]))<1e-11);
            REQUIRE(std::abs(mesh.derivative(p,0)-2)<1e-11);
            REQUIRE(std::abs(mesh.derivative(p,1)+3)<1e-11);
            REQUIRE(std::abs(grid.eval(p)-f(p[0],p[1]))<1e-11);
            REQUIRE(std::abs(grid.derivative(p,0)-2)<1e-11);
            REQUIRE(std::abs(grid.derivative(p,1)+3)<1e-11);
        }
}
