#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <interpolation.hpp>
using Catch::Approx;
using namespace interpolation;
TEST_CASE("Shared Hermite basis matches endpoint derivative data", "[hermite]") {
    for(unsigned order=0;order<=2;++order) {
        for(double t : {0.0,1.0}) {
            auto w=core::hermite_weights<2>(t,0.125,order);
            for(size_t j=0;j<w.size();++j)
                REQUIRE(w[j]==Approx(j==size_t(t)*3+order ? 1.0 : 0.0).margin(1e-12));
        }
    }
    REQUIRE_THROWS(core::hermite_weights<1>(0.5,0.0,0));
    REQUIRE_THROWS(core::hermite_weights<2>(0.5,1.0,3));
}
TEST_CASE("Catmull-Rom reproduces affine data on nonuniform knots", "[hermite]") {
    auto x=std::make_shared<const std::vector<double>>(std::vector<double>{-2,-0.1,0.2,3});
    auto y=std::make_shared<std::vector<double>>();
    for(double z:*x) y->push_back(2*z+3);
    CatmullRomInterpolator<double> m(x,y,ExtrapolationMode::Linear);
    for(int i=-30;i<=40;++i) {
        double z=i/10.0;
        REQUIRE(m.eval(z)==Approx(2*z+3).margin(1e-12));
    }
}
