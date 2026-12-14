#include "interpolation.hpp"
#include <tracy/Tracy.hpp>
#include <cmath>
#include <iostream>
#include <memory>
#include <vector>

int main() {
    using namespace interpolation;
    constexpr int n = 4097;
    constexpr int count = 16384;
    auto x = std::make_shared<std::vector<double>>();
    auto y = std::make_shared<std::vector<double>>();
    std::vector<double> queries(count), output(count);
    {
        ZoneScopedN("Prepare affine samples");
        for (int i=0; i<n; ++i) {
            x->push_back(i/4096.0);
            y->push_back(2*x->back()+1);
        }
        for (int i=0; i<count; ++i)
            queries[i]=i/16384.0;
    }
    std::unique_ptr<LinearInterpolator<double>> interp;
    {
        ZoneScopedN("Construct linear interpolator");
        interp.reset(new LinearInterpolator<double>(x,y));
    }
    BinarySearchInterval binary(x);
    LinearCachedIntervalSearch cached(x);
    UniformGridIntervalSearch uniform(x);
    long long checksum=0;
    {
        ZoneScopedN("Binary interval search");
        for (double q:queries) checksum+=binary.find(q);
    }
    {
        ZoneScopedN("Cached interval search");
        for (double q:queries) checksum+=cached.find(q);
    }
    {
        ZoneScopedN("Uniform interval search");
        for (double q:queries) checksum+=uniform.find(q);
    }
    double sum=0;
    {
        ZoneScopedN("Scalar linear evaluation");
        for (double q:queries) sum+=interp->eval(q);
    }
    {
        ZoneScopedN("Batch linear evaluation");
        interp->eval_batch(queries.data(),count,output.data());
    }
    FrameMark;
    // Keep workloads observable and verify the affine reference independently.
    long long expected=0;
    double reference=0;
    for (int i=0;i<count;++i) {
        expected+=3*(i/4);
        reference+=2*queries[i]+1;
        if (std::abs(output[i]-(2*queries[i]+1))>1e-12) return 1;
    }
    std::cout << "Search checksum: " << checksum << ", scalar sum: " << sum << '\n';
    return checksum==expected && std::abs(sum-reference)<1e-9 ? 0 : 1;
}
