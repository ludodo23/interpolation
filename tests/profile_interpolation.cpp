#include "interpolation.hpp"
#include <tracy/Tracy.hpp>
#include <cmath>
#include <chrono>
#include <thread>
#include <string>
#include <limits>
#include <iostream>
#include <memory>
#include <vector>

static int run_workload() {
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
    return checksum==expected && std::abs(sum-reference)<1e-9 ? 0 : 1;
}

int main(int argc, char** argv) {
    using Clock = std::chrono::steady_clock;
    bool wait = false;
    unsigned long long iterations = 1, duration = 0;
    bool explicit_iterations = false;
    auto parse_positive = [](const std::string& value) {
        if (value.empty() || value.find_first_not_of("0123456789") != std::string::npos)
            throw std::invalid_argument("expected a positive integer");
        auto n = std::stoull(value);
        if (!n) throw std::invalid_argument("expected a positive integer");
        return n;
    };
    try {
        for (int i=1; i<argc; ++i) {
            const std::string arg=argv[i];
            if (arg=="--help") {
                std::cout << "Usage: profile_interpolation [--wait-for-profiler] "
                             "[--iterations N] [--duration SECONDS]\n";
                return 0;
            }
            if (arg=="--wait-for-profiler") wait=true;
            else if (arg=="--iterations" && i+1<argc) {
                iterations=parse_positive(argv[++i]);
                explicit_iterations=true;
            } else if (arg=="--duration" && i+1<argc) {
                duration=parse_positive(argv[++i]);
                if (duration>86400) throw std::invalid_argument("duration exceeds 86400 seconds");
            } else throw std::invalid_argument("unknown or incomplete option: "+arg);
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 2;
    }
    if (wait) {
        std::cout << "Waiting for Tracy connection..." << std::endl;
        while (!TracyIsConnected)
            std::this_thread::sleep_for(std::chrono::milliseconds(100));
    }
    const auto start=Clock::now();
    unsigned long long completed=0;
    do {
        if (run_workload()!=0) {
            std::cerr << "Affine reference validation failed\n";
            return 1;
        }
        ++completed;
        if (wait && !TracyIsConnected) break;
        if ((explicit_iterations || !duration) && completed>=iterations) break;
    } while (!duration || Clock::now()-start<std::chrono::seconds(duration));
    std::cout << "Validated workloads: " << completed << '\n';
    return 0;
}
