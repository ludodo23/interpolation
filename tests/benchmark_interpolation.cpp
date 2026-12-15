#include <interpolation.hpp>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using namespace interpolation;
using Clock = std::chrono::steady_clock;
using Samples = std::shared_ptr<const std::vector<double>>;

struct Workload {
    Samples x, y;
    std::vector<double> queries;
    std::vector<int> expected;
};

Workload make_workload(int n, int count, bool uniform, const std::string& order) {
    auto x = std::make_shared<std::vector<double>>();
    auto y = std::make_shared<std::vector<double>>();
    for (int i=0; i<n; ++i) {
        const double t=double(i)/(n-1);
        x->push_back(uniform?t:t*(1+t)/2);
        y->push_back(1+2*x->back());
    }
    Workload w{x,y,{},{}};
    for (int i=0; i<count; ++i)
        w.queries.push_back(double(i)/(count-1));
    if (order=="descending") std::reverse(w.queries.begin(),w.queries.end());
    if (order=="shuffled") {
        std::mt19937 rng(19001);
        // Explicit Fisher-Yates with rejection sampling, independent of std::shuffle.
        for (unsigned i=unsigned(w.queries.size()-1); i>0; --i) {
            const unsigned bound=i+1;
            const auto limit=(std::uint64_t(1)<<32)/bound*bound;
            std::uint64_t r;
            do { r=rng(); } while(r>=limit);
            std::swap(w.queries[i],w.queries[std::size_t(r%bound)]);
        }
    }
    for (double q:w.queries) {
        // Independent bracket oracle: lower_bound, with right-hand knot convention.
        auto it=std::lower_bound(x->begin(),x->end(),q);
        int k=int(it-x->begin());
        if (it==x->end() || *it!=q) --k;
        w.expected.push_back(std::max(0,std::min(n-2,k)));
    }
    return w;
}

template<class Run,class Verify>
void measure(const std::string& grid,const std::string& order,int n,int count,
             const char* strategy,const char* operation,int repetitions,int units,
             Run run,Verify verify) {
    run(); verify();
    std::vector<double> times;
    for(int r=0;r<repetitions;++r) {
        const auto start=Clock::now();
        run();
        const auto stop=Clock::now();
        verify();
        times.push_back(std::chrono::duration<double,std::nano>(stop-start).count()/units);
    }
    std::sort(times.begin(),times.end());
    std::cout<<grid<<','<<order<<','<<n<<','<<count<<','<<strategy<<','<<operation
             <<','<<repetitions<<','<<times[times.size()/2]<<','<<times.front()
             <<','<<times.back()<<'\n';
}

template<class Search>
void benchmark(const Workload& w,const std::string& grid,const std::string& order,
               const char* name,int reps) {
    const int n=int(w.x->size()), count=int(w.queries.size());
    std::vector<std::shared_ptr<IntervalSearch>> constructed(32);
    measure(grid,order,n,count,name,"construct_search",reps,32,[&]{
        for(auto& p:constructed) p=std::make_shared<Search>(w.x);
    },[&]{
        for(auto& p:constructed) {
            if(p->find(0)!=0 || p->find(1)!=n-2) throw std::runtime_error("construction");
            p.reset();
        }
    });
    auto search=std::make_shared<Search>(w.x);
    // Check every knot and its adjacent representable coordinates outside timing.
    for (int i=0;i<n;++i) {
        const double x=(*w.x)[i];
        if(search->find(x)!=std::min(i,n-2) ||
           search->find(std::nextafter(x,-1.0))!=std::max(0,i-1) ||
           search->find(std::nextafter(x,2.0))!=std::min(i,n-2))
            throw std::runtime_error("knot boundary mismatch");
    }
    std::vector<int> indices(count);
    measure(grid,order,n,count,name,"find",reps,count,[&]{
        for(int i=0;i<count;++i) indices[i]=search->find(w.queries[i]);
    },[&]{if(indices!=w.expected) throw std::runtime_error("interval mismatch");});
    LinearInterpolator<double> interp(w.y,search);
    std::vector<double> output(count);
    auto verify=[&]{
        for(int i=0;i<count;++i)
            if(!std::isfinite(output[i]) || std::abs(output[i]-(1+2*w.queries[i]))>1e-12)
                throw std::runtime_error("evaluation mismatch");
    };
    measure(grid,order,n,count,name,"scalar",reps,count,[&]{
        for(int i=0;i<count;++i) output[i]=interp.eval(w.queries[i]);
    },verify);
    measure(grid,order,n,count,name,"batch",reps,count,[&]{
        interp.eval_batch(w.queries.data(),count,output.data());
    },verify);
}
}

int main(int argc,char** argv) {
    try {
        const bool smoke=argc==2 && std::string(argv[1])=="--smoke";
        if(argc!=1 && !smoke) throw std::invalid_argument("usage: benchmark_interpolation [--smoke]");
        std::cout<<std::setprecision(17)
                 <<"grid,order,knots,queries,strategy,operation,repetitions,median_ns,min_ns,max_ns\n";
        for(int n:smoke?std::vector<int>{17}:std::vector<int>{65,1025,4097})
            for(int count:smoke?std::vector<int>{33}:std::vector<int>{1025,16385})
                for(bool uniform:{true,false})
                    for(const std::string order:{"ascending","descending","shuffled"}) {
                        const auto w=make_workload(n,count,uniform,order);
                        const std::string grid=uniform?"uniform":"nonuniform";
                        const int reps=smoke?3:9;
                        benchmark<BinarySearchInterval>(w,grid,order,"binary",reps);
                        benchmark<LinearCachedIntervalSearch>(w,grid,order,"cached",reps);
                        if(uniform) benchmark<UniformGridIntervalSearch>(w,grid,order,"uniform",reps);
                    }
        return 0;
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
