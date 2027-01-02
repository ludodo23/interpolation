#pragma once
#include <cstddef>
#include <atomic>
#include <array>
#include <tuple>
#include <type_traits>

#include <vector>
#include <memory>
#include <algorithm>
#include <cassert>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <limits>
#include <functional>
#include <utility>

#ifndef INTERP_ERROR
#define INTERP_ERROR(msg) throw std::runtime_error(msg)
#endif

#if defined(INTERPOLATION_ENABLE_TRACY) && INTERPOLATION_ENABLE_TRACY
#include <tracy/Tracy.hpp>
#define INTERPOLATION_DETAIL_ZONE(name) ZoneScopedN(name)
#else
#define INTERPOLATION_DETAIL_ZONE(name) ((void)0)
#endif

namespace interpolation {

namespace core {
// Validate once per batch; empty batches may use null pointers.
template<typename Point,typename Count,typename T>
inline void validate_batch(const Point* points,Count n,T* out) {
    if(n < Count(0) || (n != Count(0) && (!points || !out)))
        INTERP_ERROR("Interpolator: invalid batch arguments");
}

template<typename T>
constexpr T affine_combination(const T& a,const T& b,double t) {
    return a*(1.0-t)+b*t;
}
constexpr double affine_combination(const double& a,const double& b,double t) {
    return t==0.0 || a==b ? a : t==1.0 ? b :
        ((a>=0.0 && b>=0.0) || (a<=0.0 && b<=0.0))
        ? a+(b-a)*t : a*(1.0-t)+b*t;
}

// Finite coordinates and positive finite scale are caller preconditions.
inline double normalized_difference(double b,double a,double scale) {
    const double delta=b-a;
    if(std::isfinite(delta)) return delta/scale;
    if(scale<1.0) return delta/scale;
    return (b*0.5-a*0.5)/(scale*0.5);
}

// Average positive widths without overflowing their sum.
inline double mean_width(double a,double b) {
    const double sum=a+b;
    return std::isfinite(sum)?sum*0.5:a*0.5+b*0.5;
}

// Compute (b-a)*inv without amplifying samples before cancellation.
inline double scaled_difference(double a,double b,double inv) {
    const double delta=b-a;
    return std::isfinite(delta)?delta*inv:b*inv-a*inv;
}
template<typename T>
T scaled_difference(const T& a,const T& b,double inv) {
    if(inv>1.0) {
        const T difference=b+a*(-1.0);
        return difference*inv;
    }
    return b*inv+a*(-inv);
}

// Scalar secant: avoid overflow in either coordinate or sample difference.
inline double divided_difference(double a,double b,double xa,double xb) {
    const double span=xb-xa;
    const double delta=b-a;
    if(std::isfinite(span)) {
        if(std::isfinite(delta)) return delta/span;
        return normalized_difference(b,a,span);
    }
    const double half_span=xb*0.5-xa*0.5;
    return std::isfinite(delta)?(delta/half_span)*0.5:
        (b*0.5-a*0.5)/half_span;
}
// Secant with finite increasing coordinates; preserve generic value operations.
template<typename T>
T divided_difference(const T& a,const T& b,double xa,double xb) {
    const double span=xb-xa;
    if(!std::isfinite(span))
        return (b*0.5-a*0.5)/(xb*0.5-xa*0.5);
    return (b-a)/span;
}

// Nonnegative weights with positive finite sum; normalize before accumulation.
template<typename T,typename Sample>
T normalized_weighted_sum(const std::vector<double>& weights,double sum,Sample sample) {
    T out=sample(0)*(weights[0]/sum);
    for(size_t j=1;j<weights.size();++j)
        out=out+sample(j)*(weights[j]/sum);
    return out;
}
} // namespace core

} // namespace interpolation
