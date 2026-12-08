#pragma once
#if defined(INTERPOLATION_WITH_EIGEN) && INTERPOLATION_WITH_EIGEN
#include "interpolation.hpp"
#include <Eigen/Core>
#include <Eigen/QR>
#include <type_traits>

namespace interpolation {
namespace chebyshev_detail {
template<class T, class Enable=void> struct Codec {
    static Eigen::VectorXd pack(const T& y) {
        Eigen::VectorXd v(y.size());
        for(Eigen::Index i=0;i<v.size();++i) v[i]=y[i];
        return v;
    }
    static T unpack(const Eigen::VectorXd& v,const T& prototype) {
        T y=prototype;
        for(Eigen::Index i=0;i<v.size();++i) y[i]=v[i];
        return y;
    }
};
template<class T> struct Codec<T,typename std::enable_if<std::is_arithmetic<T>::value>::type> {
    static Eigen::VectorXd pack(T y) { return Eigen::VectorXd::Constant(1,y); }
    static T unpack(const Eigen::VectorXd& v,T) { return static_cast<T>(v[0]); }
};
}

// Each coefficient row is the unhalved coefficient of T_k on [-1,1].
// Interior knots select the right segment. Construction owns all data.
template<class T>
class PiecewiseChebyshevInterpolator {
    using Codec=chebyshev_detail::Codec<T>;
    using Matrix=Eigen::MatrixXd;
    using Vec=Eigen::VectorXd;
    struct Segment {
        Matrix coefficients,first,second;
    };
    std::vector<double> knots_;
    std::vector<Segment> segments_;
    T prototype_;
    ExtrapolationMode mode_;

    static Matrix differentiate(const Matrix& c,double width) {
        Matrix d=Matrix::Zero(c.rows(),c.cols());
        if(c.rows()>1) {
            for(Eigen::Index k=c.rows()-1;k>0;--k) {
                d.row(k-1)+=2.0*k*c.row(k);
                if(k+1<c.rows()) d.row(k-1)+=d.row(k+1);
            }
            d.row(0)*=.5;
            d*=2./width;
        }
        return d;
    }
    static Vec clenshaw(const Matrix& c,double u) {
        Vec b1=Vec::Zero(c.cols()),b2=b1;
        for(Eigen::Index k=c.rows()-1;k>0;--k) {
            Vec b=2*u*b1-b2+c.row(k).transpose();
            b2.swap(b1); b1.swap(b);
        }
        return u*b1-b2+c.row(0).transpose();
    }
    static double normalized(double x,double a,double b) {
        return 2*((x-a)/(b-a))-1;
    }
    static void validate_knots(const std::vector<double>& x) {
        BinarySearchInterval check(std::make_shared<const std::vector<double>>(x));
        (void)check;
    }
    static Matrix fit_segment(const std::vector<double>& x,const std::vector<T>& y,
                              double a,double b,int degree,Eigen::Index dim) {
        if(degree<0 || static_cast<size_t>(degree)>=x.size() || x.size()!=y.size())
            INTERP_ERROR("Chebyshev: insufficient samples or invalid degree");
        Matrix design(x.size(),static_cast<Eigen::Index>(degree)+1),values(x.size(),dim);
        for(size_t i=0;i<x.size();++i) {
            if(!std::isfinite(x[i]) || x[i]<a || x[i]>b)
                INTERP_ERROR("Chebyshev: sample outside segment");
            Vec v=Codec::pack(y[i]);
            if(v.size()!=dim || !v.allFinite()) INTERP_ERROR("Chebyshev: invalid sample");
            values.row(i)=v.transpose();
            double u=normalized(x[i],a,b);
            design(i,0)=1;
            if(degree>0) design(i,1)=u;
            for(int k=2;k<=degree;++k) design(i,k)=2*u*design(i,k-1)-design(i,k-2);
        }
        Eigen::ColPivHouseholderQR<Matrix> qr(design);
        if(qr.rank()!=design.cols()) INTERP_ERROR("Chebyshev: rank-deficient fit");
        Matrix c=qr.solve(values);
        if(!c.allFinite()) INTERP_ERROR("Chebyshev: nonfinite coefficients");
        return c;
    }
    Vec evaluate(double x,int order) const {
        if(!std::isfinite(x)) INTERP_ERROR("Chebyshev: nonfinite query");
        bool outside=x<knots_.front() || x>knots_.back();
        if(outside && mode_==ExtrapolationMode::Throw) INTERP_ERROR("Chebyshev: outside domain");
        double q=x;
        if(outside && mode_!=ExtrapolationMode::Polynomial)
            q=std::max(knots_.front(),std::min(knots_.back(),x));
        auto it=std::upper_bound(knots_.begin(),knots_.end(),q);
        size_t i=it==knots_.begin()?0:static_cast<size_t>(it-knots_.begin()-1);
        i=std::min(i,segments_.size()-1);
        const auto& s=segments_[i];
        double u=normalized(q,knots_[i],knots_[i+1]);
        if(outside && mode_==ExtrapolationMode::None && order>0)
            return Vec::Zero(s.coefficients.cols());
        if(outside && mode_==ExtrapolationMode::Linear) {
            if(order==2) return Vec::Zero(s.coefficients.cols());
            if(order==0) return clenshaw(s.coefficients,u)+(x-q)*clenshaw(s.first,u);
        }
        return clenshaw(order==0?s.coefficients:order==1?s.first:s.second,u);
    }
public:
    // Direct coefficient construction, e.g. imported ephemeris segments.
    PiecewiseChebyshevInterpolator(std::vector<double> knots,std::vector<Matrix> coefficients,
                                  T prototype,ExtrapolationMode mode=ExtrapolationMode::None)
        :knots_(std::move(knots)),prototype_(std::move(prototype)),mode_(mode) {
        validate_knots(knots_);
        auto dim=Codec::pack(prototype_).size();
        if(dim==0 || coefficients.size()!=knots_.size()-1)
            INTERP_ERROR("Chebyshev: invalid segment count or dimension");
        for(size_t i=0;i<coefficients.size();++i) {
            auto& c=coefficients[i];
            if(c.rows()==0 || c.cols()!=dim || !c.allFinite())
                INTERP_ERROR("Chebyshev: invalid coefficients");
            double width=knots_[i+1]-knots_[i];
            Matrix d=differentiate(c,width),dd=differentiate(d,width);
            if(!d.allFinite() || !dd.allFinite()) INTERP_ERROR("Chebyshev: derivative overflow");
            segments_.push_back({std::move(c),std::move(d),std::move(dd)});
        }
    }

    // Least squares on arbitrary, strictly increasing sample epochs.
    // Samples on an internal boundary participate in both neighboring fits.
    static PiecewiseChebyshevInterpolator fit(const std::vector<double>& knots,
            const std::vector<double>& x,const std::vector<T>& y,int degree,
            ExtrapolationMode mode=ExtrapolationMode::None) {
        validate_knots(knots);
        validate_knots(x);
        if(x.size()!=y.size() || x.front()<knots.front() || x.back()>knots.back())
            INTERP_ERROR("Chebyshev: invalid sample domain");
        auto dim=Codec::pack(y.front()).size();
        if(dim==0) INTERP_ERROR("Chebyshev: empty sample");
        std::vector<Matrix> c;
        for(size_t i=0;i+1<knots.size();++i) {
            auto first=std::lower_bound(x.begin(),x.end(),knots[i]);
            auto last=std::upper_bound(first,x.end(),knots[i+1]);
            auto l=first-x.begin(),r=last-x.begin();
            c.push_back(fit_segment(std::vector<double>(first,last),
                std::vector<T>(y.begin()+l,y.begin()+r),knots[i],knots[i+1],degree,dim));
        }
        return PiecewiseChebyshevInterpolator(knots,std::move(c),y.front(),mode);
    }

    // Adaptive approximation of a callable using Lobatto interpolation nodes.
    // Error is checked on independent interior points, not a rigorous bound.
    template<class F>
    static PiecewiseChebyshevInterpolator approximate(F f,double a,double b,int degree,
            double atol,double rtol=0.,int max_depth=16,
            ExtrapolationMode mode=ExtrapolationMode::None) {
        validate_knots({a,b});
        if(degree<1 || degree>1024 || !std::isfinite(atol) || !std::isfinite(rtol)
           || atol<0 || rtol<0 || (atol==0 && rtol==0) || max_depth<0 || max_depth>24)
            INTERP_ERROR("Chebyshev: invalid approximation options");
        T prototype=f(a);
        auto dim=Codec::pack(prototype).size();
        if(dim==0) INTERP_ERROR("Chebyshev: empty sample");
        std::vector<double> knots{a};
        std::vector<Matrix> coefficients;
        std::function<void(double,double,int)> split;
        split=[&](double l,double r,int depth) {
            std::vector<double> x;
            std::vector<T> y;
            constexpr double pi=3.14159265358979323846;
            for(int k=0;k<=degree;++k) {
                double q=k==0?l:k==degree?r:l+(r-l)*(.5-.5*std::cos(pi*k/degree));
                x.push_back(q); y.push_back(f(q));
            }
            Matrix c=fit_segment(x,y,l,r,degree,dim);
            bool ok=true;
            for(int k=0;k<2*degree+3;++k) {
                double u=-1+2*(k+.5)/(2*degree+3);
                Vec actual=Codec::pack(f(l+(r-l)*(.5+.5*u)));
                if(actual.size()!=dim || !actual.allFinite()) INTERP_ERROR("Chebyshev: invalid validation sample");
                Vec error=(clenshaw(c,u)-actual).cwiseAbs();
                if(!error.allFinite() || (error.array()>atol+rtol*actual.array().abs()).any()) ok=false;
            }
            if(ok) { coefficients.push_back(std::move(c)); knots.push_back(r); return; }
            double m=l+(r-l)*.5;
            if(depth>=max_depth || !(m>l && m<r))
                INTERP_ERROR("Chebyshev: approximation tolerance not reached");
            split(l,m,depth+1); split(m,r,depth+1);
        };
        split(a,b,0);
        return PiecewiseChebyshevInterpolator(std::move(knots),std::move(coefficients),std::move(prototype),mode);
    }

    T eval(double x) const { return Codec::unpack(evaluate(x,0),prototype_); }
    T derivative(double x) const { return Codec::unpack(evaluate(x,1),prototype_); }
    T second_derivative(double x) const { return Codec::unpack(evaluate(x,2),prototype_); }
    std::vector<T> eval_batch(const std::vector<double>& x) const {
        std::vector<T> out; out.reserve(x.size());
        for(double q:x) out.push_back(eval(q));
        return out;
    }
    void eval_batch(const double* x,int n,T* out) const {
        for(int i=0;i<n;++i) out[i]=eval(x[i]);
    }
    const std::vector<double>& xdata() const { return knots_; }
    const Matrix& coefficients(size_t i) const { return segments_.at(i).coefficients; }
};
} // namespace interpolation
#endif
