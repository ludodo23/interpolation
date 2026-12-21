/*
 * License: CeCILL-C
 *
 * Copyright (c) 2026 Ludovic Andrieux
 * contributor(s): Ludovic Andrieux (2026)
 *
 * ludovic.andrieux23@gmail.com
 *
 * This software is a header-only C++ interpolation library provided as a
 * single header file. It offers templated interpolators for generic value
 * types (e.g. double, Vector2, Vector3, Eigen::VectorXd) and implements
 * several interpolation methods such as Linear, Hermite and Catmull-Rom.
 *
 * This software is governed by the CeCILL-C license under French law and
 * abiding by the rules of distribution of free software. You can use,
 * modify and/or redistribute the software under the terms of the CeCILL-C
 * license as circulated by CEA, CNRS and INRIA at the following URL:
 * https://www.cecill.info
 *
 * This software is distributed WITHOUT ANY WARRANTY; without even the
 * implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
 */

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

#if defined(INTERPOLATION_WITH_EIGEN) && INTERPOLATION_WITH_EIGEN
#include <Eigen/Core>
#include <Eigen/QR>
#endif

#ifndef INTERP_ERROR
#define INTERP_ERROR(msg) throw std::runtime_error(msg)
#endif

// All translation units must use identical Eigen, Tracy and INTERP_ERROR settings.
// Profiling is opt-in; use the same setting in every translation unit.
#if defined(INTERPOLATION_ENABLE_TRACY) && INTERPOLATION_ENABLE_TRACY
#include <tracy/Tracy.hpp>
#define INTERPOLATION_DETAIL_ZONE(name) ZoneScopedN(name)
#else
#define INTERPOLATION_DETAIL_ZONE(name) ((void)0)
#endif

#define INTERPOLATION_VERSION "1.0.0"

/// @brief Interpolation module.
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


/**
 * @brief Version string.
 */
/**
 * @~english
 * @brief Return the library version string.
 * @return Static version string.
 * @~french
 * @brief Renvoie la chaîne de version de la bibliothèque.
 * @return Chaîne de version statique.
 * @~
 */
inline const char* version() {
    return INTERPOLATION_VERSION;
}

// ================================
// Utility functions
// ================================

/**
 * @brief Generic linear interpolation for scalar/vector-like T.
 *
 * Requires:
 *   T * double
 *   T + T
 */
/**
 * @~english
 * @brief Compute the affine combination (1-t)a+tb.
 * @param a First value.
 * @param b Second value.
 * @param t Dimensionless interpolation parameter; not clamped.
 * @return Affine combination.
 * @~french
 * @brief Calcule la combinaison affine (1-t)a+tb.
 * @param a Première valeur.
 * @param b Seconde valeur.
 * @param t Paramètre sans dimension ; non borné.
 * @return Combinaison affine.
 * @~
 */
template <typename T>
constexpr T lerp(const T& a, const T& b, double t) {
    // Dispatch internally to preserve scalar constants without changing the public template.
    return core::affine_combination(a,b,t);
}

/**
 * @brief Generic clamp for scalar/vector-like T.
 *
 * Requires:
 *   T supports operator<.
 */
/**
 * @~english
 * @brief Restrict an ordered value to a closed interval.
 * @param v Value to restrict.
 * @param lo Lower bound.
 * @param hi Upper bound, not less than lo.
 * @return Reference to v, lo or hi; their lifetimes must cover its use.
 * @~french
 * @brief Restreint une valeur ordonnée à un intervalle fermé.
 * @param v Valeur à borner.
 * @param lo Borne inférieure.
 * @param hi Borne supérieure, au moins égale à lo.
 * @return Référence à v, lo ou hi ; leur durée de vie doit couvrir son utilisation.
 * @~
 */
template <typename T>
constexpr const T& clamp(
    const T& v,
    const T& lo,
    const T& hi
) {
    return (v < lo) ? lo : (hi < v) ? hi : v;
}

/**
 * @brief Extrapolation mode for interpolators.
 *
 * - None : constant extension using the nearest endpoint value (default).
 * - Linear : linear extrapolation using the segment slope.
 * - Polynomial : polynomial extrapolation (cubic/quintic/Hermite), matching scipy default.
 * - Throw : reject queries outside the closed knot range.
 */
/** @~english
 * @brief Policy for queries outside the interpolation domain.
 * @~french
 * @brief Politique des requêtes hors du domaine.
 * @~
 */
enum class ExtrapolationMode {
    /** @~english
     * @brief Constant extension where supported.
     * @~french
     * @brief Prolongement constant lorsqu'il est pris en charge.
     * @~
     */
    None,
    /** @~english
     * @brief Linear continuation where supported.
     * @~french
     * @brief Prolongement linéaire lorsqu'il est pris en charge.
     * @~
     */
    Linear,
    /** @~english
     * @brief Continuation of the boundary polynomial or basis.
     * @~french
     * @brief Prolongement du polynôme ou de la base de bord.
     * @~
     */
    Polynomial,
    /** @~english
     * @brief Reject out-of-domain queries.
     * @~french
     * @brief Rejette les requêtes hors domaine.
     * @~
     */
    Throw
};

// ================================
// Interval search strategies
// ================================

/**
 * @brief Abstract interval search strategy.
 *
 * Returns i such that:
 *
 *     x[i] <= X < x[i+1]
 *
 * Boundary values are clamped to the first/last interval.
 */
/**
 * @~english
 * @brief Abstract interval search over shared finite strictly increasing knots. Queries outside the domain select a boundary interval.
 * @~french
 * @brief Recherche abstraite d'intervalles sur des nœuds partagés, finis et strictement croissants. Les requêtes hors domaine sélectionnent un intervalle extrême.
 * @~
 */
// Shared knot storage must remain immutable through every alias.
// Do not reassign a strategy while an interpolator retains it.
class IntervalSearch {
public:
    /**
     * @~english
     * @brief Construct a IntervalSearch instance.
     * @param x Strictly increasing finite sample coordinates.
     * @~french
     * @brief Construit une instance de IntervalSearch.
     * @param x Abscisses des échantillons, finies et strictement croissantes.
     * @~
     */
    explicit IntervalSearch(
        std::shared_ptr<const std::vector<double>> x
    )
        : x_(std::move(x)) {

        if (!x_) {
            INTERP_ERROR("IntervalSearch: x is null");
        }

        if (x_->size() < 2) {
            INTERP_ERROR(
                "IntervalSearch: x vector should have at least two points"
            );
        }

        if (x_->size() > static_cast<size_t>(std::numeric_limits<int>::max()))
            INTERP_ERROR("IntervalSearch: too many knots");

        if (!std::isfinite(x_->front())) {
            INTERP_ERROR("IntervalSearch: x must be finite");
        }
        for (size_t i = 1; i < x_->size(); ++i) {
            if (!std::isfinite((*x_)[i]) || !std::isfinite((*x_)[i] - (*x_)[i - 1])) {
                INTERP_ERROR("IntervalSearch: x and interval widths must be finite");
            }
            if (!((*x_)[i] > (*x_)[i - 1])) {
                INTERP_ERROR(
                    "Interpolator: x must be strictly increasing"
                );
            }
        }
    }

    IntervalSearch() = delete;
    virtual ~IntervalSearch() = default;

    /**
     * @~english
     * @brief Find a boundary or interior interval for a finite query.
     * @param X Physical query coordinate.
     * @return Zero-based interval index between 0 and knot count minus two.
     * @note Nonfinite queries are rejected.
     * @~french
     * @brief Trouve un intervalle intérieur ou extrême pour une requête finie.
     * @param X Abscisse physique.
     * @return Indice entre zéro et le nombre de nœuds moins deux.
     * @note Les requêtes non finies sont rejetées.
     * @~
     */
    int find(double X) const {
        INTERPOLATION_DETAIL_ZONE("IntervalSearch::find");
        if (!std::isfinite(X)) {
            INTERP_ERROR("IntervalSearch: query must be finite");
        }
        if (X <= x_->front()) {
            return get_first();
        }

        if (X >= x_->back()) {
            return get_last();
        }

        return find_impl(X);
    }

    /**
     * @~english
     * @brief Access the shared knot coordinates.
     * @return Borrowed reference to the knot vector.
     * @~french
     * @brief Accède aux coordonnées des nœuds partagés.
     * @return Référence empruntée au vecteur de nœuds.
     * @~
     */
    const std::vector<double>& x() const {
        return *x_;
    }

    /**
     * @~english
     * @brief Share ownership of the immutable knot vector.
     * @return Shared pointer retaining the knot vector.
     * @~french
     * @brief Partage la propriété du vecteur de nœuds immuable.
     * @return Pointeur partagé conservant le vecteur de nœuds.
     * @~
     */
    std::shared_ptr<const std::vector<double>> xpointer() const {
        return x_;
    }

protected:
    virtual int get_first() const {
        return 0;
    }

    virtual int get_last() const {
        return static_cast<int>(x_->size()) - 2;
    }

    /**
     * @~english
     * @brief Locate an interior query using the concrete strategy.
     * @param X Finite coordinate strictly inside the knot range.
     * @return Interval index.
     * @~french
     * @brief Localise une requête intérieure selon la stratégie concrète.
     * @param X Abscisse finie strictement intérieure au domaine.
     * @return Indice de l'intervalle.
     * @~
     */
    virtual int find_impl(double X) const = 0;

    std::shared_ptr<const std::vector<double>> x_;
};

/**
 * @brief Binary search.
 */
/**
 * @~english
 * @brief Binary interval search in logarithmic time, selecting the right interval at interior knots.
 * @~french
 * @brief Recherche dichotomique en temps logarithmique, sélectionnant l'intervalle droit aux nœuds intérieurs.
 * @~
 */
class BinarySearchInterval : public IntervalSearch {
public:
    /**
     * @~english
     * @brief Construct a BinarySearchInterval instance.
     * @param x Strictly increasing finite sample coordinates.
     * @~french
     * @brief Construit une instance de BinarySearchInterval.
     * @param x Abscisses des échantillons, finies et strictement croissantes.
     * @~
     */
    explicit BinarySearchInterval(
        std::shared_ptr<const std::vector<double>> x
    )
        : IntervalSearch(std::move(x)) {}

protected:
    int find_impl(double X) const override {
        INTERPOLATION_DETAIL_ZONE("BinarySearchInterval::find_impl");
        auto it = std::upper_bound(
            x_->begin(),
            x_->end(),
            X
        );

        return static_cast<int>(it - x_->begin()) - 1;
    }
};

/**
 * @brief Cached interval search efficient for monotonic queries.
 *
 * Keeps the last interval index and walks forward/backward from it.
 */
/**
 * @~english
 * @brief Search from an atomic cached index; worst-case linear time, efficient for nearby queries. Concurrent reads require immutable knots and no concurrent assignment.
 * @~french
 * @brief Recherche depuis un indice atomique mémorisé ; temps linéaire au pire, efficace pour les requêtes proches. Les lectures concurrentes exigent des nœuds immuables et aucune affectation concurrente.
 * @~
 */
class LinearCachedIntervalSearch : public IntervalSearch {
public:
    /**
     * @~english
     * @brief Construct a LinearCachedIntervalSearch instance.
     * @param x Strictly increasing finite sample coordinates.
     * @~french
     * @brief Construit une instance de LinearCachedIntervalSearch.
     * @param x Abscisses des échantillons, finies et strictement croissantes.
     * @~
     */
    explicit LinearCachedIntervalSearch(
        std::shared_ptr<const std::vector<double>> x
    )
        : IntervalSearch(std::move(x)) {}

    /**
     * @~english
     * @brief Construct a LinearCachedIntervalSearch instance.
     * @param other Search strategy to copy; cache is reset.
     * @~french
     * @brief Construit une instance de LinearCachedIntervalSearch.
     * @param other Stratégie de recherche à copier ; cache réinitialisé.
     * @~
     */
    LinearCachedIntervalSearch(const LinearCachedIntervalSearch& other)
        : IntervalSearch(other), last_(0) {}
    LinearCachedIntervalSearch& operator=(const LinearCachedIntervalSearch& other) {
        if (this != &other) {
            IntervalSearch::operator=(other);
            last_.store(0, std::memory_order_relaxed);
        }
        return *this;
    }

protected:
    int find_impl(double X) const override {
        INTERPOLATION_DETAIL_ZONE("LinearCachedIntervalSearch::find_impl");
        int i = static_cast<int>(last_.load(std::memory_order_relaxed));

        if (X >= (*x_)[i + 1]) {
            while (
                i + 1 < static_cast<int>(x_->size()) - 1 &&
                X >= (*x_)[i + 1]
            ) {
                ++i;
            }

            last_.store(static_cast<size_t>(i), std::memory_order_relaxed);
        }
        else {
            while (i > 0 && X < (*x_)[i]) {
                --i;
            }

            last_.store(static_cast<size_t>(i), std::memory_order_relaxed);
        }

        return i;
    }

    int get_first() const override {
        last_.store(0, std::memory_order_relaxed);
        return 0;
    }

    int get_last() const override {
        const auto i = x_->size() - 2;
        last_.store(i, std::memory_order_relaxed);
        return static_cast<int>(i);
    }

private:
    mutable std::atomic<size_t> last_{0};
};

/**
 * @brief Uniform grid interval search.
 *
 * Assumes constant spacing.
 */
/**
 * @~english
 * @brief Constant-time arithmetic interval search on uniformly spaced knots; spacing is checked at construction.
 * @~french
 * @brief Recherche arithmétique en temps constant sur des nœuds uniformément espacés ; le pas est vérifié à la construction.
 * @~
 */
class UniformGridIntervalSearch : public IntervalSearch {
public:
    /**
     * @~english
     * @brief Construct a UniformGridIntervalSearch instance.
     * @param x Strictly increasing finite sample coordinates.
     * @~french
     * @brief Construit une instance de UniformGridIntervalSearch.
     * @param x Abscisses des échantillons, finies et strictement croissantes.
     * @~
     */
    explicit UniformGridIntervalSearch(
        std::shared_ptr<const std::vector<double>> x
    )
        : IntervalSearch(std::move(x)) {

        if (x_->size() > static_cast<size_t>(std::numeric_limits<int>::max()))
            INTERP_ERROR("UniformGridIntervalSearch: too many knots");
        x0_ = (*x_)[0];
        dx_ = (*x_)[1] - (*x_)[0];

        if (dx_ <= 0.0) {
            INTERP_ERROR(
                "UniformGridIntervalSearch: dx must be > 0"
            );
        }

        // Relative tolerance based on machine epsilon.
        const double uniformity_tolerance = std::numeric_limits<double>::epsilon();

        // Verify uniformity.
        for (size_t i = 2; i < x_->size(); ++i) {
            const double dx = (*x_)[i] - (*x_)[i - 1];

            if (!std::isfinite(dx) ||
                std::abs(dx - dx_) / std::max(dx, dx_) > uniformity_tolerance) {
                INTERP_ERROR(
                    "UniformGridIntervalSearch: x must be uniformly spaced"
                );
            }
        }
    }

protected:
    int find_impl(double X) const override {
        INTERPOLATION_DETAIL_ZONE("UniformGridIntervalSearch::find_impl");
        // Normalize before converting to an index: the coordinate offset alone may overflow.
        const double q = core::normalized_difference(X,x0_,dx_);
        const int last = get_last();
        if (std::isfinite(q) && q >= 0.0 && q <= double(last) + 1.0) {
            const int i = q >= double(last) ? last : static_cast<int>(q);
            if ((*x_)[i] <= X && X < (*x_)[i + 1]) return i;
        }
        // Rounding near knots or accumulated spacing errors: use actual knots.
        return static_cast<int>(
            std::upper_bound(x_->begin(), x_->end(), X) - x_->begin() - 1
        );
    }

private:
    double x0_{0.0};
    double dx_{0.0};
};

// ================================
// Interpolator base
// ================================

/**
 * @brief Base class for interpolators.
 *
 * @tparam T Value type.
 *
 * Examples:
 *   double
 *   Eigen::Vector3d
 *   Eigen::VectorXd
 */
template <typename T>
// Shared sample storage must remain immutable through every alias.
// Concurrent const evaluations require a thread-safe search strategy and value type.
// Assignment and destruction must not overlap evaluation.
class Interpolator {
protected:
    std::shared_ptr<const std::vector<double>> x_;
    std::shared_ptr<const std::vector<T>> y_;
    std::shared_ptr<IntervalSearch> search_;
    ExtrapolationMode extrapolate_mode_;

    bool has_constant_extension_at(double X) const {
        if (!std::isfinite(X)) {
            INTERP_ERROR("Interpolator: query must be finite");
        }
        return extrapolate_mode_ == ExtrapolationMode::None
            && (X < x_->front() || X > x_->back());
    }

    T zero_like_sample() const {
        // Preserve the shape of vector-valued samples without requiring T{}.
        return y_->front() * 0.0;
    }

public:

    static ExtrapolationMode from_bool(bool extrapolate) {
        return extrapolate ? ExtrapolationMode::Polynomial : ExtrapolationMode::None;
    }

    /**
     * @~english
     * @brief Construct a Interpolator instance.
     * @param x Strictly increasing finite sample coordinates.
     * @param y Sample values in knot order.
     * @param extrapolate_mode Extrapolation policy.
     * @~french
     * @brief Construit une instance de Interpolator.
     * @param x Abscisses des échantillons, finies et strictement croissantes.
     * @param y Valeurs échantillonnées dans l'ordre des nœuds.
     * @param extrapolate_mode Politique d'extrapolation.
     * @~
     */
    Interpolator(
        std::shared_ptr<const std::vector<double>> x,
        std::shared_ptr<const std::vector<T>> y,
        ExtrapolationMode extrapolate_mode
    )
        : x_(std::move(x)),
          y_(std::move(y)),
          extrapolate_mode_(extrapolate_mode) {

        if (!x_ || !y_) {
            INTERP_ERROR(
                "Interpolator: x or y is null"
            );
        }

        if (x_->size() != y_->size()) {
            INTERP_ERROR(
                "Interpolator: x.size() != y.size()"
            );
        }

        if (x_->size() < 2) {
            INTERP_ERROR(
                "Interpolator: at least two points are required"
            );
        }

        search_ =
            std::make_shared<LinearCachedIntervalSearch>(x_);
    }

    /**
     * @~english
     * @brief Construct a Interpolator instance.
     * @param y Sample values in knot order.
     * @param s Shared interval search defining the knot grid.
     * @param extrapolate_mode Extrapolation policy.
     * @~french
     * @brief Construit une instance de Interpolator.
     * @param y Valeurs échantillonnées dans l'ordre des nœuds.
     * @param s Recherche d'intervalle partagée définissant la grille.
     * @param extrapolate_mode Politique d'extrapolation.
     * @~
     */
    Interpolator(
        std::shared_ptr<const std::vector<T>> y,
        std::shared_ptr<IntervalSearch> s,
        ExtrapolationMode extrapolate_mode
    )
        : y_(std::move(y)),
          search_(std::move(s)),
          extrapolate_mode_(extrapolate_mode) {

        if (!y_) {
            INTERP_ERROR(
                "Interpolator: y is null"
            );
        }

        if (!search_) {
            INTERP_ERROR(
                "Interpolator: search is null"
            );
        }

        x_ = search_->xpointer();

        if (x_->size() != y_->size()) {
            INTERP_ERROR(
                "Interpolator: x.size() != y.size()"
            );
        }
    }

    Interpolator() = delete;
    virtual ~Interpolator() = default;

    /**
     * @brief Find the interpolation interval.
     *
     * In ExtrapolationMode::Throw, reject queries outside the knot range.
     */
    /**
     * @~english
     * @brief Select the interval and enforce strict extrapolation when requested.
     * @param X Query coordinate.
     * @return Interval index.
     * @~french
     * @brief Sélectionne l'intervalle et applique le contrôle strict hors domaine si demandé.
     * @param X Abscisse d'évaluation.
     * @return Indice de l'intervalle.
     * @~
     */
    virtual int search(double X) const {
        if (extrapolate_mode_ == ExtrapolationMode::Throw
            && !(X >= x_->front() && X <= x_->back())) {
            INTERP_ERROR("Interpolator: query outside the knot range");
        }
        return search_->find(X);
    }

    /**
     * @~english
     * @brief Evaluate the interpolant at the query coordinate.
     * @param X Query coordinate(s).
     * @return Interpolated value.
     * @~french
     * @brief Évalue l'interpolant à la coordonnée demandée.
     * @param X Coordonnée(s) d'évaluation.
     * @return Valeur interpolée.
     * @~
     */
    virtual T eval(double X) const = 0;

    /**
     * @brief Evaluate a batch of points.
     */
    virtual void eval_batch(
        const double* X,
        int n,
        T* outY
    ) const {
        INTERPOLATION_DETAIL_ZONE("Interpolator::eval_batch");
        core::validate_batch(X,n,outY);
        for (int i = 0; i < n; ++i) {
            outY[i] = eval(X[i]);
        }
    }

    /**
     * @brief Convenience batch evaluation.
     */
    std::vector<T> eval_batch(
        const std::vector<double>& X
    ) const {
        INTERPOLATION_DETAIL_ZONE("Interpolator::eval_batch");
        std::vector<T> Y;
        Y.reserve(X.size());

        for (double v : X) {
            Y.push_back(eval(v));
        }

        return Y;
    }

    /** @~english
     * @brief Return stored knot coordinates.
     * @~french
     * @brief Renvoie : Coordonnées des nœuds stockés.
     * @~
     */
    const std::vector<double>& xdata() const {
        return *x_;
    }

    /** @~english
     * @brief Return stored sample or nodal data in representation order.
     * @~french
     * @brief Renvoie : Données échantillonnées ou nodales dans l'ordre de représentation.
     * @~
     */
    const std::vector<T>& ydata() const {
        return *y_;
    }
};

// ================================
// Linear interpolator
// ================================

/**
 * @brief Piecewise linear interpolator.
 */
/** @~english
 * @brief Piecewise affine interpolation.
 * @tparam T Sample or coefficient value type supporting the arithmetic required by the algorithm.
 * @~french
 * @brief Interpolation affine par morceaux.
 * @tparam T Type des valeurs ou coefficients supportant les opérations requises par l'algorithme.
 * @~
 */
template <typename T>
class LinearInterpolator : public Interpolator<T> {
    using Interpolator<T>::x_;
    using Interpolator<T>::y_;
    using Interpolator<T>::extrapolate_mode_;


public:
    /**
     * @~english
     * @brief Construct a LinearInterpolator instance.
     * @param x Strictly increasing finite sample coordinates.
     * @param y Sample values in knot order.
     * @param extrapolate Extrapolation policy.
     * @~french
     * @brief Construit une instance de LinearInterpolator.
     * @param x Abscisses des échantillons, finies et strictement croissantes.
     * @param y Valeurs échantillonnées dans l'ordre des nœuds.
     * @param extrapolate Politique d'extrapolation.
     * @~
     */
    LinearInterpolator(
        std::shared_ptr<const std::vector<double>> x,
        std::shared_ptr<const std::vector<T>> y,
        ExtrapolationMode extrapolate = ExtrapolationMode::None
    )
        : Interpolator<T>(
            std::move(x),
            std::move(y),
            extrapolate
        ) {}

    /**
     * @~english
     * @brief Construct a LinearInterpolator instance.
     * @param y Sample values in knot order.
     * @param s Shared interval search defining the knot grid.
     * @param extrapolate Extrapolation policy.
     * @~french
     * @brief Construit une instance de LinearInterpolator.
     * @param y Valeurs échantillonnées dans l'ordre des nœuds.
     * @param s Recherche d'intervalle partagée définissant la grille.
     * @param extrapolate Politique d'extrapolation.
     * @~
     */
    LinearInterpolator(
        std::shared_ptr<const std::vector<T>> y,
        std::shared_ptr<IntervalSearch> s,
        ExtrapolationMode extrapolate = ExtrapolationMode::None
    )
        : Interpolator<T>(
            std::move(y),
            std::move(s),
            extrapolate
        ) {}

    // Compatibility overloads with bool (true -> Polynomial, false -> None)
    /**
     * @~english
     * @brief Construct a LinearInterpolator instance.
     * @param x Strictly increasing finite sample coordinates.
     * @param y Sample values in knot order.
     * @param extrapolate Legacy flag: true selects Polynomial, false selects None.
     * @~french
     * @brief Construit une instance de LinearInterpolator.
     * @param x Abscisses des échantillons, finies et strictement croissantes.
     * @param y Valeurs échantillonnées dans l'ordre des nœuds.
     * @param extrapolate Indicateur historique : vrai sélectionne Polynomial, faux sélectionne None.
     * @~
     */
    LinearInterpolator(
        std::shared_ptr<const std::vector<double>> x,
        std::shared_ptr<const std::vector<T>> y,
        bool extrapolate
    )
        : LinearInterpolator(
            std::move(x),
            std::move(y),
            Interpolator<T>::from_bool(extrapolate)
        ) {}

    /**
     * @~english
     * @brief Construct a LinearInterpolator instance.
     * @param y Sample values in knot order.
     * @param s Shared interval search defining the knot grid.
     * @param extrapolate Legacy flag: true selects Polynomial, false selects None.
     * @~french
     * @brief Construit une instance de LinearInterpolator.
     * @param y Valeurs échantillonnées dans l'ordre des nœuds.
     * @param s Recherche d'intervalle partagée définissant la grille.
     * @param extrapolate Indicateur historique : vrai sélectionne Polynomial, faux sélectionne None.
     * @~
     */
    LinearInterpolator(
        std::shared_ptr<const std::vector<T>> y,
        std::shared_ptr<IntervalSearch> s,
        bool extrapolate
    )
        : LinearInterpolator(
            std::move(y),
            std::move(s),
            Interpolator<T>::from_bool(extrapolate)
        ) {}

    /**
     * @~english
     * @brief Evaluate the interpolant at the query coordinate.
     * @param X Query coordinate(s).
     * @return Interpolated value.
     * @~french
     * @brief Évalue l'interpolant à la coordonnée demandée.
     * @param X Coordonnée(s) d'évaluation.
     * @return Valeur interpolée.
     * @~
     */
    T eval(double X) const override {
        INTERPOLATION_DETAIL_ZONE("LinearInterpolator::eval");
        const int i = this->search(X);

        const double x0 = (*x_)[i];
        const double x1 = (*x_)[i + 1];

        // The extrapolation offset may overflow even when its dimensionless ratio is finite.
        double t = core::normalized_difference(X,x0,x1-x0);

        if (extrapolate_mode_ == ExtrapolationMode::None) {
            t = clamp(t, 0.0, 1.0);
        }
        // Linear and Polynomial both keep t unbounded

        return lerp(
            (*y_)[i],
            (*y_)[i + 1],
            t
        );
    }
    /** @~english
     * @brief First derivative; right interval at interior knots.
     * @param X Query coordinate.
     * @return Segment slope, or zero outside the domain with constant extension.
     * @~french
     * @brief Dérivée première ; intervalle droit aux nœuds intérieurs.
     * @param X Coordonnée d'évaluation.
     * @return Pente du segment, ou zéro hors domaine avec extension constante.
     * @~
     */
    T derivative(double X) const {
        const int i = this->search(X);
        if (this->has_constant_extension_at(X)) return this->zero_like_sample();
        return core::divided_difference((*y_)[i],(*y_)[i+1],(*x_)[i],(*x_)[i+1]);
    }

    /** @~english
     * @brief Piecewise second derivative (zero, including at knots).
     * @param X Query coordinate, subject to the extrapolation policy.
     * @return Zero with the shape of a sample value.
     * @~french
     * @brief Dérivée seconde par morceaux (nulle, y compris aux nœuds).
     * @param X Coordonnée d'évaluation, soumise à la politique d'extrapolation.
     * @return Zéro de même forme qu'une valeur échantillonnée.
     * @~
     */
    T second_derivative(double X) const {
        this->search(X);
        return this->zero_like_sample();
    }

};

// ================================
// Shared polynomial kernels
// ================================
namespace core {

/** Lagrange basis weights and physical derivatives on a local stencil.
 * Nodes must be distinct and increasing. Derivative order: 0, 1 or 2.
 * Normalize by the stencil width before forming products.
 */
/**
 * @~english
 * @brief Compute local Lagrange basis weights in O(K²), normalized by stencil width.
 * @param nodes Finite strictly increasing stencil nodes.
 * @param x Finite physical query coordinate.
 * @param order Derivative order 0, 1 or 2.
 * @return Weights for the requested physical derivative.
 * @~french
 * @brief Calcule les poids de Lagrange locaux en O(K²), après normalisation par la largeur du stencil.
 * @param nodes Nœuds finis strictement croissants.
 * @param x Abscisse physique finie.
 * @param order Ordre de dérivation 0, 1 ou 2.
 * @return Poids de la dérivée physique demandée.
 * @~
 */
template <size_t K>
std::array<double, K> lagrange_weights(
    const std::array<double, K>& nodes, double x, unsigned order = 0
) {
    INTERPOLATION_DETAIL_ZONE("core::lagrange_weights");
    static_assert(K >= 2, "Lagrange stencil requires at least two nodes");
    const double h = nodes.back() - nodes.front();
    if (!(h > 0.0) || !std::isfinite(h) || !std::isfinite(x) || order > 2)
        INTERP_ERROR("Lagrange: invalid stencil or query");
    std::array<double, K> u{}, w{};
    // Form the dimensionless stencil coordinate without overflowing the extrapolation offset.
    const double t = core::normalized_difference(x,nodes.front(),h);
    if (!std::isfinite(t)) INTERP_ERROR("Lagrange: query overflow");
    for (size_t j = 0; j < K; ++j) {
        u[j] = (nodes[j] - nodes.front()) / h;
        if (!std::isfinite(u[j]) || (j && !(u[j] > u[j-1])))
            INTERP_ERROR("Lagrange: invalid normalized nodes");
    }
    for (size_t j = 0; j < K; ++j) {
        // Product rule recurrence, differentiating with respect to t.
        double v = 1.0, d = 0.0, dd = 0.0;
        for (size_t k = 0; k < K; ++k) {
            if (k == j) continue;
            const double den = u[j] - u[k];
            const double a = (t - u[k]) / den;
            const double da = 1.0 / den;
            dd = dd * a + 2.0 * d * da;
            d = d * a + v * da;
            v *= a;
        }
        w[j] = order == 0 ? v : order == 1 ? d / h : (dd / h) / h;
        if (!std::isfinite(w[j])) INTERP_ERROR("Lagrange: nonfinite basis weight");
    }
    return w;
}

} // namespace core

// ================================
// Quadratic Lagrange interpolator
// ================================

/** Piecewise quadratic interpolation on three-node local stencils.
 * Interval i uses nodes max(0,i-1)..max(0,i-1)+2.
 * Interior knots select the right interval; derivatives may jump there.
 */
/** @~english
 * @brief Local quadratic Lagrange interpolation.
 * @tparam T Sample or coefficient value type supporting the arithmetic required by the algorithm.
 * @~french
 * @brief Interpolation quadratique locale de Lagrange.
 * @tparam T Type des valeurs ou coefficients supportant les opérations requises par l'algorithme.
 * @~
 */
template <typename T>
class QuadraticInterpolator : public Interpolator<T> {
    /** @~english
     * @brief Base implementation type.
     * @~french
     * @brief Type de l'implémentation de base.
     * @~
     */
    using Base = Interpolator<T>;

    void validate() const {
        if (this->x_->size() < 3)
            INTERP_ERROR("QuadraticInterpolator: at least three points required");
        for (size_t j = 0; j + 2 < this->x_->size(); ++j) {
            const auto& x = *this->x_;
            const double h = x[j+2] - x[j];
            const double u = (x[j+1] - x[j]) / h;
            if (!std::isfinite(h) || !(u > 0.0 && u < 1.0))
                INTERP_ERROR("QuadraticInterpolator: invalid stencil width");
        }
    }

    T polynomial(double x, int interval, unsigned order) const {
        const size_t j = static_cast<size_t>(std::max(0, interval - 1));
        const auto& a = *this->x_;
        const auto& y = *this->y_;
        const auto w = core::lagrange_weights<3>(
            {{a[j], a[j+1], a[j+2]}}, x, order);
        return y[j]*w[0] + y[j+1]*w[1] + y[j+2]*w[2];
    }

    T evaluate(double x, unsigned order) const {
        INTERPOLATION_DETAIL_ZONE("QuadraticInterpolator::evaluate");
        const int i = this->search(x);
        const auto& a = *this->x_;
        const bool outside = x < a.front() || x > a.back();
        if (outside) {
            const double edge = x < a.front() ? a.front() : a.back();
            if (this->extrapolate_mode_ == ExtrapolationMode::None)
                return order == 0 ? polynomial(edge,i,0) : this->zero_like_sample();
            if (this->extrapolate_mode_ == ExtrapolationMode::Linear) {
                if (order == 2) return this->zero_like_sample();
                if (order == 1) return polynomial(edge,i,1);
                return polynomial(edge,i,0) + polynomial(edge,i,1)*(x-edge);
            }
        }
        return polynomial(x,i,order);
    }

public:
    /**
     * @~english
     * @brief Construct a QuadraticInterpolator instance.
     * @param x Strictly increasing finite sample coordinates.
     * @param y Sample values in knot order.
     * @param mode Extrapolation policy.
     * @~french
     * @brief Construit une instance de QuadraticInterpolator.
     * @param x Abscisses des échantillons, finies et strictement croissantes.
     * @param y Valeurs échantillonnées dans l'ordre des nœuds.
     * @param mode Politique d'extrapolation.
     * @~
     */
    QuadraticInterpolator(
        std::shared_ptr<const std::vector<double>> x,
        std::shared_ptr<const std::vector<T>> y,
        ExtrapolationMode mode = ExtrapolationMode::None
    ) : Base(std::move(x),std::move(y),mode) { validate(); }

    /**
     * @~english
     * @brief Construct a QuadraticInterpolator instance.
     * @param y Sample values in knot order.
     * @param search Shared interval search defining the knot grid.
     * @param mode Extrapolation policy.
     * @~french
     * @brief Construit une instance de QuadraticInterpolator.
     * @param y Valeurs échantillonnées dans l'ordre des nœuds.
     * @param search Recherche d'intervalle partagée définissant la grille.
     * @param mode Politique d'extrapolation.
     * @~
     */
    QuadraticInterpolator(
        std::shared_ptr<const std::vector<T>> y,
        std::shared_ptr<IntervalSearch> search,
        ExtrapolationMode mode = ExtrapolationMode::None
    ) : Base(std::move(y),std::move(search),mode) { validate(); }

    /**
     * @~english
     * @brief Construct a QuadraticInterpolator instance.
     * @param x Strictly increasing finite sample coordinates.
     * @param y Sample values in knot order.
     * @param extrapolate Legacy flag: true selects Polynomial, false selects None.
     * @~french
     * @brief Construit une instance de QuadraticInterpolator.
     * @param x Abscisses des échantillons, finies et strictement croissantes.
     * @param y Valeurs échantillonnées dans l'ordre des nœuds.
     * @param extrapolate Indicateur historique : vrai sélectionne Polynomial, faux sélectionne None.
     * @~
     */
    QuadraticInterpolator(
        std::shared_ptr<const std::vector<double>> x,
        std::shared_ptr<const std::vector<T>> y, bool extrapolate
    ) : QuadraticInterpolator(std::move(x),std::move(y),Base::from_bool(extrapolate)) {}

    /**
     * @~english
     * @brief Construct a QuadraticInterpolator instance.
     * @param y Sample values in knot order.
     * @param search Shared interval search defining the knot grid.
     * @param extrapolate Legacy flag: true selects Polynomial, false selects None.
     * @~french
     * @brief Construit une instance de QuadraticInterpolator.
     * @param y Valeurs échantillonnées dans l'ordre des nœuds.
     * @param search Recherche d'intervalle partagée définissant la grille.
     * @param extrapolate Indicateur historique : vrai sélectionne Polynomial, faux sélectionne None.
     * @~
     */
    QuadraticInterpolator(
        std::shared_ptr<const std::vector<T>> y,
        std::shared_ptr<IntervalSearch> search, bool extrapolate
    ) : QuadraticInterpolator(std::move(y),std::move(search),Base::from_bool(extrapolate)) {}

    /**
     * @~english
     * @brief Evaluate the interpolant at the query coordinate.
     * @param x Query coordinate(s).
     * @return Interpolated value.
     * @~french
     * @brief Évalue l'interpolant à la coordonnée demandée.
     * @param x Coordonnée(s) d'évaluation.
     * @return Valeur interpolée.
     * @~
     */
    T eval(double x) const override { return evaluate(x,0); }
    /**
     * @~english
     * @brief Evaluate the first derivative in physical coordinates.
     * @param x Query coordinate(s).
     * @return First derivative (partial derivative for a multidimensional query).
     * @~french
     * @brief Évalue la dérivée première en coordonnées physiques.
     * @param x Coordonnée(s) d'évaluation.
     * @return Dérivée première (partielle en plusieurs dimensions).
     * @~
     */
    T derivative(double x) const { return evaluate(x,1); }
    /**
     * @~english
     * @brief Evaluate the second derivative in physical coordinates.
     * @param x Query coordinate(s).
     * @return Second derivative, possibly mixed.
     * @~french
     * @brief Évalue la dérivée seconde en coordonnées physiques.
     * @param x Coordonnée(s) d'évaluation.
     * @return Dérivée seconde, éventuellement mixte.
     * @~
     */
    T second_derivative(double x) const { return evaluate(x,2); }
};

namespace core {
/**
 * @~english
 * @brief Compute local Hermite basis weights for physical derivatives.
 * @param t Normalized segment coordinate.
 * @param h Physical segment width.
 * @param order Requested derivative order.
 * @return Node-major basis weights.
 * @~french
 * @brief Calcule les poids de Hermite locaux pour les dérivées physiques.
 * @param t Coordonnée normalisée du segment.
 * @param h Largeur physique du segment.
 * @param order Ordre de dérivation demandé.
 * @return Poids de base ordonnés par nœud.
 * @~
 */
template<unsigned R>
std::array<double,2*(R+1)> hermite_weights(double t,double h,unsigned order) {
    static_assert(R==1 || R==2,"Only cubic and quintic Hermite supported");
    if (!std::isfinite(t) || !std::isfinite(h) || !(h > 0) || order > 2)
        INTERP_ERROR("Hermite: invalid coordinate, width or derivative order");
    const double cubic[4][6]={{1,0,-3,2,0,0},{0,1,-2,1,0,0},
                              {0,0,3,-2,0,0},{0,0,-1,1,0,0}};
    const double quintic[6][6]={{1,0,0,-10,15,-6},{0,1,0,-6,8,-3},
        {0,0,.5,-1.5,1.5,-.5},{0,0,0,10,-15,6},
        {0,0,0,-4,7,-3},{0,0,0,.5,-1,.5}};
    std::array<double,2*(R+1)> w{};
    for(size_t j=0;j<w.size();++j) {
        const double* c=R==1?cubic[j]:quintic[j];
        double v=0;
        for(int k=2*R+1;k>=static_cast<int>(order);--k) {
            double a=c[k];
            for(unsigned l=0;l<order;++l) a*=k-l;
            v=v*t+a;
        }
        const int exponent=int(j%(R+1))-int(order);
        for(int k=0;k<exponent;++k) v*=h;
        for(int k=0;k>exponent;--k) v/=h;
        if(!std::isfinite(v)) INTERP_ERROR("Hermite: basis overflow");
        w[j]=v;
    }
    return w;
}
} // namespace core

// ================================
// Cubic Hermite
// ================================

/**
 * @brief Piecewise cubic Hermite interpolator.
 *
 * The interpolation is defined by:
 *
 *     y(x0), y'(x0)
 *     y(x1), y'(x1)
 *
 * for each segment.
 *
 * In ExtrapolationMode::None, both derivatives are zero strictly outside
 * the knot range. At an endpoint, they are taken from the adjacent segment
 * inside the domain.
 *
 * T must support:
 *
 *     T * double
 *     T + T
 */
/** @~english
 * @brief Piecewise cubic interpolation matching values and first derivatives.
 * @tparam T Sample or coefficient value type supporting the arithmetic required by the algorithm.
 * @~french
 * @brief Interpolation cubique par morceaux raccordant valeurs et dérivées premières.
 * @tparam T Type des valeurs ou coefficients supportant les opérations requises par l'algorithme.
 * @~
 */
template <typename T>
class CubicHermiteInterpolator : public Interpolator<T> {
protected:
    using Interpolator<T>::x_;
    using Interpolator<T>::y_;
    using Interpolator<T>::extrapolate_mode_;

    std::shared_ptr<const std::vector<T>> dy_dx_;

    void coefficients(
        double X,
        int& i,
        double& h,
        double& t
    ) const {
        i = this->search(X);

        const double x0 = (*x_)[i];
        const double x1 = (*x_)[i + 1];

        h = x1 - x0;

        // Keep the Hermite coordinate dimensionless even for extreme extrapolation offsets.
        t = core::normalized_difference(X,x0,h);
        if (extrapolate_mode_ == ExtrapolationMode::None) {
            t = clamp(t, 0.0, 1.0);
        }
    }

public:
    /**
     * @~english
     * @brief Construct a CubicHermiteInterpolator instance.
     * @param x Strictly increasing finite sample coordinates.
     * @param y Sample values in knot order.
     * @param dy_dx First derivatives at the knots, in physical coordinates.
     * @param extrapolate Extrapolation policy.
     * @~french
     * @brief Construit une instance de CubicHermiteInterpolator.
     * @param x Abscisses des échantillons, finies et strictement croissantes.
     * @param y Valeurs échantillonnées dans l'ordre des nœuds.
     * @param dy_dx Dérivées premières aux nœuds, en coordonnées physiques.
     * @param extrapolate Politique d'extrapolation.
     * @~
     */
    CubicHermiteInterpolator(
        std::shared_ptr<const std::vector<double>> x,
        std::shared_ptr<const std::vector<T>> y,
        std::shared_ptr<const std::vector<T>> dy_dx,
        ExtrapolationMode extrapolate = ExtrapolationMode::None
    )
        : Interpolator<T>(
            std::move(x),
            std::move(y),
            extrapolate
        ),
          dy_dx_(std::move(dy_dx)) {
        check();
    }

    /**
     * @~english
     * @brief Construct a CubicHermiteInterpolator instance.
     * @param y Sample values in knot order.
     * @param dy_dx First derivatives at the knots, in physical coordinates.
     * @param s Shared interval search defining the knot grid.
     * @param extrapolate Extrapolation policy.
     * @~french
     * @brief Construit une instance de CubicHermiteInterpolator.
     * @param y Valeurs échantillonnées dans l'ordre des nœuds.
     * @param dy_dx Dérivées premières aux nœuds, en coordonnées physiques.
     * @param s Recherche d'intervalle partagée définissant la grille.
     * @param extrapolate Politique d'extrapolation.
     * @~
     */
    CubicHermiteInterpolator(
        std::shared_ptr<const std::vector<T>> y,
        std::shared_ptr<const std::vector<T>> dy_dx,
        std::shared_ptr<IntervalSearch> s,
        ExtrapolationMode extrapolate = ExtrapolationMode::None
    )
        : Interpolator<T>(
            std::move(y),
            std::move(s),
            extrapolate
        ),
          dy_dx_(std::move(dy_dx)) {
        check();
    }

    // Compatibility overloads with bool (true -> Polynomial, false -> None)
    /**
     * @~english
     * @brief Construct a CubicHermiteInterpolator instance.
     * @param x Strictly increasing finite sample coordinates.
     * @param y Sample values in knot order.
     * @param dy_dx First derivatives at the knots, in physical coordinates.
     * @param extrapolate Legacy flag: true selects Polynomial, false selects None.
     * @~french
     * @brief Construit une instance de CubicHermiteInterpolator.
     * @param x Abscisses des échantillons, finies et strictement croissantes.
     * @param y Valeurs échantillonnées dans l'ordre des nœuds.
     * @param dy_dx Dérivées premières aux nœuds, en coordonnées physiques.
     * @param extrapolate Indicateur historique : vrai sélectionne Polynomial, faux sélectionne None.
     * @~
     */
    CubicHermiteInterpolator(
        std::shared_ptr<const std::vector<double>> x,
        std::shared_ptr<const std::vector<T>> y,
        std::shared_ptr<const std::vector<T>> dy_dx,
        bool extrapolate
    )
        : CubicHermiteInterpolator(
            std::move(x),
            std::move(y),
            std::move(dy_dx),
            Interpolator<T>::from_bool(extrapolate)
        ) {}

    /**
     * @~english
     * @brief Construct a CubicHermiteInterpolator instance.
     * @param y Sample values in knot order.
     * @param dy_dx First derivatives at the knots, in physical coordinates.
     * @param s Shared interval search defining the knot grid.
     * @param extrapolate Legacy flag: true selects Polynomial, false selects None.
     * @~french
     * @brief Construit une instance de CubicHermiteInterpolator.
     * @param y Valeurs échantillonnées dans l'ordre des nœuds.
     * @param dy_dx Dérivées premières aux nœuds, en coordonnées physiques.
     * @param s Recherche d'intervalle partagée définissant la grille.
     * @param extrapolate Indicateur historique : vrai sélectionne Polynomial, faux sélectionne None.
     * @~
     */
    CubicHermiteInterpolator(
        std::shared_ptr<const std::vector<T>> y,
        std::shared_ptr<const std::vector<T>> dy_dx,
        std::shared_ptr<IntervalSearch> s,
        bool extrapolate
    )
        : CubicHermiteInterpolator(
            std::move(y),
            std::move(dy_dx),
            std::move(s),
            Interpolator<T>::from_bool(extrapolate)
        ) {}

    void check() {
        if (!dy_dx_) {
            INTERP_ERROR(
                "CubicHermiteInterpolator: slopes null"
            );
        }

        if (dy_dx_->size() != y_->size()) {
            INTERP_ERROR(
                "CubicHermiteInterpolator: slopes.size() mismatch"
            );
        }
    }

    /**
     * @~english
     * @brief Evaluate the interpolant at the query coordinate.
     * @param X Query coordinate(s).
     * @return Interpolated value.
     * @~french
     * @brief Évalue l'interpolant à la coordonnée demandée.
     * @param X Coordonnée(s) d'évaluation.
     * @return Valeur interpolée.
     * @~
     */
    T eval(double X) const override {
        INTERPOLATION_DETAIL_ZONE("CubicHermiteInterpolator::eval");
        if (extrapolate_mode_ == ExtrapolationMode::Linear && (X < x_->front() || X > x_->back())) {
            this->search(X);
            const size_t k = X < x_->front() ? 0 : x_->size()-1;
            return (*y_)[k] + (*dy_dx_)[k] * (X - (*x_)[k]);
        }
        int i;
        double h;
        double t;

        coefficients(X, i, h, t);

        const auto w = core::hermite_weights<1>(t, h, 0);
        return (*y_)[i] * w[0]
            + (*dy_dx_)[i] * w[1]
            + (*y_)[i + 1] * w[2]
            + (*dy_dx_)[i + 1] * w[3];
    }

    /**
     * @~english
     * @brief Evaluate the first derivative in physical coordinates.
     * @param X Query coordinate(s).
     * @return First derivative (partial derivative for a multidimensional query).
     * @~french
     * @brief Évalue la dérivée première en coordonnées physiques.
     * @param X Coordonnée(s) d'évaluation.
     * @return Dérivée première (partielle en plusieurs dimensions).
     * @~
     */
    T derivative(double X) const {
        if (extrapolate_mode_ == ExtrapolationMode::Linear && (X < x_->front() || X > x_->back())) {
            this->search(X);
            return X < x_->front() ? dy_dx_->front() : dy_dx_->back();
        }
        if (this->has_constant_extension_at(X)) {
            return this->zero_like_sample();
        }

        int i;
        double h;
        double t;

        coefficients(X, i, h, t);

        const auto w = core::hermite_weights<1>(t, h, 1);
        return (*y_)[i] * w[0]
            + (*dy_dx_)[i] * w[1]
            + (*y_)[i + 1] * w[2]
            + (*dy_dx_)[i + 1] * w[3];
    }

    /**
     * @~english
     * @brief Evaluate the second derivative in physical coordinates.
     * @param X Query coordinate(s).
     * @return Second derivative, possibly mixed.
     * @~french
     * @brief Évalue la dérivée seconde en coordonnées physiques.
     * @param X Coordonnée(s) d'évaluation.
     * @return Dérivée seconde, éventuellement mixte.
     * @~
     */
    T second_derivative(double X) const {
        if (extrapolate_mode_ == ExtrapolationMode::Linear && (X < x_->front() || X > x_->back())) {
            this->search(X);
            return this->zero_like_sample();
        }
        if (this->has_constant_extension_at(X)) {
            return this->zero_like_sample();
        }

        int i;
        double h;
        double t;

        coefficients(X, i, h, t);

        const auto w = core::hermite_weights<1>(t, h, 2);
        return (*y_)[i] * w[0]
            + (*dy_dx_)[i] * w[1]
            + (*y_)[i + 1] * w[2]
            + (*dy_dx_)[i + 1] * w[3];
    }
};

// ================================
// Quintic Hermite
// ================================

/**
 * @brief Piecewise quintic Hermite interpolator.
 *
 * Each segment is defined by:
 *
 *     y(x0),  y'(x0),  y''(x0)
 *     y(x1),  y'(x1),  y''(x1)
 *
 * The resulting polynomial is C2 continuous provided the supplied
 * derivatives are themselves continuous at the nodes.
 *
 * In ExtrapolationMode::None, both derivatives are zero strictly outside
 * the knot range. At an endpoint, they are taken from the adjacent segment
 * inside the domain.
 *
 * This is particularly useful for physical trajectories where:
 *
 *     position     = y
 *     velocity     = y'
 *     acceleration = y''
 *
 * T must support:
 *
 *     T * double
 *     T + T
 */
/** @~english
 * @brief Piecewise quintic interpolation matching values and two derivatives.
 * @tparam T Sample or coefficient value type supporting the arithmetic required by the algorithm.
 * @~french
 * @brief Interpolation quintique par morceaux raccordant valeurs et deux dérivées.
 * @tparam T Type des valeurs ou coefficients supportant les opérations requises par l'algorithme.
 * @~
 */
template <typename T>
class QuinticHermiteInterpolator : public Interpolator<T> {
protected:
    using Interpolator<T>::x_;
    using Interpolator<T>::y_;
    using Interpolator<T>::extrapolate_mode_;

    std::shared_ptr<const std::vector<T>> dy_dx_;
    std::shared_ptr<const std::vector<T>> d2y_dx2_;

    /**
     * @brief Get interval and normalized coordinate.
     */
    void coefficients(
        double X,
        int& i,
        double& h,
        double& t
    ) const {
        i = this->search(X);

        const double x0 = (*x_)[i];
        const double x1 = (*x_)[i + 1];

        h = x1 - x0;

        // Keep the Hermite coordinate dimensionless even for extreme extrapolation offsets.
        t = core::normalized_difference(X,x0,h);
        if (extrapolate_mode_ == ExtrapolationMode::None) { t = clamp(t, 0.0, 1.0); };
    }

public:
    /**
     * @~english
     * @brief Construct a QuinticHermiteInterpolator instance.
     * @param x Strictly increasing finite sample coordinates.
     * @param y Sample values in knot order.
     * @param dy_dx First derivatives at the knots, in physical coordinates.
     * @param d2y_dx2 Second derivatives at the knots, in physical coordinates.
     * @param extrapolate Extrapolation policy.
     * @~french
     * @brief Construit une instance de QuinticHermiteInterpolator.
     * @param x Abscisses des échantillons, finies et strictement croissantes.
     * @param y Valeurs échantillonnées dans l'ordre des nœuds.
     * @param dy_dx Dérivées premières aux nœuds, en coordonnées physiques.
     * @param d2y_dx2 Dérivées secondes aux nœuds, en coordonnées physiques.
     * @param extrapolate Politique d'extrapolation.
     * @~
     */
    QuinticHermiteInterpolator(
        std::shared_ptr<const std::vector<double>> x,
        std::shared_ptr<const std::vector<T>> y,
        std::shared_ptr<const std::vector<T>> dy_dx,
        std::shared_ptr<const std::vector<T>> d2y_dx2,
        ExtrapolationMode extrapolate = ExtrapolationMode::None
    )
        : Interpolator<T>(
            std::move(x),
            std::move(y),
            extrapolate
        ),
          dy_dx_(std::move(dy_dx)),
          d2y_dx2_(std::move(d2y_dx2)) {
        check();
    }

    /**
     * @~english
     * @brief Construct a QuinticHermiteInterpolator instance.
     * @param y Sample values in knot order.
     * @param dy_dx First derivatives at the knots, in physical coordinates.
     * @param d2y_dx2 Second derivatives at the knots, in physical coordinates.
     * @param s Shared interval search defining the knot grid.
     * @param extrapolate Extrapolation policy.
     * @~french
     * @brief Construit une instance de QuinticHermiteInterpolator.
     * @param y Valeurs échantillonnées dans l'ordre des nœuds.
     * @param dy_dx Dérivées premières aux nœuds, en coordonnées physiques.
     * @param d2y_dx2 Dérivées secondes aux nœuds, en coordonnées physiques.
     * @param s Recherche d'intervalle partagée définissant la grille.
     * @param extrapolate Politique d'extrapolation.
     * @~
     */
    QuinticHermiteInterpolator(
        std::shared_ptr<const std::vector<T>> y,
        std::shared_ptr<const std::vector<T>> dy_dx,
        std::shared_ptr<const std::vector<T>> d2y_dx2,
        std::shared_ptr<IntervalSearch> s,
        ExtrapolationMode extrapolate = ExtrapolationMode::None
    )
        : Interpolator<T>(
            std::move(y),
            std::move(s),
            extrapolate
        ),
          dy_dx_(std::move(dy_dx)),
          d2y_dx2_(std::move(d2y_dx2)) {
        check();
    }

    // Compatibility overloads with bool (true -> Polynomial, false -> None)
    /**
     * @~english
     * @brief Construct a QuinticHermiteInterpolator instance.
     * @param x Strictly increasing finite sample coordinates.
     * @param y Sample values in knot order.
     * @param dy_dx First derivatives at the knots, in physical coordinates.
     * @param d2y_dx2 Second derivatives at the knots, in physical coordinates.
     * @param extrapolate Legacy flag: true selects Polynomial, false selects None.
     * @~french
     * @brief Construit une instance de QuinticHermiteInterpolator.
     * @param x Abscisses des échantillons, finies et strictement croissantes.
     * @param y Valeurs échantillonnées dans l'ordre des nœuds.
     * @param dy_dx Dérivées premières aux nœuds, en coordonnées physiques.
     * @param d2y_dx2 Dérivées secondes aux nœuds, en coordonnées physiques.
     * @param extrapolate Indicateur historique : vrai sélectionne Polynomial, faux sélectionne None.
     * @~
     */
    QuinticHermiteInterpolator(
        std::shared_ptr<const std::vector<double>> x,
        std::shared_ptr<const std::vector<T>> y,
        std::shared_ptr<const std::vector<T>> dy_dx,
        std::shared_ptr<const std::vector<T>> d2y_dx2,
        bool extrapolate
    )
        : QuinticHermiteInterpolator(
            std::move(x),
            std::move(y),
            std::move(dy_dx),
            std::move(d2y_dx2),
            Interpolator<T>::from_bool(extrapolate)
        ) {}

    /**
     * @~english
     * @brief Construct a QuinticHermiteInterpolator instance.
     * @param y Sample values in knot order.
     * @param dy_dx First derivatives at the knots, in physical coordinates.
     * @param d2y_dx2 Second derivatives at the knots, in physical coordinates.
     * @param s Shared interval search defining the knot grid.
     * @param extrapolate Legacy flag: true selects Polynomial, false selects None.
     * @~french
     * @brief Construit une instance de QuinticHermiteInterpolator.
     * @param y Valeurs échantillonnées dans l'ordre des nœuds.
     * @param dy_dx Dérivées premières aux nœuds, en coordonnées physiques.
     * @param d2y_dx2 Dérivées secondes aux nœuds, en coordonnées physiques.
     * @param s Recherche d'intervalle partagée définissant la grille.
     * @param extrapolate Indicateur historique : vrai sélectionne Polynomial, faux sélectionne None.
     * @~
     */
    QuinticHermiteInterpolator(
        std::shared_ptr<const std::vector<T>> y,
        std::shared_ptr<const std::vector<T>> dy_dx,
        std::shared_ptr<const std::vector<T>> d2y_dx2,
        std::shared_ptr<IntervalSearch> s,
        bool extrapolate
    )
        : QuinticHermiteInterpolator(
            std::move(y),
            std::move(dy_dx),
            std::move(d2y_dx2),
            std::move(s),
            Interpolator<T>::from_bool(extrapolate)
        ) {}

    void check() {
        if (!dy_dx_) {
            INTERP_ERROR(
                "QuinticHermiteInterpolator: slopes null"
            );
        }

        if (!d2y_dx2_) {
            INTERP_ERROR(
                "QuinticHermiteInterpolator: second slopes null"
            );
        }

        if (dy_dx_->size() != y_->size()) {
            INTERP_ERROR(
                "QuinticHermiteInterpolator: "
                "slopes.size() mismatch"
            );
        }

        if (d2y_dx2_->size() != y_->size()) {
            INTERP_ERROR(
                "QuinticHermiteInterpolator: "
                "second slopes.size() mismatch"
            );
        }
    }

    /**
     * @~english
     * @brief Evaluate the interpolant at the query coordinate.
     * @param X Query coordinate(s).
     * @return Interpolated value.
     * @~french
     * @brief Évalue l'interpolant à la coordonnée demandée.
     * @param X Coordonnée(s) d'évaluation.
     * @return Valeur interpolée.
     * @~
     */
    T eval(double X) const override {
        INTERPOLATION_DETAIL_ZONE("QuinticHermiteInterpolator::eval");
        if (extrapolate_mode_ == ExtrapolationMode::Linear && (X < x_->front() || X > x_->back())) {
            this->search(X);
            const size_t k = X < x_->front() ? 0 : x_->size()-1;
            return (*y_)[k] + (*dy_dx_)[k] * (X - (*x_)[k]);
        }
        int i;
        double h;
        double t;

        coefficients(X, i, h, t);

        const auto w = core::hermite_weights<2>(t, h, 0);
        return (*y_)[i] * w[0]
            + (*dy_dx_)[i] * w[1]
            + (*d2y_dx2_)[i] * w[2]
            + (*y_)[i + 1] * w[3]
            + (*dy_dx_)[i + 1] * w[4]
            + (*d2y_dx2_)[i + 1] * w[5];
    }

    /**
     * @~english
     * @brief Evaluate the first derivative in physical coordinates.
     * @param X Query coordinate(s).
     * @return First derivative (partial derivative for a multidimensional query).
     * @~french
     * @brief Évalue la dérivée première en coordonnées physiques.
     * @param X Coordonnée(s) d'évaluation.
     * @return Dérivée première (partielle en plusieurs dimensions).
     * @~
     */
    T derivative(double X) const {
        if (extrapolate_mode_ == ExtrapolationMode::Linear && (X < x_->front() || X > x_->back())) {
            this->search(X);
            return X < x_->front() ? dy_dx_->front() : dy_dx_->back();
        }
        if (this->has_constant_extension_at(X)) {
            return this->zero_like_sample();
        }

        int i;
        double h;
        double t;

        coefficients(X, i, h, t);

        const auto w = core::hermite_weights<2>(t, h, 1);
        return (*y_)[i] * w[0]
            + (*dy_dx_)[i] * w[1]
            + (*d2y_dx2_)[i] * w[2]
            + (*y_)[i + 1] * w[3]
            + (*dy_dx_)[i + 1] * w[4]
            + (*d2y_dx2_)[i + 1] * w[5];
    }

    /**
     * @~english
     * @brief Evaluate the second derivative in physical coordinates.
     * @param X Query coordinate(s).
     * @return Second derivative, possibly mixed.
     * @~french
     * @brief Évalue la dérivée seconde en coordonnées physiques.
     * @param X Coordonnée(s) d'évaluation.
     * @return Dérivée seconde, éventuellement mixte.
     * @~
     */
    T second_derivative(double X) const {
        if (extrapolate_mode_ == ExtrapolationMode::Linear && (X < x_->front() || X > x_->back())) {
            this->search(X);
            return this->zero_like_sample();
        }
        if (this->has_constant_extension_at(X)) {
            return this->zero_like_sample();
        }

        int i;
        double h;
        double t;

        coefficients(X, i, h, t);

        const auto w = core::hermite_weights<2>(t, h, 2);
        return (*y_)[i] * w[0]
            + (*dy_dx_)[i] * w[1]
            + (*d2y_dx2_)[i] * w[2]
            + (*y_)[i + 1] * w[3]
            + (*dy_dx_)[i + 1] * w[4]
            + (*d2y_dx2_)[i + 1] * w[5];
    }
};

// ================================
// Catmull-Rom
// ================================

/**
 * @brief Catmull-Rom spline.
 *
 * Slopes are estimated from neighbouring values.
 */
/** @~english
 * @brief Piecewise cubic interpolation with slopes estimated from samples.
 * @tparam T Sample or coefficient value type supporting the arithmetic required by the algorithm.
 * @~french
 * @brief Interpolation cubique par morceaux avec pentes estimées à partir des échantillons.
 * @tparam T Type des valeurs ou coefficients supportant les opérations requises par l'algorithme.
 * @~
 */
template <typename T>
class CatmullRomInterpolator : public Interpolator<T> {
    using Interpolator<T>::y_;
    using Interpolator<T>::x_;
    using Interpolator<T>::extrapolate_mode_;

public:
    /**
     * @~english
     * @brief Construct a CatmullRomInterpolator instance.
     * @param x Strictly increasing finite sample coordinates.
     * @param y Sample values in knot order.
     * @param extrapolate Extrapolation policy.
     * @~french
     * @brief Construit une instance de CatmullRomInterpolator.
     * @param x Abscisses des échantillons, finies et strictement croissantes.
     * @param y Valeurs échantillonnées dans l'ordre des nœuds.
     * @param extrapolate Politique d'extrapolation.
     * @~
     */
    CatmullRomInterpolator(
        std::shared_ptr<const std::vector<double>> x,
        std::shared_ptr<const std::vector<T>> y,
        ExtrapolationMode extrapolate = ExtrapolationMode::None
    )
        : Interpolator<T>(
            std::move(x),
            std::move(y),
            extrapolate
        ) {}

    /**
     * @~english
     * @brief Construct a CatmullRomInterpolator instance.
     * @param y Sample values in knot order.
     * @param s Shared interval search defining the knot grid.
     * @param extrapolate Extrapolation policy.
     * @~french
     * @brief Construit une instance de CatmullRomInterpolator.
     * @param y Valeurs échantillonnées dans l'ordre des nœuds.
     * @param s Recherche d'intervalle partagée définissant la grille.
     * @param extrapolate Politique d'extrapolation.
     * @~
     */
    CatmullRomInterpolator(
        std::shared_ptr<const std::vector<T>> y,
        std::shared_ptr<IntervalSearch> s,
        ExtrapolationMode extrapolate = ExtrapolationMode::None
    )
        : Interpolator<T>(
            std::move(y),
            std::move(s),
            extrapolate
        ) {}
    
    /**
     * @~english
     * @brief Construct a CatmullRomInterpolator instance.
     * @param x Strictly increasing finite sample coordinates.
     * @param y Sample values in knot order.
     * @param extrapolate Legacy flag: true selects Polynomial, false selects None.
     * @~french
     * @brief Construit une instance de CatmullRomInterpolator.
     * @param x Abscisses des échantillons, finies et strictement croissantes.
     * @param y Valeurs échantillonnées dans l'ordre des nœuds.
     * @param extrapolate Indicateur historique : vrai sélectionne Polynomial, faux sélectionne None.
     * @~
     */
    CatmullRomInterpolator(
        std::shared_ptr<const std::vector<double>> x,
        std::shared_ptr<const std::vector<T>> y,
        bool extrapolate
    ) 
        : CatmullRomInterpolator(
            std::move(x),
            std::move(y),
            Interpolator<T>::from_bool(extrapolate)) {}

    /**
     * @~english
     * @brief Construct a CatmullRomInterpolator instance.
     * @param y Sample values in knot order.
     * @param s Shared interval search defining the knot grid.
     * @param extrapolate Legacy flag: true selects Polynomial, false selects None.
     * @~french
     * @brief Construit une instance de CatmullRomInterpolator.
     * @param y Valeurs échantillonnées dans l'ordre des nœuds.
     * @param s Recherche d'intervalle partagée définissant la grille.
     * @param extrapolate Indicateur historique : vrai sélectionne Polynomial, faux sélectionne None.
     * @~
     */
    CatmullRomInterpolator(
        std::shared_ptr<const std::vector<T>> y,
        std::shared_ptr<IntervalSearch> s,
        bool extrapolate
    ) 
        : CatmullRomInterpolator(
            std::move(y),
            std::move(s),
            Interpolator<T>::from_bool(extrapolate)) {}

private:
    T evaluate(double X, unsigned order) const {
        INTERPOLATION_DETAIL_ZONE("CatmullRomInterpolator::evaluate");
        const int i = this->search(X);
        if (order && this->has_constant_extension_at(X)) return this->zero_like_sample();

        const double x0 = (*x_)[i];
        const double x1 = (*x_)[i + 1];

        const double xm1 =
            (i == 0)
                ? (*x_)[0]
                : (*x_)[i - 1];

        const double x2 =
            (i + 2 >= static_cast<int>(y_->size()))
                ? (*x_)[i + 1]
                : (*x_)[i + 2];

        double h = x1 - x0;
        // Avoid overflow in the offset before evaluating the dimensionless Hermite basis.
        double t = core::normalized_difference(X,x0,h);
        if (extrapolate_mode_ == ExtrapolationMode::None) {
            t = clamp(t, 0.0, 1.0);
        }

        const T ym1 =
            (i == 0)
                ? (*y_)[0]
                : (*y_)[i - 1];

        const T y2 =
            (i + 2 >= static_cast<int>(y_->size()))
                ? (*y_)[i + 1]
                : (*y_)[i + 2];

        const T y0 = (*y_)[i];
        const T y1 = (*y_)[i + 1];

        // Two-interval secants may have an overflowing span or sample difference.
        // Use robust ratios so representable endpoint tangents are retained.
        const T m0 = core::divided_difference(ym1,y1,xm1,x1);
        const T m1 = core::divided_difference(y0,y2,x0,x2);

        if (extrapolate_mode_ == ExtrapolationMode::Linear) {
            if (X < x_->front() || X > x_->back()) {
                if (order == 2) return this->zero_like_sample();
                if (order == 1) return X < x_->front() ? m0 : m1;
                if (X < x_->front()) return y0 + m0 * (X - x0);
                return y1 + m1 * (X - x1);
            }
        }
        const auto w = core::hermite_weights<1>(t, h, order);
        return y0 * w[0] + m0 * w[1] + y1 * w[2] + m1 * w[3];
    }
public:
    /**
     * @~english
     * @brief Evaluate the interpolant at the query coordinate.
     * @param X Query coordinate(s).
     * @return Interpolated value.
     * @~french
     * @brief Évalue l'interpolant à la coordonnée demandée.
     * @param X Coordonnée(s) d'évaluation.
     * @return Valeur interpolée.
     * @~
     */
    T eval(double X) const override { return evaluate(X,0); }
    /** @~english
     * @brief Analytic first derivative with the selected extrapolation policy.
     * @param X Query coordinate.
     * @return First derivative.
     * @~french
     * @brief Dérivée première analytique selon la politique d'extrapolation.
     * @param X Coordonnée d'évaluation.
     * @return Dérivée première.
     * @~
     */
    T derivative(double X) const { return evaluate(X,1); }
    /** @~english
     * @brief Piecewise second derivative; right interval at interior knots.
     * @param X Query coordinate.
     * @return Second derivative.
     * @~french
     * @brief Dérivée seconde par morceaux ; intervalle droit aux nœuds intérieurs.
     * @param X Coordonnée d'évaluation.
     * @return Dérivée seconde.
     * @~
     */
    T second_derivative(double X) const { return evaluate(X,2); }

};

#if defined(INTERPOLATION_WITH_EIGEN) && INTERPOLATION_WITH_EIGEN
// Each coefficient row is the unhalved coefficient of T_k on [-1,1].
// Interior knots select the right segment. Construction owns all data.
/** @~english
 * @brief Piecewise Chebyshev polynomial representation; requires Eigen.
 * @tparam T Sample or coefficient value type supporting the arithmetic required by the algorithm.
 * @~french
 * @brief Représentation polynomiale de Chebyshev par morceaux ; nécessite Eigen.
 * @tparam T Type des valeurs ou coefficients supportant les opérations requises par l'algorithme.
 * @~
 */
template<class T>
class PiecewiseChebyshevInterpolator {
    /** @~english
     * @brief Dynamic double-precision matrix.
     * @~french
     * @brief Matrice dynamique en double précision.
     * @~
     */
    using Matrix=Eigen::MatrixXd;
    /** @~english
     * @brief Dynamic double-precision vector.
     * @~french
     * @brief Vecteur dynamique en double précision.
     * @~
     */
    using Vec=Eigen::VectorXd;
    struct Segment {
        Matrix coefficients,first,second;
    };
    std::vector<double> knots_;
    std::vector<Segment> segments_;
    T prototype_;
    ExtrapolationMode mode_;

    // Select the scalar or vector overload at compile time in C++14.
    static Eigen::Index component_count(const T& value) {
        return component_count(value, std::is_arithmetic<T>{});
    }

    static Eigen::Index component_count(const T&, std::true_type) {
        return 1;
    }

    static Eigen::Index component_count(const T& value, std::false_type) {
        return static_cast<Eigen::Index>(value.size());
    }

    static Vec to_eigen_vector(const T& value) {
        return to_eigen_vector(value, std::is_arithmetic<T>{});
    }

    static Vec to_eigen_vector(const T& value, std::true_type) {
        return Vec::Constant(1, static_cast<double>(value));
    }

    static Vec to_eigen_vector(const T& value, std::false_type) {
        Vec result(component_count(value));
        for (Eigen::Index i = 0; i < result.size(); ++i) {
            result[i] = value[i];
        }
        return result;
    }

    T from_eigen_vector(const Vec& value) const {
        return from_eigen_vector(value, std::is_arithmetic<T>{});
    }

    static T from_eigen_vector(const Vec& value, std::true_type) {
        return static_cast<T>(value[0]);
    }

    T from_eigen_vector(const Vec& value, std::false_type) const {
        T result = prototype_;
        for (Eigen::Index i = 0; i < value.size(); ++i) {
            result[i] = value[i];
        }
        return result;
    }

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
        // Map to the Chebyshev reference interval without overflowing the coordinate offset.
        return 2*(core::normalized_difference(x,a,b-a))-1;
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
            Vec v=to_eigen_vector(y[i]);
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
        INTERPOLATION_DETAIL_ZONE("PiecewiseChebyshevInterpolator::evaluate");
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
    /**
     * @~english
     * @brief Construct a PiecewiseChebyshevInterpolator instance.
     * @param knots Knot coordinates defining the polynomial representation.
     * @param coefficients Polynomial or spline coefficients in representation order.
     * @param prototype Value prototype defining the output shape.
     * @param mode Extrapolation policy.
     * @~french
     * @brief Construit une instance de PiecewiseChebyshevInterpolator.
     * @param knots Nœuds définissant la représentation polynomiale.
     * @param coefficients Coefficients polynomiaux ou de spline dans l'ordre de la représentation.
     * @param prototype Prototype de valeur définissant la forme du résultat.
     * @param mode Politique d'extrapolation.
     * @~
     */
    PiecewiseChebyshevInterpolator(std::vector<double> knots,std::vector<Matrix> coefficients,
                                  T prototype,ExtrapolationMode mode=ExtrapolationMode::None)
        :knots_(std::move(knots)),prototype_(std::move(prototype)),mode_(mode) {
        validate_knots(knots_);
        auto dim=component_count(prototype_);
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
    /**
     * @~english
     * @brief Fit coefficients to the supplied samples using the Eigen-backed linear algebra implementation.
     * @param knots Knot vector or segment boundaries.
     * @param x Sample coordinates.
     * @param y Sample values.
     * @param degree Polynomial degree.
     * @param mode Extrapolation policy.
     * @return Constructed interpolator.
     * @~french
     * @brief Ajuste les coefficients aux échantillons fournis avec l'implémentation algébrique Eigen.
     * @param knots Vecteur de nœuds ou bornes des segments.
     * @param x Coordonnées des échantillons.
     * @param y Valeurs échantillonnées.
     * @param degree Degré polynomial.
     * @param mode Politique d'extrapolation.
     * @return Interpolateur construit.
     * @~
     */
    static PiecewiseChebyshevInterpolator fit(const std::vector<double>& knots,
            const std::vector<double>& x,const std::vector<T>& y,int degree,
            ExtrapolationMode mode=ExtrapolationMode::None) {
        INTERPOLATION_DETAIL_ZONE("PiecewiseChebyshevInterpolator::fit");
        validate_knots(knots);
        validate_knots(x);
        if(x.size()!=y.size() || x.front()<knots.front() || x.back()>knots.back())
            INTERP_ERROR("Chebyshev: invalid sample domain");
        auto dim=component_count(y.front());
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
    /**
     * @~english
     * @brief Construct a piecewise Chebyshev approximation by adaptive subdivision.
     * @param f Callable evaluated at sample coordinates.
     * @param a Lower interval endpoint.
     * @param b Upper interval endpoint.
     * @param degree Polynomial degree.
     * @param atol Absolute approximation tolerance.
     * @param rtol Relative approximation tolerance.
     * @param max_depth Maximum subdivision depth.
     * @param mode Extrapolation policy.
     * @return Constructed interpolator.
     * @~french
     * @brief Construit une approximation de Chebyshev par morceaux par subdivision adaptative.
     * @param f Fonction évaluée aux coordonnées échantillonnées.
     * @param a Borne inférieure de l'intervalle.
     * @param b Borne supérieure de l'intervalle.
     * @param degree Degré polynomial.
     * @param atol Tolérance absolue d'approximation.
     * @param rtol Tolérance relative d'approximation.
     * @param max_depth Profondeur maximale de subdivision.
     * @param mode Politique d'extrapolation.
     * @return Interpolateur construit.
     * @~
     */
    static PiecewiseChebyshevInterpolator approximate(F f,double a,double b,int degree,
            double atol,double rtol=0.,int max_depth=16,
            ExtrapolationMode mode=ExtrapolationMode::None) {
        INTERPOLATION_DETAIL_ZONE("PiecewiseChebyshevInterpolator::approximate");
        validate_knots({a,b});
        if(degree<1 || degree>1024 || !std::isfinite(atol) || !std::isfinite(rtol)
           || atol<0 || rtol<0 || (atol==0 && rtol==0) || max_depth<0 || max_depth>24)
            INTERP_ERROR("Chebyshev: invalid approximation options");
        T prototype=f(a);
        auto dim=component_count(prototype);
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
                Vec actual=to_eigen_vector(f(l+(r-l)*(.5+.5*u)));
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

    /**
     * @~english
     * @brief Evaluate the interpolant at the query coordinate.
     * @param x Query coordinate(s).
     * @return Interpolated value.
     * @~french
     * @brief Évalue l'interpolant à la coordonnée demandée.
     * @param x Coordonnée(s) d'évaluation.
     * @return Valeur interpolée.
     * @~
     */
    T eval(double x) const { return from_eigen_vector(evaluate(x,0)); }
    /**
     * @~english
     * @brief Evaluate the first derivative in physical coordinates.
     * @param x Query coordinate(s).
     * @return First derivative (partial derivative for a multidimensional query).
     * @~french
     * @brief Évalue la dérivée première en coordonnées physiques.
     * @param x Coordonnée(s) d'évaluation.
     * @return Dérivée première (partielle en plusieurs dimensions).
     * @~
     */
    T derivative(double x) const { return from_eigen_vector(evaluate(x,1)); }
    /**
     * @~english
     * @brief Evaluate the second derivative in physical coordinates.
     * @param x Query coordinate(s).
     * @return Second derivative, possibly mixed.
     * @~french
     * @brief Évalue la dérivée seconde en coordonnées physiques.
     * @param x Coordonnée(s) d'évaluation.
     * @return Dérivée seconde, éventuellement mixte.
     * @~
     */
    T second_derivative(double x) const { return from_eigen_vector(evaluate(x,2)); }
    /**
     * @~english
     * @brief Evaluate queries in input order.
     * @param x Query coordinate(s).
     * @return One interpolated value per query.
     * @~french
     * @brief Évalue les requêtes dans leur ordre d'entrée.
     * @param x Coordonnée(s) d'évaluation.
     * @return Une valeur interpolée par requête.
     * @~
     */
    std::vector<T> eval_batch(const std::vector<double>& x) const {
        INTERPOLATION_DETAIL_ZONE("PiecewiseChebyshevInterpolator::eval_batch");
        std::vector<T> out; out.reserve(x.size());
        for(double q:x) out.push_back(eval(q));
        return out;
    }
    /** @~english
     * @brief Evaluate a contiguous array of queries in input order.
     * @param x Input array of at least n queries.
     * @param n Number of queries.
     * @param out Writable array of at least n values.
     * @~french
     * @brief Évalue un tableau contigu de requêtes dans l'ordre d'entrée.
     * @param x Tableau d'au moins n requêtes.
     * @param n Nombre de requêtes.
     * @param out Tableau accessible en écriture d'au moins n valeurs.
     * @~
     */
    void eval_batch(const double* x,int n,T* out) const {
        INTERPOLATION_DETAIL_ZONE("PiecewiseChebyshevInterpolator::eval_batch");
        core::validate_batch(x,n,out);
        for(int i=0;i<n;++i) out[i]=eval(x[i]);
    }
    /** @~english
     * @brief Return stored knot coordinates.
     * @~french
     * @brief Renvoie : Coordonnées des nœuds stockés.
     * @~
     */
    const std::vector<double>& xdata() const { return knots_; }
    /** @~english
     * @brief Return stored coefficients in representation order.
     * @param i Zero-based segment index.
     * @~french
     * @brief Renvoie : Coefficients stockés dans l'ordre de représentation.
     * @param i Indice du segment, à partir de zéro.
     * @~
     */
    const Matrix& coefficients(size_t i) const { return segments_.at(i).coefficients; }
};
#endif


// ================================
// Rectilinear grids and multilinear interpolation
// ================================
namespace core {

/** Immutable Cartesian product of finite, strictly increasing axes.
 * Flattening is last-axis-fastest. Each axis contains at least two nodes.
 */
/** @~english
 * @brief Owns rectilinear axes and checked last-axis-fastest indexing.
 * @tparam N Number of spatial dimensions.
 * @~french
 * @brief Possède les axes rectilignes et l'indexation contrôlée, dernier axe variant le plus vite.
 * @tparam N Nombre de dimensions spatiales.
 * @~
 */
template <size_t N>
class RectilinearGrid {
    static_assert(N > 0, "Grid dimension must be positive");
public:
    /** @~english
     * @brief Coordinate arrays for each axis.
     * @~french
     * @brief Tableaux de coordonnées par axe.
     * @~
     */
    using Axes = std::array<std::vector<double>, N>;
    /** @~english
     * @brief Physical coordinate vector.
     * @~french
     * @brief Vecteur de coordonnées physiques.
     * @~
     */
    using Point = std::array<double, N>;
    /** @~english
     * @brief Multi-index of the representation.
     * @~french
     * @brief Multi-indice de la représentation.
     * @~
     */
    using Index = std::array<size_t, N>;
    /** @~english
     * @brief Rectilinear cell location and geometry.
     * @~french
     * @brief Localisation et géométrie d'une cellule rectiligne.
     * @~
     */
    struct Cell {
        /** @~english
         * @brief Lower corner indices.
         * @~french
         * @brief Indices du coin inférieur.
         * @~
         */
        Index lower;
        /** @~english
         * @brief Normalized cell coordinates.
         * @~french
         * @brief Coordonnées normalisées de la cellule.
         * @~
         */
        Point fraction;
        /** @~english
         * @brief Physical cell widths.
         * @~french
         * @brief Largeurs physiques de la cellule.
         * @~
         */
        Point width;
        /** @~english
         * @brief Axes clamped by the extrapolation policy.
         * @~french
         * @brief Axes bornés par la politique d'extrapolation.
         * @~
         */
        std::array<bool,N> clamped;
        /** @~english
         * @brief Flat offset of the lower corner.
         * @~french
         * @brief Indice linéaire du coin inférieur.
         * @~
         */
        size_t offset;
    };
private:
    Axes axes_;
    Index shape_{}, strides_{};
    size_t size_ = 1;
public:
    /**
     * @~english
     * @brief Construct a RectilinearGrid instance.
     * @param axes Coordinate vectors for each axis.
     * @~french
     * @brief Construit une instance de RectilinearGrid.
     * @param axes Vecteurs de coordonnées de chaque axe.
     * @~
     */
    explicit RectilinearGrid(Axes axes) : axes_(std::move(axes)) {
        for (size_t d=N; d-- > 0;) {
            const auto& a=axes_[d];
            if (a.size()<2 || !std::isfinite(a.front()))
                INTERP_ERROR("RectilinearGrid: invalid axis");
            for (size_t j=1;j<a.size();++j)
                if (!(a[j]>a[j-1]) || !std::isfinite(a[j]) ||
                    !std::isfinite(a[j]-a[j-1]))
                    INTERP_ERROR("RectilinearGrid: invalid axis");
            shape_[d]=a.size();
            strides_[d]=size_;
            if (size_>std::numeric_limits<size_t>::max()/a.size())
                INTERP_ERROR("RectilinearGrid: shape overflow");
            size_*=a.size();
        }
    }
    /** @~english
     * @brief Return coordinate vectors of the grid axes.
     * @~french
     * @brief Renvoie : Vecteurs de coordonnées des axes de la grille.
     * @~
     */
    const Axes& axes() const { return axes_; }
    /** @~english
     * @brief Return number of nodes along each axis.
     * @~french
     * @brief Renvoie : Nombre de nœuds selon chaque axe.
     * @~
     */
    const Index& shape() const { return shape_; }
    /** @~english
     * @brief Return flat indexing strides, last axis fastest.
     * @~french
     * @brief Renvoie : Pas d'indexation linéaire, dernier axe variant le plus vite.
     * @~
     */
    const Index& strides() const { return strides_; }
    /** @~english
     * @brief Return number of entries in the represented collection.
     * @~french
     * @brief Renvoie : Nombre d'éléments de la collection représentée.
     * @~
     */
    size_t size() const { return size_; }

    /**
     * @~english
     * @brief Convert a checked multi-index to a flat last-axis-fastest offset.
     * @param index Grid node multi-index.
     * @return Flat offset.
     * @~french
     * @brief Convertit un multi-indice contrôlé en indice linéaire, dernier axe variant le plus vite.
     * @param index Multi-indice du nœud.
     * @return Indice linéaire.
     * @~
     */
    size_t flat_index(const Index& index) const {
        size_t offset=0;
        for(size_t d=0;d<N;++d) {
            if(index[d]>=shape_[d]) INTERP_ERROR("RectilinearGrid: index outside grid");
            offset+=index[d]*strides_[d];
        }
        return offset;
    }

    /**
     * @~english
     * @brief Locate the rectilinear cell and compute local fractions.
     * @param point Physical query point.
     * @param mode Extrapolation policy.
     * @return Cell descriptor.
     * @~french
     * @brief Localise la cellule rectiligne et calcule les fractions locales.
     * @param point Point physique.
     * @param mode Politique d'extrapolation.
     * @return Descripteur de cellule.
     * @~
     */
    Cell locate(const Point& point, ExtrapolationMode mode) const {
        INTERPOLATION_DETAIL_ZONE("RectilinearGrid::locate");
        Cell c{};
        for(size_t d=0;d<N;++d) {
            const auto& a=axes_[d];
            double q=point[d];
            if(!std::isfinite(q)) INTERP_ERROR("RectilinearGrid: nonfinite query");
            const bool outside=q<a.front() || q>a.back();
            if(outside && mode==ExtrapolationMode::Throw)
                INTERP_ERROR("RectilinearGrid: query outside grid");
            c.clamped[d]=outside && mode==ExtrapolationMode::None;
            if(c.clamped[d]) q=clamp(q,a.front(),a.back());
            const size_t i=q<=a.front()?0:q>=a.back()?a.size()-2:
                static_cast<size_t>(std::upper_bound(a.begin(),a.end(),q)-a.begin()-1);
            c.lower[d]=i;
            c.width[d]=a[i+1]-a[i];
            // Compute the cell fraction without overflowing an extrapolated coordinate difference.
            c.fraction[d]=core::normalized_difference(q,a[i],c.width[d]);
            if(!std::isfinite(c.fraction[d]))
                INTERP_ERROR("RectilinearGrid: coordinate overflow");
            c.offset+=i*strides_[d];
        }
        return c;
    }
};
} // namespace core

/** Multilinear interpolation on a rectilinear grid.
 * Linear and Polynomial both continue the boundary multilinear cell.
 * None clamps each coordinate independently; Throw rejects outside points.
 * At interior knots, derivatives use the cell on the right.
 */
/** @~english
 * @brief Multilinear interpolation on a rectilinear grid.
 * @tparam T Sample or coefficient value type supporting the arithmetic required by the algorithm.
 * @tparam N Number of spatial dimensions.
 * @~french
 * @brief Interpolation multilinéaire sur grille rectiligne.
 * @tparam T Type des valeurs ou coefficients supportant les opérations requises par l'algorithme.
 * @tparam N Nombre de dimensions spatiales.
 * @~
 */
template <typename T, size_t N>
class MultilinearInterpolator {
    static_assert(N>0 && N<std::numeric_limits<size_t>::digits,
                  "Multilinear stencil size must fit size_t");
public:
    /** @~english
     * @brief Underlying grid type.
     * @~french
     * @brief Type de grille sous-jacente.
     * @~
     */
    using Grid=core::RectilinearGrid<N>;
    /** @~english
     * @brief Physical coordinate vector.
     * @~french
     * @brief Vecteur de coordonnées physiques.
     * @~
     */
    using Point=typename Grid::Point;
    /** @~english
     * @brief Coordinate arrays for each axis.
     * @~french
     * @brief Tableaux de coordonnées par axe.
     * @~
     */
    using Axes=typename Grid::Axes;
private:
    std::shared_ptr<const Grid> grid_;
    std::shared_ptr<const std::vector<T>> values_;
    ExtrapolationMode mode_;
    /** @~english
     * @brief Cell descriptor or vertex connectivity.
     * @~french
     * @brief Descripteur de cellule ou connectivité des sommets.
     * @~
     */
    using Cell=typename Grid::Cell;

    // Recursive tensor contraction; no per-query heap allocation for scalar T.
    T contract(const Cell& c, size_t d, size_t offset, size_t derivative_axis) const {
        if(d==N) return (*values_)[offset];
        const size_t stride=grid_->strides()[d];
        const T a=contract(c,d+1,offset,derivative_axis);
        const T b=contract(c,d+1,offset+stride,derivative_axis);
        // Differentiate the contracted samples without amplifying them before cancellation.
        if(d==derivative_axis)
            return core::scaled_difference(a,b,1.0/c.width[d]);
        return lerp(a,b,c.fraction[d]);
    }
    T partial(const Cell& c,size_t axis) const {
        INTERPOLATION_DETAIL_ZONE("MultilinearInterpolator::partial");
        if(c.clamped[axis]) return values_->front()*0.0;
        if(!std::isfinite(1.0/c.width[axis]))
            INTERP_ERROR("MultilinearInterpolator: derivative overflow");
        return contract(c,0,c.offset,axis);
    }
    template<size_t... I>
    std::array<T,N> gradient_impl(const Cell& c,std::index_sequence<I...>) const {
        return {{partial(c,I)...}};
    }
public:
    /**
     * @~english
     * @brief Construct a MultilinearInterpolator instance.
     * @param grid Shared immutable rectilinear grid.
     * @param values Sample values in the ordering defined by the grid or mesh.
     * @param mode Extrapolation policy.
     * @~french
     * @brief Construit une instance de MultilinearInterpolator.
     * @param grid Grille rectiligne immuable partagée.
     * @param values Valeurs dans l'ordre défini par la grille ou le maillage.
     * @param mode Politique d'extrapolation.
     * @~
     */
    MultilinearInterpolator(std::shared_ptr<const Grid> grid,
                            std::shared_ptr<const std::vector<T>> values,
                            ExtrapolationMode mode=ExtrapolationMode::None)
        : grid_(std::move(grid)),values_(std::move(values)),mode_(mode) {
        if(!grid_ || !values_ || grid_->size()!=values_->size())
            INTERP_ERROR("MultilinearInterpolator: invalid grid or values shape");
    }
    /**
     * @~english
     * @brief Construct a MultilinearInterpolator instance.
     * @param axes Coordinate vectors for each axis.
     * @param values Sample values in the ordering defined by the grid or mesh.
     * @param mode Extrapolation policy.
     * @~french
     * @brief Construit une instance de MultilinearInterpolator.
     * @param axes Vecteurs de coordonnées de chaque axe.
     * @param values Valeurs dans l'ordre défini par la grille ou le maillage.
     * @param mode Politique d'extrapolation.
     * @~
     */
    MultilinearInterpolator(Axes axes,std::vector<T> values,
                            ExtrapolationMode mode=ExtrapolationMode::None)
        : MultilinearInterpolator(std::make_shared<Grid>(std::move(axes)),
              std::make_shared<std::vector<T>>(std::move(values)),mode) {}
    /** @~english
     * @brief Return underlying immutable grid.
     * @~french
     * @brief Renvoie : Grille immuable sous-jacente.
     * @~
     */
    const Grid& grid() const { return *grid_; }
    /** @~english
     * @brief Return stored sample or nodal data in representation order.
     * @~french
     * @brief Renvoie : Données échantillonnées ou nodales dans l'ordre de représentation.
     * @~
     */
    const std::vector<T>& ydata() const { return *values_; }
    /**
     * @~english
     * @brief Evaluate the interpolant at the query coordinate.
     * @param point Query coordinate(s).
     * @return Interpolated value.
     * @~french
     * @brief Évalue l'interpolant à la coordonnée demandée.
     * @param point Coordonnée(s) d'évaluation.
     * @return Valeur interpolée.
     * @~
     */
    T eval(const Point& point) const {
        INTERPOLATION_DETAIL_ZONE("MultilinearInterpolator::eval");
        const auto c=grid_->locate(point,mode_);
        return contract(c,0,c.offset,N);
    }
    /**
     * @~english
     * @brief Evaluate the first derivative in physical coordinates.
     * @param point Query coordinate(s).
     * @param axis Zero-based derivative axis.
     * @return First derivative (partial derivative for a multidimensional query).
     * @~french
     * @brief Évalue la dérivée première en coordonnées physiques.
     * @param point Coordonnée(s) d'évaluation.
     * @param axis Indice de l'axe de dérivation, à partir de zéro.
     * @return Dérivée première (partielle en plusieurs dimensions).
     * @~
     */
    T derivative(const Point& point,size_t axis) const {
        if(axis>=N) INTERP_ERROR("MultilinearInterpolator: invalid derivative axis");
        return partial(grid_->locate(point,mode_),axis);
    }
    /**
     * @~english
     * @brief Evaluate all first partial derivatives in physical coordinates.
     * @param point Query point.
     * @return Derivatives in axis order.
     * @~french
     * @brief Évalue toutes les dérivées partielles premières en coordonnées physiques.
     * @param point Point d'évaluation.
     * @return Dérivées dans l'ordre des axes.
     * @~
     */
    std::array<T,N> gradient(const Point& point) const {
        return gradient_impl(grid_->locate(point,mode_),std::make_index_sequence<N>{});
    }
    /**
     * @~english
     * @brief Evaluate queries in input order.
     * @param points Query coordinate(s).
     * @return One interpolated value per query.
     * @~french
     * @brief Évalue les requêtes dans leur ordre d'entrée.
     * @param points Coordonnée(s) d'évaluation.
     * @return Une valeur interpolée par requête.
     * @~
     */
    std::vector<T> eval_batch(const std::vector<Point>& points) const {
        INTERPOLATION_DETAIL_ZONE("MultilinearInterpolator::eval_batch");
        std::vector<T> out;
        out.reserve(points.size());
        for(const auto& p:points) out.push_back(eval(p));
        return out;
    }
    /** @~english
     * @brief Evaluate a contiguous array of queries in input order.
     * @param points Input array of at least n queries.
     * @param n Number of queries.
     * @param out Writable array of at least n values.
     * @~french
     * @brief Évalue un tableau contigu de requêtes dans l'ordre d'entrée.
     * @param points Tableau d'au moins n requêtes.
     * @param n Nombre de requêtes.
     * @param out Tableau accessible en écriture d'au moins n valeurs.
     * @~
     */
    void eval_batch(const Point* points,size_t n,T* out) const {
        INTERPOLATION_DETAIL_ZONE("MultilinearInterpolator::eval_batch");
        core::validate_batch(points,n,out);
        for(size_t i=0;i<n;++i) out[i]=eval(points[i]);
    }
};

/** @~english
 * @brief Two-dimensional multilinear interpolation.
 * @tparam T Value type.
 * @~french
 * @brief Interpolation multilinéaire en dimension deux.
 * @tparam T Type des valeurs.
 * @~
 */
template<typename T>
using BilinearInterpolator=MultilinearInterpolator<T,2>;
/** @~english
 * @brief Three-dimensional multilinear interpolation.
 * @tparam T Value type.
 * @~french
 * @brief Interpolation multilinéaire en dimension trois.
 * @tparam T Type des valeurs.
 * @~
 */
template<typename T>
using TrilinearInterpolator=MultilinearInterpolator<T,3>;


// ================================
// Tensor-product Lagrange interpolation
// ================================
namespace core {
template<size_t... P> struct TensorStencilSize;
template<> struct TensorStencilSize<> {
    static constexpr size_t value=1;
};
template<size_t P,size_t... Rest>
struct TensorStencilSize<P,Rest...> {
    static_assert(P>0 && P<std::numeric_limits<size_t>::max(),
                  "Tensor degree must be positive and representable");
    static constexpr size_t tail=TensorStencilSize<Rest...>::value;
    static_assert(tail<=std::numeric_limits<size_t>::max()/(P+1),
                  "Tensor stencil size overflow");
    static constexpr size_t value=(P+1)*tail;
};
} // namespace core

/** Tensor Lagrange interpolation with one compile-time degree per axis.
 * Linear extrapolation applies the endpoint tangent independently along
 * each outside axis (tensor product of the extended one-dimensional bases).
 * None clamps coordinates; Polynomial continues the boundary stencil.
 */
/** @~english
 * @brief Tensor product of local Lagrange polynomials with per-axis degrees.
 * @tparam T Sample or coefficient value type supporting the arithmetic required by the algorithm.
 * @tparam Degrees Polynomial degrees along successive axes.
 * @~french
 * @brief Produit tensoriel de polynômes locaux de Lagrange de degrés propres à chaque axe.
 * @tparam T Type des valeurs ou coefficients supportant les opérations requises par l'algorithme.
 * @tparam Degrees Degrés polynomiaux selon les axes successifs.
 * @~
 */
template<typename T,size_t... Degrees>
class AnisotropicTensorLagrangeInterpolator {
    static constexpr size_t N=sizeof...(Degrees);
    static_assert(N>0,"Tensor dimension must be positive");
public:
    /** @~english
     * @brief Underlying grid type.
     * @~french
     * @brief Type de grille sous-jacente.
     * @~
     */
    using Grid=core::RectilinearGrid<N>;
    /** @~english
     * @brief Physical coordinate vector.
     * @~french
     * @brief Vecteur de coordonnées physiques.
     * @~
     */
    using Point=typename Grid::Point;
    /** @~english
     * @brief Coordinate arrays for each axis.
     * @~french
     * @brief Tableaux de coordonnées par axe.
     * @~
     */
    using Axes=typename Grid::Axes;
    /** @~english
     * @brief Derivative orders by axis.
     * @~french
     * @brief Ordres de dérivation par axe.
     * @~
     */
    using Orders=std::array<unsigned,N>;
    static constexpr size_t stencil_size() {
        return core::TensorStencilSize<Degrees...>::value;
    }
private:
    std::shared_ptr<const Grid> grid_;
    std::shared_ptr<const std::vector<T>> values_;
    ExtrapolationMode mode_;
    /** @~english
     * @brief Cell descriptor or vertex connectivity.
     * @~french
     * @brief Descripteur de cellule ou connectivité des sommets.
     * @~
     */
    using Cell=typename Grid::Cell;
    /** @~english
     * @brief Local basis weights.
     * @~french
     * @brief Poids locaux de base.
     * @~
     */
    using Weights=std::tuple<std::array<double,Degrees+1>...>;
    /** @~english
     * @brief Multi-index of the representation.
     * @~french
     * @brief Multi-indice de la représentation.
     * @~
     */
    using Index=typename Grid::Index;

    template<size_t D,size_t P>
    void prepare_axis(const Point& point,const Cell& cell,const Orders& orders,
                      Index& start,std::array<double,P+1>& weights) const {
        const auto& a=grid_->axes()[D];
        const size_t left=(P-1)/2;
        const size_t i=cell.lower[D];
        start[D]=std::min(i>left?i-left:0,a.size()-(P+1));
        std::array<double,P+1> nodes{};
        for(size_t j=0;j<=P;++j) nodes[j]=a[start[D]+j];
        const unsigned order=orders[D];
        if(order>2) INTERP_ERROR("TensorLagrange: derivative order must be 0, 1 or 2");
        const double q=point[D];
        const bool outside=q<a.front() || q>a.back();
        const double edge=clamp(q,a.front(),a.back());
        if(outside && mode_==ExtrapolationMode::None) {
            if(order) {weights.fill(0.0);return;}
            weights=core::lagrange_weights<P+1>(nodes,edge,0);
        } else if(outside && mode_==ExtrapolationMode::Linear) {
            if(order==2) {weights.fill(0.0);return;}
            weights=core::lagrange_weights<P+1>(nodes,edge,order);
            if(order==0) {
                const auto slope=core::lagrange_weights<P+1>(nodes,edge,1);
                for(size_t j=0;j<=P;++j) {
                    weights[j]+=(q-edge)*slope[j];
                    if(!std::isfinite(weights[j]))
                        INTERP_ERROR("TensorLagrange: extrapolation overflow");
                }
            }
        } else weights=core::lagrange_weights<P+1>(nodes,q,order);
    }

    template<size_t... I>
    void prepare(const Point& point,const Cell& cell,const Orders& orders,
                 Index& start,Weights& weights,std::index_sequence<I...>) const {
        int unused[]={0,(prepare_axis<I,Degrees>(point,cell,orders,start,
                                                  std::get<I>(weights)),0)...};
        (void)unused;
    }

    template<size_t D>
    typename std::enable_if<D==N,T>::type
    contract(const Weights&,size_t offset) const {return (*values_)[offset];}

    template<size_t D>
    typename std::enable_if<(D<N),T>::type
    contract(const Weights& weights,size_t offset) const {
        const auto& w=std::get<D>(weights);
        const size_t stride=grid_->strides()[D];
        T result=contract<D+1>(weights,offset)*w[0];
        for(size_t j=1;j<w.size();++j)
            result=result+contract<D+1>(weights,offset+j*stride)*w[j];
        return result;
    }

    template<size_t... I>
    std::array<T,N> gradient_impl(const Point& p,std::index_sequence<I...>) const {
        return {{derivative(p,I)...}};
    }
public:
    /**
     * @~english
     * @brief Construct a AnisotropicTensorLagrangeInterpolator instance.
     * @param grid Shared immutable rectilinear grid.
     * @param values Sample values in the ordering defined by the grid or mesh.
     * @param mode Extrapolation policy.
     * @~french
     * @brief Construit une instance de AnisotropicTensorLagrangeInterpolator.
     * @param grid Grille rectiligne immuable partagée.
     * @param values Valeurs dans l'ordre défini par la grille ou le maillage.
     * @param mode Politique d'extrapolation.
     * @~
     */
    AnisotropicTensorLagrangeInterpolator(std::shared_ptr<const Grid> grid,
            std::shared_ptr<const std::vector<T>> values,
            ExtrapolationMode mode=ExtrapolationMode::None)
        :grid_(std::move(grid)),values_(std::move(values)),mode_(mode) {
        if(!grid_ || !values_ || grid_->size()!=values_->size())
            INTERP_ERROR("TensorLagrange: invalid grid or values shape");
        const std::array<size_t,N> degrees{{Degrees...}};
        for(size_t d=0;d<N;++d) {
            const auto& a=grid_->axes()[d];
            const size_t p=degrees[d];
            if(a.size()<=p) INTERP_ERROR("TensorLagrange: insufficient axis nodes");
            for(size_t j=0;j<a.size()-p;++j) {
                const double h=a[j+p]-a[j];
                if(!std::isfinite(h)) INTERP_ERROR("TensorLagrange: stencil width overflow");
                double prev=0;
                for(size_t k=1;k<=p;++k) {
                    const double u=(a[j+k]-a[j])/h;
                    if(!(u>prev)) INTERP_ERROR("TensorLagrange: collapsed normalized nodes");
                    prev=u;
                }
            }
        }
    }
    /**
     * @~english
     * @brief Construct a AnisotropicTensorLagrangeInterpolator instance.
     * @param axes Coordinate vectors for each axis.
     * @param values Sample values in the ordering defined by the grid or mesh.
     * @param mode Extrapolation policy.
     * @~french
     * @brief Construit une instance de AnisotropicTensorLagrangeInterpolator.
     * @param axes Vecteurs de coordonnées de chaque axe.
     * @param values Valeurs dans l'ordre défini par la grille ou le maillage.
     * @param mode Politique d'extrapolation.
     * @~
     */
    AnisotropicTensorLagrangeInterpolator(Axes axes,std::vector<T> values,
            ExtrapolationMode mode=ExtrapolationMode::None)
        :AnisotropicTensorLagrangeInterpolator(
            std::make_shared<Grid>(std::move(axes)),
            std::make_shared<std::vector<T>>(std::move(values)),mode) {}

    /** @~english
     * @brief Return underlying immutable grid.
     * @~french
     * @brief Renvoie : Grille immuable sous-jacente.
     * @~
     */
    const Grid& grid() const {return *grid_;}
    /** @~english
     * @brief Return stored sample or nodal data in representation order.
     * @~french
     * @brief Renvoie : Données échantillonnées ou nodales dans l'ordre de représentation.
     * @~
     */
    const std::vector<T>& ydata() const {return *values_;}

    /**
     * @~english
     * @brief Evaluate the requested mixed partial derivative.
     * @param point Query coordinate(s).
     * @param orders Derivative order along each axis.
     * @return Derivative specified by the orders.
     * @~french
     * @brief Évalue la dérivée partielle mixte demandée.
     * @param point Coordonnée(s) d'évaluation.
     * @param orders Ordre de dérivation selon chaque axe.
     * @return Dérivée spécifiée par les ordres.
     * @~
     */
    T partial(const Point& point,const Orders& orders) const {
        INTERPOLATION_DETAIL_ZONE("AnisotropicTensorLagrangeInterpolator::partial");
        // Clamp only for locating the boundary cell. The basis handles extension.
        const auto cell=grid_->locate(point,mode_==ExtrapolationMode::Throw?
                                        mode_:ExtrapolationMode::None);
        Index start{};
        Weights weights{};
        prepare(point,cell,orders,start,weights,std::make_index_sequence<N>{});
        return contract<0>(weights,grid_->flat_index(start));
    }
    /**
     * @~english
     * @brief Evaluate the interpolant at the query coordinate.
     * @param point Query coordinate(s).
     * @return Interpolated value.
     * @~french
     * @brief Évalue l'interpolant à la coordonnée demandée.
     * @param point Coordonnée(s) d'évaluation.
     * @return Valeur interpolée.
     * @~
     */
    T eval(const Point& point) const {return partial(point,Orders{});}
    /**
     * @~english
     * @brief Evaluate the first derivative in physical coordinates.
     * @param point Query coordinate(s).
     * @param axis Zero-based derivative axis.
     * @return First derivative (partial derivative for a multidimensional query).
     * @~french
     * @brief Évalue la dérivée première en coordonnées physiques.
     * @param point Coordonnée(s) d'évaluation.
     * @param axis Indice de l'axe de dérivation, à partir de zéro.
     * @return Dérivée première (partielle en plusieurs dimensions).
     * @~
     */
    T derivative(const Point& point,size_t axis) const {
        if(axis>=N) INTERP_ERROR("TensorLagrange: invalid derivative axis");
        Orders orders{};orders[axis]=1;return partial(point,orders);
    }
    /**
     * @~english
     * @brief Evaluate the second derivative in physical coordinates.
     * @param point Query coordinate(s).
     * @param a Zero-based derivative axis.
     * @param b Zero-based derivative axis.
     * @return Second derivative, possibly mixed.
     * @~french
     * @brief Évalue la dérivée seconde en coordonnées physiques.
     * @param point Coordonnée(s) d'évaluation.
     * @param a Indice de l'axe de dérivation, à partir de zéro.
     * @param b Indice de l'axe de dérivation, à partir de zéro.
     * @return Dérivée seconde, éventuellement mixte.
     * @~
     */
    T second_derivative(const Point& point,size_t a,size_t b) const {
        if(a>=N || b>=N) INTERP_ERROR("TensorLagrange: invalid derivative axis");
        Orders orders{};++orders[a];++orders[b];return partial(point,orders);
    }
    /**
     * @~english
     * @brief Evaluate all first partial derivatives in physical coordinates.
     * @param point Query point.
     * @return Derivatives in axis order.
     * @~french
     * @brief Évalue toutes les dérivées partielles premières en coordonnées physiques.
     * @param point Point d'évaluation.
     * @return Dérivées dans l'ordre des axes.
     * @~
     */
    std::array<T,N> gradient(const Point& point) const {
        return gradient_impl(point,std::make_index_sequence<N>{});
    }
    /**
     * @~english
     * @brief Evaluate queries in input order.
     * @param points Query coordinate(s).
     * @return One interpolated value per query.
     * @~french
     * @brief Évalue les requêtes dans leur ordre d'entrée.
     * @param points Coordonnée(s) d'évaluation.
     * @return Une valeur interpolée par requête.
     * @~
     */
    std::vector<T> eval_batch(const std::vector<Point>& points) const {
        INTERPOLATION_DETAIL_ZONE("AnisotropicTensorLagrangeInterpolator::eval_batch");
        std::vector<T> out;out.reserve(points.size());
        for(const auto& p:points) out.push_back(eval(p));
        return out;
    }
    /** @~english
     * @brief Evaluate a contiguous array of queries in input order.
     * @param points Input array of at least n queries.
     * @param n Number of queries.
     * @param out Writable array of at least n values.
     * @~french
     * @brief Évalue un tableau contigu de requêtes dans l'ordre d'entrée.
     * @param points Tableau d'au moins n requêtes.
     * @param n Nombre de requêtes.
     * @param out Tableau accessible en écriture d'au moins n valeurs.
     * @~
     */
    void eval_batch(const Point* points,size_t n,T* out) const {
        INTERPOLATION_DETAIL_ZONE("AnisotropicTensorLagrangeInterpolator::eval_batch");
        core::validate_batch(points,n,out);
        for(size_t i=0;i<n;++i) out[i]=eval(points[i]);
    }
};

namespace core {
template<typename T,size_t P,typename Sequence> struct UniformTensor;
template<typename T,size_t P,size_t... I>
struct UniformTensor<T,P,std::index_sequence<I...>> {
    using type=AnisotropicTensorLagrangeInterpolator<T,(P+0*I)...>;
};
} // namespace core

/** @~english
 * @brief Tensor Lagrange interpolation with equal degree on every axis.
 * @tparam T Value type.
 * @~french
 * @brief Interpolation tensorielle de Lagrange de même degré sur chaque axe.
 * @tparam T Type des valeurs.
 * @~
 */
template<typename T,size_t N,size_t P>
using TensorLagrangeInterpolator=typename core::UniformTensor<
    T,P,std::make_index_sequence<N>>::type;

/** @~english
 * @brief Convenience alias for the Biquadratic specialization.
 * @tparam T Value type.
 * @~french
 * @brief Alias pratique de la spécialisation Biquadratic.
 * @tparam T Type des valeurs.
 * @~
 */
template<typename T>
using BiquadraticInterpolator=TensorLagrangeInterpolator<T,2,2>;
/** @~english
 * @brief Convenience alias for the BicubicLagrange specialization.
 * @tparam T Value type.
 * @~french
 * @brief Alias pratique de la spécialisation BicubicLagrange.
 * @tparam T Type des valeurs.
 * @~
 */
template<typename T>
using BicubicLagrangeInterpolator=TensorLagrangeInterpolator<T,2,3>;
/** @~english
 * @brief Convenience alias for the Triquadratic specialization.
 * @tparam T Value type.
 * @~french
 * @brief Alias pratique de la spécialisation Triquadratic.
 * @tparam T Type des valeurs.
 * @~
 */
template<typename T>
using TriquadraticInterpolator=TensorLagrangeInterpolator<T,3,2>;
/** @~english
 * @brief Convenience alias for the Tricubic specialization.
 * @tparam T Value type.
 * @~french
 * @brief Alias pratique de la spécialisation Tricubic.
 * @tparam T Type des valeurs.
 * @~
 */
template<typename T>
using TricubicInterpolator=TensorLagrangeInterpolator<T,3,3>;


namespace core {
/**
 * @~english
 * @brief Compute an integer power with overflow checking.
 * @param base Integer base.
 * @param n Nonnegative exponent.
 * @return Integer power.
 * @~french
 * @brief Calcule une puissance entière avec contrôle du débordement.
 * @param base Base entière.
 * @param n Exposant non négatif.
 * @return Puissance entière.
 * @~
 */
constexpr size_t checked_power(size_t base,size_t n) {
    size_t v=1;
    for(size_t i=0;i<n;++i) {
        if(v>std::numeric_limits<size_t>::max()/base) return 0;
        v*=base;
    }
    return v;
}

// Endpoint Hermite bases, ordered by endpoint then derivative order.

} // namespace core

/** Tensor Hermite interpolation with explicit mixed nodal derivatives.
 * R=1: cubic, R=2: quintic. Data are node-major, then derivative
 * multi-index in base R+1, last axis fastest (zero index is value).
 */
/** @~english
 * @brief Tensor product Hermite interpolation.
 * @tparam T Sample or coefficient value type supporting the arithmetic required by the algorithm.
 * @tparam N Number of spatial dimensions.
 * @tparam R Highest nodal derivative order (1 for cubic, 2 for quintic).
 * @~french
 * @brief Interpolation de Hermite par produit tensoriel.
 * @tparam T Type des valeurs ou coefficients supportant les opérations requises par l'algorithme.
 * @tparam N Nombre de dimensions spatiales.
 * @tparam R Ordre maximal de dérivée nodale (1 pour cubique, 2 pour quintique).
 * @~
 */
template<typename T,size_t N,unsigned R=1>
class TensorHermiteInterpolator {
    static_assert(N>0 && (R==1 || R==2),"Invalid Hermite dimension or order");
    static constexpr size_t K=R+1;
    static_assert(core::checked_power(2*K,N)!=0,"Hermite stencil overflow");
public:
    /** @~english
     * @brief Underlying grid type.
     * @~french
     * @brief Type de grille sous-jacente.
     * @~
     */
    using Grid=core::RectilinearGrid<N>;
    /** @~english
     * @brief Physical coordinate vector.
     * @~french
     * @brief Vecteur de coordonnées physiques.
     * @~
     */
    using Point=typename Grid::Point;
    /** @~english
     * @brief Coordinate arrays for each axis.
     * @~french
     * @brief Tableaux de coordonnées par axe.
     * @~
     */
    using Axes=typename Grid::Axes;
    /** @~english
     * @brief Derivative orders by axis.
     * @~french
     * @brief Ordres de dérivation par axe.
     * @~
     */
    using Orders=std::array<unsigned,N>;
    static constexpr size_t derivatives_per_node() {return core::checked_power(K,N);}
    static constexpr size_t stencil_size() {return core::checked_power(2*K,N);}
private:
    std::shared_ptr<const Grid> grid_;
    std::shared_ptr<const std::vector<T>> data_;
    ExtrapolationMode mode_;
    /** @~english
     * @brief Local basis weights.
     * @~french
     * @brief Poids locaux de base.
     * @~
     */
    using Weights=std::array<std::array<double,2*K>,N>;

    T contract(const Weights& w,size_t d,size_t node,size_t alpha) const {
        if(d==N) return (*data_)[node*derivatives_per_node()+alpha];
        T out=contract(w,d+1,node,alpha*K)*w[d][0];
        for(size_t j=1;j<2*K;++j)
            out=out+contract(w,d+1,node+(j/K)*grid_->strides()[d],
                             alpha*K+j%K)*w[d][j];
        return out;
    }
    template<size_t... I>
    std::array<T,N> gradient_impl(const Point& p,std::index_sequence<I...>) const {
        return {{derivative(p,I)...}};
    }
public:
    /**
     * @~english
     * @brief Construct a TensorHermiteInterpolator instance.
     * @param grid Shared immutable rectilinear grid.
     * @param data Node-major values and derivative multi-indices, last axis fastest.
     * @param mode Extrapolation policy.
     * @~french
     * @brief Construit une instance de TensorHermiteInterpolator.
     * @param grid Grille rectiligne immuable partagée.
     * @param data Valeurs et dérivées multi-indices par nœud, dernier axe variant le plus vite.
     * @param mode Politique d'extrapolation.
     * @~
     */
    TensorHermiteInterpolator(std::shared_ptr<const Grid> grid,
        std::shared_ptr<const std::vector<T>> data,
        ExtrapolationMode mode=ExtrapolationMode::None)
        :grid_(std::move(grid)),data_(std::move(data)),mode_(mode) {
        if(!grid_ || !data_ || grid_->size()>std::numeric_limits<size_t>::max()/derivatives_per_node()
            || data_->size()!=grid_->size()*derivatives_per_node())
            INTERP_ERROR("TensorHermite: invalid derivative data shape");
    }
    /**
     * @~english
     * @brief Construct a TensorHermiteInterpolator instance.
     * @param axes Coordinate vectors for each axis.
     * @param data Node-major values and derivative multi-indices, last axis fastest.
     * @param mode Extrapolation policy.
     * @~french
     * @brief Construit une instance de TensorHermiteInterpolator.
     * @param axes Vecteurs de coordonnées de chaque axe.
     * @param data Valeurs et dérivées multi-indices par nœud, dernier axe variant le plus vite.
     * @param mode Politique d'extrapolation.
     * @~
     */
    TensorHermiteInterpolator(Axes axes,std::vector<T> data,
        ExtrapolationMode mode=ExtrapolationMode::None)
        :TensorHermiteInterpolator(std::make_shared<Grid>(std::move(axes)),
            std::make_shared<std::vector<T>>(std::move(data)),mode) {}

    /** @~english
     * @brief Return underlying immutable grid.
     * @~french
     * @brief Renvoie : Grille immuable sous-jacente.
     * @~
     */
    const Grid& grid() const {return *grid_;}
    /** @~english
     * @brief Return stored sample or nodal data in representation order.
     * @~french
     * @brief Renvoie : Données échantillonnées ou nodales dans l'ordre de représentation.
     * @~
     */
    const std::vector<T>& ydata() const {return *data_;}

    // Estimate all mixed derivatives by successive local Lagrange
    // differentiation along each axis. Uses 3 nodes for cubic, 5 for quintic.
    /**
     * @~english
     * @brief Estimate nodal derivatives from local Lagrange stencils and construct a tensor Hermite interpolant.
     * @param axes Sample coordinate vectors, one per axis.
     * @param values Sample values in grid or cloud order.
     * @param mode Extrapolation policy.
     * @return Constructed interpolator.
     * @~french
     * @brief Estime les dérivées nodales par stencils locaux de Lagrange et construit un interpolant tensoriel de Hermite.
     * @param axes Vecteurs de coordonnées échantillonnées, un par axe.
     * @param values Valeurs dans l'ordre de la grille ou du nuage.
     * @param mode Politique d'extrapolation.
     * @return Interpolateur construit.
     * @~
     */
    static TensorHermiteInterpolator from_values(Axes axes,std::vector<T> values,
        ExtrapolationMode mode=ExtrapolationMode::None) {
        INTERPOLATION_DETAIL_ZONE("TensorHermiteInterpolator::from_values");
        auto g=std::make_shared<Grid>(std::move(axes));
        if(values.size()!=g->size() ||
           g->size()>std::numeric_limits<size_t>::max()/derivatives_per_node())
            INTERP_ERROR("TensorHermite: invalid values shape");
        constexpr size_t S=2*R+1;
        for(const auto& a:g->axes())
            if(a.size()<S) INTERP_ERROR("TensorHermite: insufficient nodes for derivative estimation");
        std::vector<std::vector<T>> fields;
        fields.reserve(derivatives_per_node());
        fields.push_back(std::move(values));
        for(size_t alpha=1;alpha<derivatives_per_node();++alpha) {
            size_t d=N-1, factor=1;
            while((alpha/factor)%K==0) {--d;factor*=K;}
            const unsigned order=static_cast<unsigned>((alpha/factor)%K);
            const auto& src=fields[alpha-order*factor];
            const auto& a=g->axes()[d];
            const size_t stride=g->strides()[d];
            std::vector<T> dst;dst.reserve(g->size());
            for(size_t i=0;i<g->size();++i) {
                const size_t j=(i/stride)%a.size();
                const size_t start=std::min(j>R?j-R:0,a.size()-S);
                std::array<double,S> nodes{};
                for(size_t k=0;k<S;++k) nodes[k]=a[start+k];
                const auto w=core::lagrange_weights<S>(nodes,a[j],order);
                const size_t offset=i-j*stride+start*stride;
                T v=src[offset]*w[0];
                for(size_t k=1;k<S;++k) v=v+src[offset+k*stride]*w[k];
                dst.push_back(std::move(v));
            }
            fields.push_back(std::move(dst));
        }
        auto data=std::make_shared<std::vector<T>>();
        data->reserve(g->size()*derivatives_per_node());
        for(size_t i=0;i<g->size();++i)
            for(auto& f:fields) data->push_back(std::move(f[i]));
        return TensorHermiteInterpolator(g,data,mode);
    }

    /**
     * @~english
     * @brief Evaluate the requested mixed partial derivative.
     * @param p Query coordinate(s).
     * @param orders Derivative order along each axis.
     * @return Derivative specified by the orders.
     * @~french
     * @brief Évalue la dérivée partielle mixte demandée.
     * @param p Coordonnée(s) d'évaluation.
     * @param orders Ordre de dérivation selon chaque axe.
     * @return Dérivée spécifiée par les ordres.
     * @~
     */
    T partial(const Point& p,const Orders& orders) const {
        INTERPOLATION_DETAIL_ZONE("TensorHermiteInterpolator::partial");
        const auto c=grid_->locate(p,mode_==ExtrapolationMode::Throw?
                                    mode_:ExtrapolationMode::None);
        Weights w{};
        for(size_t d=0;d<N;++d) {
            const unsigned o=orders[d];
            if(o>2) INTERP_ERROR("TensorHermite: derivative order must be 0, 1 or 2");
            const auto& a=grid_->axes()[d];
            const double edge=clamp(p[d],a.front(),a.back());
            const bool outside=p[d]!=edge;
            const double t=c.fraction[d],h=c.width[d];
            if(outside && mode_==ExtrapolationMode::None && o) w[d].fill(0);
            else if(outside && mode_==ExtrapolationMode::Linear) {
                if(o==2) w[d].fill(0);
                else {
                    w[d]=core::hermite_weights<R>(t,h,o);
                    if(o==0) {
                        auto slope=core::hermite_weights<R>(t,h,1);
                        for(size_t j=0;j<2*K;++j) {
                            w[d][j]+=(p[d]-edge)*slope[j];
                            if(!std::isfinite(w[d][j])) INTERP_ERROR("TensorHermite: extrapolation overflow");
                        }
                    }
                }
            } else {
                // For polynomial extension, normalize the original query rather than the clamped cell coordinate.
                const double u=outside && mode_==ExtrapolationMode::Polynomial?
                    core::normalized_difference(p[d],a[c.lower[d]],h):t;
                w[d]=core::hermite_weights<R>(u,h,o);
            }
        }
        return contract(w,0,c.offset,0);
    }
    /**
     * @~english
     * @brief Evaluate the interpolant at the query coordinate.
     * @param p Query coordinate(s).
     * @return Interpolated value.
     * @~french
     * @brief Évalue l'interpolant à la coordonnée demandée.
     * @param p Coordonnée(s) d'évaluation.
     * @return Valeur interpolée.
     * @~
     */
    T eval(const Point& p) const {return partial(p,Orders{});}
    /**
     * @~english
     * @brief Evaluate the first derivative in physical coordinates.
     * @param p Query coordinate(s).
     * @param d Zero-based derivative axis.
     * @return First derivative (partial derivative for a multidimensional query).
     * @~french
     * @brief Évalue la dérivée première en coordonnées physiques.
     * @param p Coordonnée(s) d'évaluation.
     * @param d Indice de l'axe de dérivation, à partir de zéro.
     * @return Dérivée première (partielle en plusieurs dimensions).
     * @~
     */
    T derivative(const Point& p,size_t d) const {
        if(d>=N) INTERP_ERROR("TensorHermite: invalid derivative axis");
        Orders o{};o[d]=1;return partial(p,o);
    }
    /**
     * @~english
     * @brief Evaluate the second derivative in physical coordinates.
     * @param p Query coordinate(s).
     * @param d Zero-based derivative axis.
     * @param e Zero-based derivative axis.
     * @return Second derivative, possibly mixed.
     * @~french
     * @brief Évalue la dérivée seconde en coordonnées physiques.
     * @param p Coordonnée(s) d'évaluation.
     * @param d Indice de l'axe de dérivation, à partir de zéro.
     * @param e Indice de l'axe de dérivation, à partir de zéro.
     * @return Dérivée seconde, éventuellement mixte.
     * @~
     */
    T second_derivative(const Point& p,size_t d,size_t e) const {
        if(d>=N || e>=N) INTERP_ERROR("TensorHermite: invalid derivative axis");
        Orders o{};++o[d];++o[e];return partial(p,o);
    }
    /**
     * @~english
     * @brief Evaluate all first partial derivatives in physical coordinates.
     * @param p Query point.
     * @return Derivatives in axis order.
     * @~french
     * @brief Évalue toutes les dérivées partielles premières en coordonnées physiques.
     * @param p Point d'évaluation.
     * @return Dérivées dans l'ordre des axes.
     * @~
     */
    std::array<T,N> gradient(const Point& p) const {
        return gradient_impl(p,std::make_index_sequence<N>{});
    }
    /**
     * @~english
     * @brief Evaluate queries in input order.
     * @param points Query coordinate(s).
     * @return One interpolated value per query.
     * @~french
     * @brief Évalue les requêtes dans leur ordre d'entrée.
     * @param points Coordonnée(s) d'évaluation.
     * @return Une valeur interpolée par requête.
     * @~
     */
    std::vector<T> eval_batch(const std::vector<Point>& points) const {
        INTERPOLATION_DETAIL_ZONE("TensorHermiteInterpolator::eval_batch");
        std::vector<T> out;out.reserve(points.size());
        for(const auto& p:points) out.push_back(eval(p));
        return out;
    }
    /** @~english
     * @brief Evaluate a contiguous array of queries in input order.
     * @param points Input array of at least n queries.
     * @param n Number of queries.
     * @param out Writable array of at least n values.
     * @~french
     * @brief Évalue un tableau contigu de requêtes dans l'ordre d'entrée.
     * @param points Tableau d'au moins n requêtes.
     * @param n Nombre de requêtes.
     * @param out Tableau accessible en écriture d'au moins n valeurs.
     * @~
     */
    void eval_batch(const Point* points,size_t n,T* out) const {
        INTERPOLATION_DETAIL_ZONE("TensorHermiteInterpolator::eval_batch");
        core::validate_batch(points,n,out);
        for(size_t i=0;i<n;++i) out[i]=eval(points[i]);
    }
};
/** @~english
 * @brief Convenience alias for the BicubicHermite specialization.
 * @tparam T Value type.
 * @~french
 * @brief Alias pratique de la spécialisation BicubicHermite.
 * @tparam T Type des valeurs.
 * @~
 */
template<typename T>
using BicubicHermiteInterpolator=TensorHermiteInterpolator<T,2,1>;
/** @~english
 * @brief Convenience alias for the TricubicHermite specialization.
 * @tparam T Value type.
 * @~french
 * @brief Alias pratique de la spécialisation TricubicHermite.
 * @tparam T Type des valeurs.
 * @~
 */
template<typename T>
using TricubicHermiteInterpolator=TensorHermiteInterpolator<T,3,1>;
/** @~english
 * @brief Convenience alias for the BiquinticHermite specialization.
 * @tparam T Value type.
 * @~french
 * @brief Alias pratique de la spécialisation BiquinticHermite.
 * @tparam T Type des valeurs.
 * @~
 */
template<typename T>
using BiquinticHermiteInterpolator=TensorHermiteInterpolator<T,2,2>;
/** @~english
 * @brief Convenience alias for the TriquinticHermite specialization.
 * @tparam T Value type.
 * @~french
 * @brief Alias pratique de la spécialisation TriquinticHermite.
 * @tparam T Type des valeurs.
 * @~
 */
template<typename T>
using TriquinticHermiteInterpolator=TensorHermiteInterpolator<T,3,2>;


namespace core {
/** Affine barycentric map, with scaled partial-pivot Gauss-Jordan inversion.
 * Rejects numerically degenerate simplexes relative to their largest edge.
 */
/** @~english
 * @brief Affine barycentric coordinate map for a nondegenerate simplex.
 * @tparam N Number of spatial dimensions.
 * @~french
 * @brief Transformation affine en coordonnées barycentriques pour un simplexe non dégénéré.
 * @tparam N Nombre de dimensions spatiales.
 * @~
 */
template<size_t N>
class BarycentricMap {
    static_assert(N>0,"Simplex dimension must be positive");
public:
    /** @~english
     * @brief Physical coordinate vector.
     * @~french
     * @brief Vecteur de coordonnées physiques.
     * @~
     */
    using Point=std::array<double,N>;
    /** @~english
     * @brief Simplex vertex coordinates.
     * @~french
     * @brief Coordonnées des sommets du simplexe.
     * @~
     */
    using Vertices=std::array<Point,N+1>;
    /** @~english
     * @brief Barycentric coordinate vector.
     * @~french
     * @brief Vecteur de coordonnées barycentriques.
     * @~
     */
    using Coordinates=std::array<double,N+1>;
private:
    Point origin_;
    std::array<Point,N> inverse_{};
    double scale_=0;
public:
    /**
     * @~english
     * @brief Construct a BarycentricMap instance.
     * @param v Vertices of the affine simplex.
     * @~french
     * @brief Construit une instance de BarycentricMap.
     * @param v Sommets du simplexe affine.
     * @~
     */
    explicit BarycentricMap(const Vertices& v):origin_(v[0]) {
        std::array<std::array<double,2*N>,N> a{};
        for(size_t i=0;i<N;++i) {
            for(size_t j=0;j<N;++j) {
                a[i][j]=v[j+1][i]-v[0][i];
                if(!std::isfinite(a[i][j])) INTERP_ERROR("Simplex: nonfinite edge");
                scale_=std::max(scale_,std::abs(a[i][j]));
            }
            a[i][N+i]=1;
        }
        if(!(scale_>0)) INTERP_ERROR("Simplex: degenerate vertices");
        for(size_t i=0;i<N;++i) for(size_t j=0;j<N;++j) a[i][j]/=scale_;
        for(size_t j=0;j<N;++j) {
            size_t pivot=j;
            for(size_t i=j+1;i<N;++i)
                if(std::abs(a[i][j])>std::abs(a[pivot][j])) pivot=i;
            if(std::abs(a[pivot][j])<=64*std::numeric_limits<double>::epsilon()*N)
                INTERP_ERROR("Simplex: numerically singular cell");
            std::swap(a[j],a[pivot]);
            const double p=a[j][j];
            for(auto& q:a[j]) q/=p;
            for(size_t i=0;i<N;++i) if(i!=j) {
                const double f=a[i][j];
                for(size_t k=0;k<2*N;++k) a[i][k]-=f*a[j][k];
            }
        }
        for(size_t i=0;i<N;++i) for(size_t j=0;j<N;++j)
            inverse_[i][j]=a[i][N+j];
    }
    /**
     * @~english
     * @brief Map a physical point to affine barycentric coordinates.
     * @param p Physical point.
     * @return Barycentric coordinates, not restricted to the simplex interior.
     * @~french
     * @brief Transforme un point physique en coordonnées barycentriques affines.
     * @param p Point physique.
     * @return Coordonnées barycentriques, non limitées à l'intérieur du simplexe.
     * @~
     */
    Coordinates coordinates(const Point& p) const {
        Point q{};
        for(size_t d=0;d<N;++d) {
            // Scale the displacement before an overflowing coordinate difference can spoil the barycentric map.
            q[d]=core::normalized_difference(p[d],origin_[d],scale_);
            if(!std::isfinite(q[d])) INTERP_ERROR("Simplex: nonfinite query");
        }
        Coordinates l{};l[0]=1;
        for(size_t i=0;i<N;++i) {
            for(size_t d=0;d<N;++d) l[i+1]+=inverse_[i][d]*q[d];
            l[0]-=l[i+1];
        }
        for(double v:l) if(!std::isfinite(v)) INTERP_ERROR("Simplex: coordinate overflow");
        return l;
    }
    /**
     * @~english
     * @brief Return the constant barycentric derivative along a physical axis.
     * @param d Zero-based axis.
     * @return Barycentric derivative vector.
     * @~french
     * @brief Renvoie la dérivée barycentrique constante selon un axe physique.
     * @param d Indice de l'axe à partir de zéro.
     * @return Vecteur des dérivées barycentriques.
     * @~
     */
    Coordinates derivative(size_t d) const {
        if(d>=N) INTERP_ERROR("Simplex: invalid derivative axis");
        Coordinates w{};
        for(size_t i=0;i<N;++i) {w[i+1]=inverse_[i][d]/scale_;w[0]-=w[i+1];}
        for(double v:w) if(!std::isfinite(v)) INTERP_ERROR("Simplex: derivative overflow");
        return w;
    }
};
} // namespace core

/** Piecewise affine interpolation on an explicitly supplied conforming mesh.
 * Cells must not overlap except at shared faces. Point location is linear
 * in cell count; ties use the first cell. Outside: Throw or affine extension
 * of the cell with least negative barycentric mass (Linear/Polynomial).
 * None is unsupported: coordinate clamping has no canonical mesh meaning.
 */
/** @~english
 * @brief Affine interpolation on an explicit simplex mesh.
 * @tparam T Sample or coefficient value type supporting the arithmetic required by the algorithm.
 * @tparam N Number of spatial dimensions.
 * @~french
 * @brief Interpolation affine sur un maillage explicite de simplexes.
 * @tparam T Type des valeurs ou coefficients supportant les opérations requises par l'algorithme.
 * @tparam N Nombre de dimensions spatiales.
 * @~
 */
template<typename T,size_t N>
class SimplexInterpolator {
public:
    /** @~english
     * @brief Affine barycentric map type.
     * @~french
     * @brief Type de transformation barycentrique affine.
     * @~
     */
    using Map=core::BarycentricMap<N>;
    /** @~english
     * @brief Physical coordinate vector.
     * @~french
     * @brief Vecteur de coordonnées physiques.
     * @~
     */
    using Point=typename Map::Point;
    /** @~english
     * @brief Cell descriptor or vertex connectivity.
     * @~french
     * @brief Descripteur de cellule ou connectivité des sommets.
     * @~
     */
    using Cell=std::array<size_t,N+1>;
private:
    std::vector<Point> vertices_;
    std::vector<Cell> cells_;
    std::vector<T> values_;
    std::vector<Map> maps_;
    ExtrapolationMode mode_;
    /** @~english
     * @brief Barycentric coordinate vector.
     * @~french
     * @brief Vecteur de coordonnées barycentriques.
     * @~
     */
    using Coordinates=typename Map::Coordinates;
    /** @~english
     * @brief Selected simplex and barycentric weights.
     * @~french
     * @brief Simplexe sélectionné et poids barycentriques.
     * @~
     */
    struct Location {
        /** @~english
         * @brief Selected cell descriptor or index.
         * @~french
         * @brief Descripteur ou indice de cellule sélectionnée.
         * @~
         */
        size_t cell;
        /** @~english
         * @brief Local interpolation weights.
         * @~french
         * @brief Poids locaux d'interpolation.
         * @~
         */
        Coordinates weights;
    };
    Location locate(const Point& p) const {
        INTERPOLATION_DETAIL_ZONE("SimplexInterpolator::locate");
        Location best{};double score=std::numeric_limits<double>::infinity();
        for(size_t i=0;i<maps_.size();++i) {
            auto w=maps_[i].coordinates(p);
            double s=0;
            for(double q:w) s+=std::max(0.,-q);
            if(s<=64*std::numeric_limits<double>::epsilon()*N) return {i,w};
            if(s<score) {score=s;best={i,w};}
        }
        if(mode_==ExtrapolationMode::Throw || !std::isfinite(score))
            INTERP_ERROR("Simplex: query outside mesh");
        return best;
    }
    T combine(size_t i,const Coordinates& w) const {
        T out=values_[cells_[i][0]]*w[0];
        for(size_t j=1;j<=N;++j) out=out+values_[cells_[i][j]]*w[j];
        return out;
    }
    template<size_t... I>
    std::array<T,N> gradient_impl(size_t cell,std::index_sequence<I...>) const {
        return {{combine(cell,maps_[cell].derivative(I))...}};
    }
public:
    /**
     * @~english
     * @brief Construct a SimplexInterpolator instance.
     * @param vertices Mesh vertex coordinates.
     * @param cells Vertex connectivity of each simplex.
     * @param values Sample values in the ordering defined by the grid or mesh.
     * @param mode Extrapolation policy.
     * @~french
     * @brief Construit une instance de SimplexInterpolator.
     * @param vertices Coordonnées des sommets du maillage.
     * @param cells Connectivité des sommets de chaque simplexe.
     * @param values Valeurs dans l'ordre défini par la grille ou le maillage.
     * @param mode Politique d'extrapolation.
     * @~
     */
    SimplexInterpolator(std::vector<Point> vertices,std::vector<Cell> cells,
        std::vector<T> values,ExtrapolationMode mode=ExtrapolationMode::Throw)
        :vertices_(std::move(vertices)),cells_(std::move(cells)),
         values_(std::move(values)),mode_(mode) {
        if(vertices_.size()!=values_.size() || cells_.empty() ||
           mode_==ExtrapolationMode::None)
            INTERP_ERROR("Simplex: invalid mesh or unsupported clamp mode");
        for(const auto& v:vertices_) for(double q:v)
            if(!std::isfinite(q)) INTERP_ERROR("Simplex: nonfinite vertex");
        maps_.reserve(cells_.size());
        for(const auto& c:cells_) {
            typename Map::Vertices v{};
            for(size_t j=0;j<=N;++j) {
                if(c[j]>=vertices_.size()) INTERP_ERROR("Simplex: invalid vertex index");
                v[j]=vertices_[c[j]];
            }
            maps_.emplace_back(v);
        }
    }
    /**
     * @~english
     * @brief Evaluate the interpolant at the query coordinate.
     * @param p Query coordinate(s).
     * @return Interpolated value.
     * @~french
     * @brief Évalue l'interpolant à la coordonnée demandée.
     * @param p Coordonnée(s) d'évaluation.
     * @return Valeur interpolée.
     * @~
     */
    T eval(const Point& p) const {auto l=locate(p);return combine(l.cell,l.weights);}
    /**
     * @~english
     * @brief Evaluate the first derivative in physical coordinates.
     * @param p Query coordinate(s).
     * @param d Zero-based derivative axis.
     * @return First derivative (partial derivative for a multidimensional query).
     * @~french
     * @brief Évalue la dérivée première en coordonnées physiques.
     * @param p Coordonnée(s) d'évaluation.
     * @param d Indice de l'axe de dérivation, à partir de zéro.
     * @return Dérivée première (partielle en plusieurs dimensions).
     * @~
     */
    T derivative(const Point& p,size_t d) const {
        auto l=locate(p);return combine(l.cell,maps_[l.cell].derivative(d));
    }
    /**
     * @~english
     * @brief Evaluate all first partial derivatives in physical coordinates.
     * @param p Query point.
     * @return Derivatives in axis order.
     * @~french
     * @brief Évalue toutes les dérivées partielles premières en coordonnées physiques.
     * @param p Point d'évaluation.
     * @return Dérivées dans l'ordre des axes.
     * @~
     */
    std::array<T,N> gradient(const Point& p) const {
        return gradient_impl(locate(p).cell,std::make_index_sequence<N>{});
    }
    /**
     * @~english
     * @brief Evaluate queries in input order.
     * @param points Query coordinate(s).
     * @return One interpolated value per query.
     * @~french
     * @brief Évalue les requêtes dans leur ordre d'entrée.
     * @param points Coordonnée(s) d'évaluation.
     * @return Une valeur interpolée par requête.
     * @~
     */
    std::vector<T> eval_batch(const std::vector<Point>& points) const {
        INTERPOLATION_DETAIL_ZONE("SimplexInterpolator::eval_batch");
        std::vector<T> out;out.reserve(points.size());
        for(const auto& p:points) out.push_back(eval(p));
        return out;
    }
};

/** Freudenthal triangulation of each rectilinear cell into N! simplexes.
 * Sort normalized coordinates descending; the simplex vertices follow
 * the resulting axis permutation. Equal coordinates break ties by axis.
 */
/** @~english
 * @brief Piecewise affine interpolation on a rectilinear simplex decomposition.
 * @tparam T Sample or coefficient value type supporting the arithmetic required by the algorithm.
 * @tparam N Number of spatial dimensions.
 * @~french
 * @brief Interpolation affine par morceaux sur une décomposition simpliciale rectiligne.
 * @tparam T Type des valeurs ou coefficients supportant les opérations requises par l'algorithme.
 * @tparam N Nombre de dimensions spatiales.
 * @~
 */
template<typename T,size_t N>
class RectilinearSimplexInterpolator {
public:
    /** @~english
     * @brief Underlying grid type.
     * @~french
     * @brief Type de grille sous-jacente.
     * @~
     */
    using Grid=core::RectilinearGrid<N>;
    /** @~english
     * @brief Physical coordinate vector.
     * @~french
     * @brief Vecteur de coordonnées physiques.
     * @~
     */
    using Point=typename Grid::Point;
    /** @~english
     * @brief Coordinate arrays for each axis.
     * @~french
     * @brief Tableaux de coordonnées par axe.
     * @~
     */
    using Axes=typename Grid::Axes;
private:
    std::shared_ptr<const Grid> grid_;
    std::shared_ptr<const std::vector<T>> values_;
    ExtrapolationMode mode_;
    /** @~english
     * @brief Local Freudenthal simplex stencil.
     * @~french
     * @brief Stencil simplicial local de Freudenthal.
     * @~
     */
    struct Stencil {
        /** @~english
         * @brief Flat offsets of simplex vertices.
         * @~french
         * @brief Indices linéaires des sommets du simplexe.
         * @~
         */
        std::array<size_t,N+1> offsets;
        /** @~english
         * @brief Ordered coordinate axes.
         * @~french
         * @brief Axes de coordonnées ordonnés.
         * @~
         */
        std::array<size_t,N> axes;
        /** @~english
         * @brief Local interpolation weights.
         * @~french
         * @brief Poids locaux d'interpolation.
         * @~
         */
        std::array<double,N+1> weights;
        /** @~english
         * @brief Selected cell descriptor or index.
         * @~french
         * @brief Descripteur ou indice de cellule sélectionnée.
         * @~
         */
        typename Grid::Cell cell;
    };
    Stencil locate(const Point& p) const {
        INTERPOLATION_DETAIL_ZONE("RectilinearSimplexInterpolator::locate");
        Stencil s{};
        s.cell=grid_->locate(p,mode_);
        for(size_t d=0;d<N;++d) s.axes[d]=d;
        std::sort(s.axes.begin(),s.axes.end(),[&](size_t a,size_t b){
            const auto& t=s.cell.fraction;
            return t[a]==t[b]?a<b:t[a]>t[b];
        });
        s.offsets[0]=s.cell.offset;
        double prev=1;
        for(size_t j=0;j<N;++j) {
            const size_t d=s.axes[j];
            const double t=s.cell.fraction[d];
            s.weights[j]=prev-t;
            s.offsets[j+1]=s.offsets[j]+grid_->strides()[d];
            prev=t;
        }
        s.weights[N]=prev;
        for(double w:s.weights) if(!std::isfinite(w)) INTERP_ERROR("Simplex: weight overflow");
        return s;
    }
    T partial(const Stencil& s,size_t d) const {
        INTERPOLATION_DETAIL_ZONE("RectilinearSimplexInterpolator::partial");
        if(d>=N) INTERP_ERROR("Simplex: invalid derivative axis");
        if(s.cell.clamped[d]) return values_->front()*0.;
        size_t j=0;while(s.axes[j]!=d) ++j;
        const double inv=1/s.cell.width[d];
        if(!std::isfinite(inv)) INTERP_ERROR("Simplex: derivative overflow");
        // Form the edge slope without unnecessarily amplifying samples before cancellation.
        return core::scaled_difference((*values_)[s.offsets[j]],
                                       (*values_)[s.offsets[j+1]],inv);
    }
    template<size_t... I>
    std::array<T,N> gradient_impl(const Stencil& s,std::index_sequence<I...>) const {
        return {{partial(s,I)...}};
    }
public:
    /**
     * @~english
     * @brief Construct a RectilinearSimplexInterpolator instance.
     * @param grid Shared immutable rectilinear grid.
     * @param values Sample values in the ordering defined by the grid or mesh.
     * @param mode Extrapolation policy.
     * @~french
     * @brief Construit une instance de RectilinearSimplexInterpolator.
     * @param grid Grille rectiligne immuable partagée.
     * @param values Valeurs dans l'ordre défini par la grille ou le maillage.
     * @param mode Politique d'extrapolation.
     * @~
     */
    RectilinearSimplexInterpolator(std::shared_ptr<const Grid> grid,
        std::shared_ptr<const std::vector<T>> values,
        ExtrapolationMode mode=ExtrapolationMode::None)
        :grid_(std::move(grid)),values_(std::move(values)),mode_(mode) {
        if(!grid_ || !values_ || grid_->size()!=values_->size())
            INTERP_ERROR("Simplex: invalid grid or values shape");
    }
    /**
     * @~english
     * @brief Construct a RectilinearSimplexInterpolator instance.
     * @param axes Coordinate vectors for each axis.
     * @param values Sample values in the ordering defined by the grid or mesh.
     * @param mode Extrapolation policy.
     * @~french
     * @brief Construit une instance de RectilinearSimplexInterpolator.
     * @param axes Vecteurs de coordonnées de chaque axe.
     * @param values Valeurs dans l'ordre défini par la grille ou le maillage.
     * @param mode Politique d'extrapolation.
     * @~
     */
    RectilinearSimplexInterpolator(Axes axes,std::vector<T> values,
        ExtrapolationMode mode=ExtrapolationMode::None)
        :RectilinearSimplexInterpolator(std::make_shared<Grid>(std::move(axes)),
            std::make_shared<std::vector<T>>(std::move(values)),mode) {}
    /**
     * @~english
     * @brief Evaluate the interpolant at the query coordinate.
     * @param p Query coordinate(s).
     * @return Interpolated value.
     * @~french
     * @brief Évalue l'interpolant à la coordonnée demandée.
     * @param p Coordonnée(s) d'évaluation.
     * @return Valeur interpolée.
     * @~
     */
    T eval(const Point& p) const {
        INTERPOLATION_DETAIL_ZONE("RectilinearSimplexInterpolator::eval");
        auto s=locate(p);
        T out=(*values_)[s.offsets[0]]*s.weights[0];
        for(size_t j=1;j<=N;++j) out=out+(*values_)[s.offsets[j]]*s.weights[j];
        return out;
    }
    /**
     * @~english
     * @brief Evaluate the first derivative in physical coordinates.
     * @param p Query coordinate(s).
     * @param d Zero-based derivative axis.
     * @return First derivative (partial derivative for a multidimensional query).
     * @~french
     * @brief Évalue la dérivée première en coordonnées physiques.
     * @param p Coordonnée(s) d'évaluation.
     * @param d Indice de l'axe de dérivation, à partir de zéro.
     * @return Dérivée première (partielle en plusieurs dimensions).
     * @~
     */
    T derivative(const Point& p,size_t d) const {return partial(locate(p),d);}
    /**
     * @~english
     * @brief Evaluate all first partial derivatives in physical coordinates.
     * @param p Query point.
     * @return Derivatives in axis order.
     * @~french
     * @brief Évalue toutes les dérivées partielles premières en coordonnées physiques.
     * @param p Point d'évaluation.
     * @return Dérivées dans l'ordre des axes.
     * @~
     */
    std::array<T,N> gradient(const Point& p) const {
        return gradient_impl(locate(p),std::make_index_sequence<N>{});
    }
    /**
     * @~english
     * @brief Evaluate queries in input order.
     * @param points Query coordinate(s).
     * @return One interpolated value per query.
     * @~french
     * @brief Évalue les requêtes dans leur ordre d'entrée.
     * @param points Coordonnée(s) d'évaluation.
     * @return Une valeur interpolée par requête.
     * @~
     */
    std::vector<T> eval_batch(const std::vector<Point>& points) const {
        INTERPOLATION_DETAIL_ZONE("RectilinearSimplexInterpolator::eval_batch");
        std::vector<T> out;out.reserve(points.size());
        for(const auto& p:points) out.push_back(eval(p));
        return out;
    }
};
/** @~english
 * @brief Convenience alias for the Tetrahedral specialization.
 * @tparam T Value type.
 * @~french
 * @brief Alias pratique de la spécialisation Tetrahedral.
 * @tparam T Type des valeurs.
 * @~
 */
template<typename T>
using TetrahedralInterpolator=RectilinearSimplexInterpolator<T,3>;
/** @~english
 * @brief Convenience alias for the TriangularMesh specialization.
 * @tparam T Value type.
 * @~french
 * @brief Alias pratique de la spécialisation TriangularMesh.
 * @tparam T Type des valeurs.
 * @~
 */
template<typename T>
using TriangularMeshInterpolator=SimplexInterpolator<T,2>;
/** @~english
 * @brief Convenience alias for the TetrahedralMesh specialization.
 * @tparam T Value type.
 * @~french
 * @brief Alias pratique de la spécialisation TetrahedralMesh.
 * @tparam T Type des valeurs.
 * @~
 */
template<typename T>
using TetrahedralMeshInterpolator=SimplexInterpolator<T,3>;


namespace core {
// Equidistant simplex Lagrange basis indexed by compositions of P.
/** @~english
 * @brief Nodal polynomial basis on a simplex using barycentric multi-indices.
 * @tparam N Number of spatial dimensions.
 * @tparam P Polynomial degree.
 * @~french
 * @brief Base polynomiale nodale sur un simplexe utilisant des multi-indices barycentriques.
 * @tparam N Nombre de dimensions spatiales.
 * @tparam P Degré polynomial.
 * @~
 */
template<size_t N,unsigned P>
class SimplexLagrangeBasis {
    static_assert(N>0 && P>0,"Positive dimension and degree required");
public:
    /** @~english
     * @brief Multi-index of the representation.
     * @~french
     * @brief Multi-indice de la représentation.
     * @~
     */
    using Index=std::array<unsigned,N+1>;
    /** @~english
     * @brief Barycentric coordinate vector.
     * @~french
     * @brief Vecteur de coordonnées barycentriques.
     * @~
     */
    using Coordinates=std::array<double,N+1>;
private:
    std::vector<Index> indices_;
    void enumerate(Index& a,size_t d,unsigned remaining) {
        if(d==N) {a[d]=remaining;indices_.push_back(a);return;}
        for(unsigned k=remaining;;--k) {
            a[d]=k;enumerate(a,d+1,remaining-k);
            if(k==0) break;
        }
    }
public:
    SimplexLagrangeBasis() {Index a{};enumerate(a,0,P);}
    /** @~english
     * @brief Basis multi-indices in nodal order.
     * @~french
     * @brief Multi-indices de base dans l'ordre nodal.
     * @~
     */
    const std::vector<Index>& indices() const {return indices_;}
    /** @~english
     * @brief Return number of entries in the represented collection.
     * @~french
     * @brief Renvoie : Nombre d'éléments de la collection représentée.
     * @~
     */
    size_t size() const {return indices_.size();}
    // Directional derivative in barycentric coordinates, or value if dl=null.
    /**
     * @~english
     * @brief Evaluate a simplex nodal basis polynomial or its directional derivative.
     * @param i Basis index.
     * @param l Barycentric coordinates.
     * @param dl Optional barycentric direction; null requests the value.
     * @return Basis value or directional derivative.
     * @~french
     * @brief Évalue un polynôme de base nodale du simplexe ou sa dérivée directionnelle.
     * @param i Indice de la base.
     * @param l Coordonnées barycentriques.
     * @param dl Direction barycentrique facultative ; nul demande la valeur.
     * @return Valeur de base ou dérivée directionnelle.
     * @~
     */
    double weight(size_t i,const Coordinates& l,const Coordinates* dl=nullptr) const {
        if(i>=size()) INTERP_ERROR("SimplexLagrange: invalid basis index");
        double v=1,d=0;
        for(size_t j=0;j<=N;++j)
            for(unsigned k=0;k<indices_[i][j];++k) {
                const double a=(P*l[j]-k)/(k+1.);
                const double da=dl?P*(*dl)[j]/(k+1.):0.;
                d=d*a+v*da;v*=a;
            }
        const double w=dl?d:v;
        if(!std::isfinite(w)) INTERP_ERROR("SimplexLagrange: basis overflow");
        return w;
    }
};
} // namespace core

/** High-order Lagrange interpolation on straight-sided conforming simplexes.
 * Geometry connectivity contains N+1 vertices per cell. Separate nodal
 * connectivity indexes global values in basis multi-index order.
 * Shared face nodes must have consistent global values (caller contract).
 */
/** @~english
 * @brief Higher-order nodal Lagrange interpolation on simplexes.
 * @tparam T Sample or coefficient value type supporting the arithmetic required by the algorithm.
 * @tparam N Number of spatial dimensions.
 * @tparam P Polynomial degree.
 * @~french
 * @brief Interpolation nodale de Lagrange d'ordre supérieur sur simplexes.
 * @tparam T Type des valeurs ou coefficients supportant les opérations requises par l'algorithme.
 * @tparam N Nombre de dimensions spatiales.
 * @tparam P Degré polynomial.
 * @~
 */
template<typename T,size_t N,unsigned P>
class SimplexLagrangeInterpolator {
public:
    /** @~english
     * @brief Affine barycentric map type.
     * @~french
     * @brief Type de transformation barycentrique affine.
     * @~
     */
    using Map=core::BarycentricMap<N>;
    /** @~english
     * @brief Polynomial basis type.
     * @~french
     * @brief Type de base polynomiale.
     * @~
     */
    using Basis=core::SimplexLagrangeBasis<N,P>;
    /** @~english
     * @brief Physical coordinate vector.
     * @~french
     * @brief Vecteur de coordonnées physiques.
     * @~
     */
    using Point=typename Map::Point;
    /** @~english
     * @brief Cell descriptor or vertex connectivity.
     * @~french
     * @brief Descripteur de cellule ou connectivité des sommets.
     * @~
     */
    using Cell=std::array<size_t,N+1>;
    /** @~english
     * @brief Connectivity of interpolation nodes.
     * @~french
     * @brief Connectivité des nœuds d'interpolation.
     * @~
     */
    using NodalCell=std::vector<size_t>;
private:
    Basis basis_;
    std::vector<Map> maps_;
    std::vector<NodalCell> nodes_;
    std::vector<T> values_;
    ExtrapolationMode mode_;
    /** @~english
     * @brief Barycentric coordinate vector.
     * @~french
     * @brief Vecteur de coordonnées barycentriques.
     * @~
     */
    using Coordinates=typename Map::Coordinates;
    /** @~english
     * @brief Selected simplex and barycentric weights.
     * @~french
     * @brief Simplexe sélectionné et poids barycentriques.
     * @~
     */
    struct Location {
        /** @~english
         * @brief Selected cell descriptor or index.
         * @~french
         * @brief Descripteur ou indice de cellule sélectionnée.
         * @~
         */
        size_t cell;
        /** @~english
         * @brief Local interpolation weights.
         * @~french
         * @brief Poids locaux d'interpolation.
         * @~
         */
        Coordinates weights;
    };
    Location locate(const Point& p) const {
        INTERPOLATION_DETAIL_ZONE("SimplexLagrangeInterpolator::locate");
        Location best{};double score=std::numeric_limits<double>::infinity();
        for(size_t i=0;i<maps_.size();++i) {
            auto w=maps_[i].coordinates(p);
            double s=0;for(double q:w) s+=std::max(0.,-q);
            if(s<=64*std::numeric_limits<double>::epsilon()*N) return {i,w};
            if(s<score) {score=s;best={i,w};}
        }
        if(mode_==ExtrapolationMode::Throw || !std::isfinite(score))
            INTERP_ERROR("SimplexLagrange: outside mesh");
        return best;
    }
    T combine(const Location& l,const Coordinates* dl=nullptr) const {
        const auto& c=nodes_[l.cell];
        T out=values_[c[0]]*basis_.weight(0,l.weights,dl);
        for(size_t j=1;j<c.size();++j)
            out=out+values_[c[j]]*basis_.weight(j,l.weights,dl);
        return out;
    }
    T partial(const Location& l,size_t d) const {
        INTERPOLATION_DETAIL_ZONE("SimplexLagrangeInterpolator::partial");
        auto dl=maps_[l.cell].derivative(d);return combine(l,&dl);
    }
    template<size_t... I>
    std::array<T,N> gradient_impl(const Location& l,std::index_sequence<I...>) const {
        return {{partial(l,I)...}};
    }
public:
    /**
     * @~english
     * @brief Construct a SimplexLagrangeInterpolator instance.
     * @param vertices Mesh vertex coordinates.
     * @param cells Vertex connectivity of each simplex.
     * @param nodes Nodal connectivity of each higher-order simplex.
     * @param values Sample values in the ordering defined by the grid or mesh.
     * @param mode Extrapolation policy.
     * @~french
     * @brief Construit une instance de SimplexLagrangeInterpolator.
     * @param vertices Coordonnées des sommets du maillage.
     * @param cells Connectivité des sommets de chaque simplexe.
     * @param nodes Connectivité nodale de chaque simplexe d'ordre supérieur.
     * @param values Valeurs dans l'ordre défini par la grille ou le maillage.
     * @param mode Politique d'extrapolation.
     * @~
     */
    SimplexLagrangeInterpolator(const std::vector<Point>& vertices,
        const std::vector<Cell>& cells,std::vector<NodalCell> nodes,
        std::vector<T> values,ExtrapolationMode mode=ExtrapolationMode::Throw)
        :nodes_(std::move(nodes)),values_(std::move(values)),mode_(mode) {
        if(cells.empty() || cells.size()!=nodes_.size() ||
           (mode_!=ExtrapolationMode::Throw && mode_!=ExtrapolationMode::Polynomial))
            INTERP_ERROR("SimplexLagrange: invalid mesh or unsupported extension");
        for(const auto& v:vertices) for(double q:v)
            if(!std::isfinite(q)) INTERP_ERROR("SimplexLagrange: nonfinite vertex");
        maps_.reserve(cells.size());
        for(size_t i=0;i<cells.size();++i) {
            typename Map::Vertices v{};
            for(size_t j=0;j<=N;++j) {
                if(cells[i][j]>=vertices.size()) INTERP_ERROR("SimplexLagrange: invalid vertex");
                v[j]=vertices[cells[i][j]];
            }
            if(nodes_[i].size()!=basis_.size()) INTERP_ERROR("SimplexLagrange: invalid nodal count");
            auto sorted=nodes_[i];std::sort(sorted.begin(),sorted.end());
            if(sorted.back()>=values_.size() ||
               std::adjacent_find(sorted.begin(),sorted.end())!=sorted.end())
                INTERP_ERROR("SimplexLagrange: invalid nodal connectivity");
            maps_.emplace_back(v);
        }
    }
    /** @~english
     * @brief Underlying polynomial basis.
     * @~french
     * @brief Base polynomiale sous-jacente.
     * @~
     */
    const Basis& basis() const {return basis_;}
    /**
     * @~english
     * @brief Evaluate the interpolant at the query coordinate.
     * @param p Query coordinate(s).
     * @return Interpolated value.
     * @~french
     * @brief Évalue l'interpolant à la coordonnée demandée.
     * @param p Coordonnée(s) d'évaluation.
     * @return Valeur interpolée.
     * @~
     */
    T eval(const Point& p) const {return combine(locate(p));}
    /**
     * @~english
     * @brief Evaluate the first derivative in physical coordinates.
     * @param p Query coordinate(s).
     * @param d Zero-based derivative axis.
     * @return First derivative (partial derivative for a multidimensional query).
     * @~french
     * @brief Évalue la dérivée première en coordonnées physiques.
     * @param p Coordonnée(s) d'évaluation.
     * @param d Indice de l'axe de dérivation, à partir de zéro.
     * @return Dérivée première (partielle en plusieurs dimensions).
     * @~
     */
    T derivative(const Point& p,size_t d) const {return partial(locate(p),d);}
    /**
     * @~english
     * @brief Evaluate all first partial derivatives in physical coordinates.
     * @param p Query point.
     * @return Derivatives in axis order.
     * @~french
     * @brief Évalue toutes les dérivées partielles premières en coordonnées physiques.
     * @param p Point d'évaluation.
     * @return Dérivées dans l'ordre des axes.
     * @~
     */
    std::array<T,N> gradient(const Point& p) const {
        return gradient_impl(locate(p),std::make_index_sequence<N>{});
    }
    /**
     * @~english
     * @brief Evaluate queries in input order.
     * @param points Query coordinate(s).
     * @return One interpolated value per query.
     * @~french
     * @brief Évalue les requêtes dans leur ordre d'entrée.
     * @param points Coordonnée(s) d'évaluation.
     * @return Une valeur interpolée par requête.
     * @~
     */
    std::vector<T> eval_batch(const std::vector<Point>& points) const {
        INTERPOLATION_DETAIL_ZONE("SimplexLagrangeInterpolator::eval_batch");
        std::vector<T> out;out.reserve(points.size());
        for(const auto& p:points) out.push_back(eval(p));
        return out;
    }
};
/** @~english
 * @brief Convenience alias for the QuadraticTriangle specialization.
 * @tparam T Value type.
 * @~french
 * @brief Alias pratique de la spécialisation QuadraticTriangle.
 * @tparam T Type des valeurs.
 * @~
 */
template<typename T>
using QuadraticTriangleInterpolator=SimplexLagrangeInterpolator<T,2,2>;
/** @~english
 * @brief Convenience alias for the CubicTriangle specialization.
 * @tparam T Value type.
 * @~french
 * @brief Alias pratique de la spécialisation CubicTriangle.
 * @tparam T Type des valeurs.
 * @~
 */
template<typename T>
using CubicTriangleInterpolator=SimplexLagrangeInterpolator<T,2,3>;
/** @~english
 * @brief Convenience alias for the QuadraticTetrahedral specialization.
 * @tparam T Value type.
 * @~french
 * @brief Alias pratique de la spécialisation QuadraticTetrahedral.
 * @tparam T Type des valeurs.
 * @~
 */
template<typename T>
using QuadraticTetrahedralInterpolator=SimplexLagrangeInterpolator<T,3,2>;
/** @~english
 * @brief Convenience alias for the CubicTetrahedral specialization.
 * @tparam T Value type.
 * @~french
 * @brief Alias pratique de la spécialisation CubicTetrahedral.
 * @tparam T Type des valeurs.
 * @~
 */
template<typename T>
using CubicTetrahedralInterpolator=SimplexLagrangeInterpolator<T,3,3>;


/** @~english
 * @brief Endpoint conditions for cubic interpolating splines.
 * @~french
 * @brief Conditions aux extrémités des splines cubiques interpolantes.
 * @~
 */
enum class SplineBoundary {
    /** @~english
     * @brief Zero second derivatives at endpoints.
     * @~french
     * @brief Dérivées secondes nulles aux extrémités.
     * @~
     */
    Natural,
    /** @~english
     * @brief Prescribed endpoint slopes.
     * @~french
     * @brief Pentes imposées aux extrémités.
     * @~
     */
    Clamped,
    /** @~english
     * @brief Match the third derivative at the first and last interior knots.
     * @~french
     * @brief Raccord de la dérivée troisième aux premier et dernier nœuds intérieurs.
     * @~
     */
    NotAKnot,
    /** @~english
     * @brief Periodic derivative matching; endpoint values must agree.
     * @~french
     * @brief Raccord périodique des dérivées ; les valeurs aux extrémités doivent coïncider.
     * @~
     */
    Periodic
};

namespace core {
// Scalar tridiagonal matrix, generic right hand side.
/**
 * @~english
 * @brief Solve a tridiagonal system by Thomas elimination without pivoting in linear time.
 * @param a Lower diagonal, first entry unused.
 * @param b Main diagonal, nonempty.
 * @param c Upper diagonal, last entry unused.
 * @param rhs Right-hand side; all arrays must have matching lengths.
 * @return Solution; zero or nonfinite pivots are rejected.
 * @~french
 * @brief Résout un système tridiagonal par élimination de Thomas sans pivotement en temps linéaire.
 * @param a Diagonale inférieure, premier élément inutilisé.
 * @param b Diagonale principale, non vide.
 * @param c Diagonale supérieure, dernier élément inutilisé.
 * @param rhs Second membre ; tous les tableaux doivent avoir la même taille.
 * @return Solution ; les pivots nuls ou non finis sont rejetés.
 * @~
 */
template<typename T>
std::vector<T> spline_tridiagonal(std::vector<double> a,std::vector<double> b,
    const std::vector<double>& c,std::vector<T> rhs) {
    const size_t n=b.size();
    for(size_t i=0;i<n;++i) {
        if(i) {
            const double m=a[i]/b[i-1];
            b[i]-=m*c[i-1];
            rhs[i]=rhs[i]+rhs[i-1]*(-m);
        }
        if(!std::isfinite(b[i]) || b[i]==0 || !std::isfinite(1/b[i]))
            INTERP_ERROR("Spline: singular tridiagonal system");
    }
    rhs[n-1]=rhs[n-1]*(1/b[n-1]);
    for(size_t i=n-1;i>0;--i)
        rhs[i-1]=(rhs[i-1]+rhs[i]*(-c[i-1]))*(1/b[i-1]);
    return rhs;
}

// Piecewise polynomials in normalized local coordinate.
/** @~english
 * @brief Stores normalized local polynomial segments and evaluates physical derivatives.
 * @tparam T Sample or coefficient value type supporting the arithmetic required by the algorithm.
 * @~french
 * @brief Stocke les segments polynomiaux locaux normalisés et évalue les dérivées physiques.
 * @tparam T Type des valeurs ou coefficients supportant les opérations requises par l'algorithme.
 * @~
 */
template<typename T>
class SplineSegments {
protected:
    std::vector<double> x_;
    std::vector<std::array<T,4>> coeff_;
    ExtrapolationMode mode_;
    /**
     * @~english
     * @brief Construct a SplineSegments instance.
     * @param x Strictly increasing finite sample coordinates.
     * @param y Sample values in knot order.
     * @param mode Extrapolation policy.
     * @~french
     * @brief Construit une instance de SplineSegments.
     * @param x Abscisses des échantillons, finies et strictement croissantes.
     * @param y Valeurs échantillonnées dans l'ordre des nœuds.
     * @param mode Politique d'extrapolation.
     * @~
     */
    SplineSegments(std::vector<double> x,const std::vector<T>& y,ExtrapolationMode mode)
        :x_(std::move(x)),mode_(mode) {
        if(x_.size()<2 || x_.size()!=y.size()) INTERP_ERROR("Spline: invalid sample shape");
        for(size_t i=0;i<x_.size();++i) {
            if(!std::isfinite(x_[i])) INTERP_ERROR("Spline: nonfinite knot");
            if(i && (!(x_[i]>x_[i-1]) || !std::isfinite(x_[i]-x_[i-1])
                || !std::isfinite(1/(x_[i]-x_[i-1]))))
                INTERP_ERROR("Spline: invalid interval");
        }
        coeff_.reserve(x_.size()-1);
    }
    T evaluate(double q,unsigned order) const {
        INTERPOLATION_DETAIL_ZONE("SplineSegments::evaluate");
        if(!std::isfinite(q)) INTERP_ERROR("Spline: nonfinite query");
        const double edge=clamp(q,x_.front(),x_.back());
        const bool outside=q!=edge;
        if(outside && mode_==ExtrapolationMode::Throw) INTERP_ERROR("Spline: outside domain");
        const size_t i=std::min(size_t(std::upper_bound(x_.begin(),x_.end(),edge)-x_.begin()-1),x_.size()-2);
        const double h=x_[i+1]-x_[i];
        // Use the boundary coordinate for nonpolynomial extension and a robust ratio otherwise.
        const double t=core::normalized_difference(outside && mode_!=ExtrapolationMode::Polynomial?edge:q,x_[i],h);
        if(!std::isfinite(t)) INTERP_ERROR("Spline: coordinate overflow");
        const auto& c=coeff_[i];
        T slope=(c[1]+(c[2]*2.+c[3]*(3*t))*t)*(1/h);
        if(outside && mode_==ExtrapolationMode::None && order) return c[0]*0.;
        if(outside && mode_==ExtrapolationMode::Linear && order==2) return c[0]*0.;
        if(order==1) return slope;
        if(order==2) return (c[2]*2.+c[3]*(6*t))*(1/h)*(1/h);
        T v=c[0]+(c[1]+(c[2]+c[3]*t)*t)*t;
        if(outside && mode_==ExtrapolationMode::Linear) v=v+slope*(q-edge);
        return v;
    }
public:
    /**
     * @~english
     * @brief Evaluate the interpolant at the query coordinate.
     * @param q Query coordinate(s).
     * @return Interpolated value.
     * @~french
     * @brief Évalue l'interpolant à la coordonnée demandée.
     * @param q Coordonnée(s) d'évaluation.
     * @return Valeur interpolée.
     * @~
     */
    T eval(double q) const {return evaluate(q,0);}
    /**
     * @~english
     * @brief Evaluate the first derivative in physical coordinates.
     * @param q Query coordinate(s).
     * @return First derivative (partial derivative for a multidimensional query).
     * @~french
     * @brief Évalue la dérivée première en coordonnées physiques.
     * @param q Coordonnée(s) d'évaluation.
     * @return Dérivée première (partielle en plusieurs dimensions).
     * @~
     */
    T derivative(double q) const {return evaluate(q,1);}
    /**
     * @~english
     * @brief Evaluate the second derivative in physical coordinates.
     * @param q Query coordinate(s).
     * @return Second derivative, possibly mixed.
     * @~french
     * @brief Évalue la dérivée seconde en coordonnées physiques.
     * @param q Coordonnée(s) d'évaluation.
     * @return Dérivée seconde, éventuellement mixte.
     * @~
     */
    T second_derivative(double q) const {return evaluate(q,2);}
    /** @~english
     * @brief Return stored knot coordinates.
     * @~french
     * @brief Renvoie : Coordonnées des nœuds stockés.
     * @~
     */
    const std::vector<double>& xdata() const {return x_;}
    /**
     * @~english
     * @brief Evaluate queries in input order.
     * @param q Query coordinate(s).
     * @return One interpolated value per query.
     * @~french
     * @brief Évalue les requêtes dans leur ordre d'entrée.
     * @param q Coordonnée(s) d'évaluation.
     * @return Une valeur interpolée par requête.
     * @~
     */
    std::vector<T> eval_batch(const std::vector<double>& q) const {
        INTERPOLATION_DETAIL_ZONE("SplineSegments::eval_batch");
        std::vector<T> out;out.reserve(q.size());for(double v:q) out.push_back(eval(v));return out;
    }
};
} // namespace core

/** @~english
 * @brief Piecewise quadratic spline with continuous first derivative.
 * @tparam T Sample or coefficient value type supporting the arithmetic required by the algorithm.
 * @~french
 * @brief Spline quadratique par morceaux à dérivée première continue.
 * @tparam T Type des valeurs ou coefficients supportant les opérations requises par l'algorithme.
 * @~
 */
template<typename T>
class QuadraticSplineInterpolator:public core::SplineSegments<T> {
    /** @~english
     * @brief Base implementation type.
     * @~french
     * @brief Type de l'implémentation de base.
     * @~
     */
    using Base=core::SplineSegments<T>;
public:
    /**
     * @~english
     * @brief Construct a QuadraticSplineInterpolator instance.
     * @param x Strictly increasing finite sample coordinates.
     * @param y Sample values in knot order.
     * @param initial_slope First derivative at the left endpoint.
     * @param mode Extrapolation policy.
     * @~french
     * @brief Construit une instance de QuadraticSplineInterpolator.
     * @param x Abscisses des échantillons, finies et strictement croissantes.
     * @param y Valeurs échantillonnées dans l'ordre des nœuds.
     * @param initial_slope Dérivée première à l'extrémité gauche.
     * @param mode Politique d'extrapolation.
     * @~
     */
    QuadraticSplineInterpolator(std::vector<double> x,std::vector<T> y,T initial_slope,
        ExtrapolationMode mode=ExtrapolationMode::None):Base(std::move(x),y,mode) {
        T slope=initial_slope;
        for(size_t i=0;i+1<y.size();++i) {
            const double h=this->x_[i+1]-this->x_[i];
            T delta=y[i+1]+y[i]*(-1.);
            T b=slope*h;
            T c=delta+b*(-1.);
            this->coeff_.push_back({{y[i],b,c,y[i]*0.}});
            slope=(delta*2.+b*(-1.))*(1/h);
        }
    }
};

/** @~english
 * @brief Piecewise cubic spline with continuous second derivative.
 * @tparam T Sample or coefficient value type supporting the arithmetic required by the algorithm.
 * @~french
 * @brief Spline cubique par morceaux à dérivée seconde continue.
 * @tparam T Type des valeurs ou coefficients supportant les opérations requises par l'algorithme.
 * @~
 */
template<typename T>
class CubicSplineInterpolator:public core::SplineSegments<T> {
    /** @~english
     * @brief Base implementation type.
     * @~french
     * @brief Type de l'implémentation de base.
     * @~
     */
    using Base=core::SplineSegments<T>;
    void build(const std::vector<T>& y,SplineBoundary bc,const T& left,const T& right) {
        const size_t n=y.size();
        const T zero=y.front()*0.;
        std::vector<double> h(n-1);
        std::vector<T> s;s.reserve(n-1);
        for(size_t i=0;i+1<n;++i) {
            h[i]=this->x_[i+1]-this->x_[i];
            // Compute secants without unnecessary overflow or loss of cancellation before scaling.
            s.push_back(core::scaled_difference(y[i],y[i+1],1/h[i]));
        }
        std::vector<T> m(n,zero);
        if(bc==SplineBoundary::NotAKnot && n==2) {}
        else if(bc==SplineBoundary::NotAKnot && n==3) {
            // The full two-interval span may overflow even though its half is representable.
            const double half_span=core::mean_width(h[0],h[1]);
            if(!std::isfinite(1/half_span)) INTERP_ERROR("Spline: unresolved curvature scale");
            T v=(s[1]+s[0]*(-1.))*(1/half_span);
            std::fill(m.begin(),m.end(),v);
        } else if(bc==SplineBoundary::Periodic) {
            // Caller supplies identical first/last values.
            if(n<4) INTERP_ERROR("Spline: periodic requires at least three intervals");
            const size_t k=n-1;
            std::vector<double> a(k),b(k),c(k),u(k,0.);
            std::vector<T> rhs(k,zero);
            for(size_t i=0;i<k;++i) {
                const size_t j=(i+k-1)%k;
                a[i]=h[j];b[i]=2*(h[j]+h[i]);c[i]=h[i];
                if(!std::isfinite(b[i])) INTERP_ERROR("Spline: system width overflow");
                rhs[i]=(s[i]+s[j]*(-1.))*6.;
            }
            const double corner=h.back(),gamma=-b[0];
            a[0]=0;c[k-1]=0;
            b[0]-=gamma;b[k-1]-=corner*(corner/gamma);
            if(!std::isfinite(b[0]) || !std::isfinite(b[k-1]))
                INTERP_ERROR("Spline: periodic system overflow");
            u[0]=gamma;u[k-1]=corner;
            auto v=core::spline_tridiagonal(a,b,c,rhs);
            auto z=core::spline_tridiagonal(a,b,c,u);
            const double denom=1+z[0]+(corner/gamma)*z[k-1];
            if(!std::isfinite(denom)||denom==0) INTERP_ERROR("Spline: singular periodic system");
            T f=(v[0]+v[k-1]*(corner/gamma))*(1/denom);
            for(size_t i=0;i<k;++i) m[i]=v[i]+f*(-z[i]);
            m[k]=m[0];
        } else {
            std::vector<double> a(n,0.),b(n,1.),c(n,0.);
            std::vector<T> rhs(n,zero);
            for(size_t i=1;i+1<n;++i) {
                a[i]=h[i-1];b[i]=2*(h[i-1]+h[i]);c[i]=h[i];
                if(!std::isfinite(b[i])) INTERP_ERROR("Spline: system width overflow");
                rhs[i]=(s[i]+s[i-1]*(-1.))*6.;
            }
            if(bc==SplineBoundary::Clamped) {
                b[0]=2*h[0];c[0]=h[0];rhs[0]=(s[0]+left*(-1.))*6.;
                a[n-1]=h.back();b[n-1]=2*h.back();rhs[n-1]=(right+s.back()*(-1.))*6.;
            } else if(bc==SplineBoundary::NotAKnot) {
                // Eliminate endpoint second derivatives from interior equations.
                const double r=h[0]/h[1],t=h[n-2]/h[n-3];
                b[1]+=a[1]*(1+r);c[1]-=a[1]*r;a[1]=0;
                b[n-2]+=c[n-2]*(1+t);a[n-2]-=c[n-2]*t;c[n-2]=0;
            }
            for(size_t i=0;i<n;++i)
                if(!std::isfinite(a[i]) || !std::isfinite(b[i]) || !std::isfinite(c[i]))
                    INTERP_ERROR("Spline: system coefficient overflow");
            m=core::spline_tridiagonal(a,b,c,rhs);
            if(bc==SplineBoundary::NotAKnot) {
                const double r=h[0]/h[1],t=h[n-2]/h[n-3];
                m[0]=m[1]*(1+r)+m[2]*(-r);
                m[n-1]=m[n-2]*(1+t)+m[n-3]*(-t);
            }
        }
        for(size_t i=0;i+1<n;++i) {
            const double w=h[i];
            T c=m[i]*(w*.5)*w;
            T d=(m[i+1]+m[i]*(-1.))*(w/6)*w;
            T b=y[i+1]+y[i]*(-1.)+c*(-1.)+d*(-1.);
            this->coeff_.push_back({{y[i],b,c,d}});
        }
    }
public:
    /**
     * @~english
     * @brief Construct a CubicSplineInterpolator instance.
     * @param x Strictly increasing finite sample coordinates.
     * @param y Sample values in knot order.
     * @param bc Spline boundary condition.
     * @param mode Extrapolation policy.
     * @~french
     * @brief Construit une instance de CubicSplineInterpolator.
     * @param x Abscisses des échantillons, finies et strictement croissantes.
     * @param y Valeurs échantillonnées dans l'ordre des nœuds.
     * @param bc Condition aux limites de la spline.
     * @param mode Politique d'extrapolation.
     * @~
     */
    CubicSplineInterpolator(std::vector<double> x,std::vector<T> y,
        SplineBoundary bc=SplineBoundary::Natural,ExtrapolationMode mode=ExtrapolationMode::None)
        :Base(std::move(x),y,mode) {
        if(bc==SplineBoundary::Clamped) INTERP_ERROR("Spline: clamped requires endpoint slopes");
        build(y,bc,y.front()*0.,y.front()*0.);
    }
    /**
     * @~english
     * @brief Construct a CubicSplineInterpolator instance.
     * @param x Strictly increasing finite sample coordinates.
     * @param y Sample values in knot order.
     * @param left Prescribed left endpoint derivative.
     * @param right Prescribed right endpoint derivative.
     * @param mode Extrapolation policy.
     * @~french
     * @brief Construit une instance de CubicSplineInterpolator.
     * @param x Abscisses des échantillons, finies et strictement croissantes.
     * @param y Valeurs échantillonnées dans l'ordre des nœuds.
     * @param left Dérivée imposée à l'extrémité gauche.
     * @param right Dérivée imposée à l'extrémité droite.
     * @param mode Politique d'extrapolation.
     * @~
     */
    CubicSplineInterpolator(std::vector<double> x,std::vector<T> y,T left,T right,
        ExtrapolationMode mode=ExtrapolationMode::None):Base(std::move(x),y,mode) {
        build(y,SplineBoundary::Clamped,left,right);
    }
};


namespace core {
/** @~english
 * @brief Local B-spline basis and derivative weights on a nondecreasing knot vector.
 * @~french
 * @brief Base B-spline locale et poids de dérivation sur un vecteur de nœuds croissant au sens large.
 * @~
 */
class BSplineBasis {
    std::vector<double> knots_;
    size_t p_,n_;
public:
    /** @~english
     * @brief Local B-spline coefficient range and weights.
     * @~french
     * @brief Plage locale de coefficients B-spline et poids.
     * @~
     */
    struct Weights {
        /** @~english
         * @brief First active coefficient index.
         * @~french
         * @brief Indice du premier coefficient actif.
         * @~
         */
        size_t first;
        /** @~english
         * @brief Local basis weights.
         * @~french
         * @brief Poids locaux de base.
         * @~
         */
        std::vector<double> values;
    };
    /**
     * @~english
     * @brief Construct a BSplineBasis instance.
     * @param knots Knot coordinates defining the polynomial representation.
     * @param degree B-spline polynomial degree.
     * @~french
     * @brief Construit une instance de BSplineBasis.
     * @param knots Nœuds définissant la représentation polynomiale.
     * @param degree Degré polynomial de la B-spline.
     * @~
     */
    BSplineBasis(std::vector<double> knots,size_t degree)
        :knots_(std::move(knots)),p_(degree),n_(0) {
        if(p_>=knots_.size()/2 || knots_.size()<2)
            INTERP_ERROR("BSpline: insufficient knots");
        n_=knots_.size()-p_-1;
        size_t run=0;
        for(size_t i=0;i<knots_.size();++i) {
            if(!std::isfinite(knots_[i]) || (i && knots_[i]<knots_[i-1]))
                INTERP_ERROR("BSpline: invalid knots");
            run=i && knots_[i]==knots_[i-1]?run+1:1;
            if(run>p_+1) INTERP_ERROR("BSpline: excessive multiplicity");
        }
        if(!(lower()<upper()) || !std::isfinite(knots_.back()-knots_.front()))
            INTERP_ERROR("BSpline: invalid domain");
    }
    /** @~english
     * @brief Return polynomial degree of the basis.
     * @~french
     * @brief Renvoie : Degré polynomial de la base.
     * @~
     */
    size_t degree() const {return p_;}
    /** @~english
     * @brief Return number of entries in the represented collection.
     * @~french
     * @brief Renvoie : Nombre d'éléments de la collection représentée.
     * @~
     */
    size_t size() const {return n_;}
    /** @~english
     * @brief Lower domain bound.
     * @~french
     * @brief Borne inférieure du domaine.
     * @~
     */
    double lower() const {return knots_[p_];}
    /** @~english
     * @brief Upper domain bound.
     * @~french
     * @brief Borne supérieure du domaine.
     * @~
     */
    double upper() const {return knots_[n_];}
    /** @~english
     * @brief Return stored knot vector.
     * @~french
     * @brief Renvoie : Vecteur de nœuds stocké.
     * @~
     */
    const std::vector<double>& knots() const {return knots_;}
    /**
     * @~english
     * @brief Locate the active B-spline knot span.
     * @param x Query coordinate.
     * @return Span index.
     * @~french
     * @brief Localise l'intervalle actif du vecteur de nœuds B-spline.
     * @param x Abscisse d'évaluation.
     * @return Indice de l'intervalle.
     * @~
     */
    size_t span(double x) const {
        if(!std::isfinite(x)) INTERP_ERROR("BSpline: nonfinite query");
        if(x>=upper()) return size_t(std::lower_bound(knots_.begin(),knots_.end(),upper())-knots_.begin()-1);
        if(x<=lower()) x=lower();
        return size_t(std::upper_bound(knots_.begin(),knots_.end(),x)-knots_.begin()-1);
    }
    // Local Cox-de Boor recurrence and its first two derivatives.
    /**
     * @~english
     * @brief Compute local B-spline weights for a value or derivative.
     * @param x Query coordinate.
     * @param order Derivative order, zero through two.
     * @param mode Extrapolation policy.
     * @return First coefficient index and local weights.
     * @~french
     * @brief Calcule les poids B-spline locaux pour une valeur ou une dérivée.
     * @param x Abscisse d'évaluation.
     * @param order Ordre de dérivation, de zéro à deux.
     * @param mode Politique d'extrapolation.
     * @return Indice du premier coefficient et poids locaux.
     * @~
     */
    Weights weights(double x,unsigned order=0,ExtrapolationMode mode=ExtrapolationMode::None) const {
        INTERPOLATION_DETAIL_ZONE("BSplineBasis::weights");
        if(order>2 || !std::isfinite(x)) INTERP_ERROR("BSpline: invalid query or derivative");
        const double edge=clamp(x,lower(),upper());
        const bool outside=x!=edge;
        if(outside && mode==ExtrapolationMode::Throw) INTERP_ERROR("BSpline: outside domain");
        const size_t s=span(edge);
        const double q=outside && mode!=ExtrapolationMode::Polynomial?edge:x;
        std::vector<double> v(p_+2,0),d(v),dd(v);
        v[p_]=1;
        for(size_t k=1;k<=p_;++k) {
            for(size_t j=p_-k;j<=p_;++j) {
                const size_t i=s-p_+j;
                const double a=knots_[i+k]-knots_[i];
                const double b=knots_[i+k+1]-knots_[i+1];
                // Normalize both recurrence offsets; repeated knots retain the zero-weight convention.
                const double A=a>0?core::normalized_difference(q,knots_[i],a):0;
                const double B=b>0?core::normalized_difference(knots_[i+k+1],q,b):0;
                const double da=a>0?1/a:0,db=b>0?-1/b:0;
                dd[j]=A*dd[j]+B*dd[j+1]+2*(da*d[j]+db*d[j+1]);
                d[j]=A*d[j]+B*d[j+1]+da*v[j]+db*v[j+1];
                v[j]=A*v[j]+B*v[j+1];
            }
        }
        if(outside && ((mode==ExtrapolationMode::None && order) ||
                      (mode==ExtrapolationMode::Linear && order==2))) v.assign(p_+2,0);
        else if(order==1) v=std::move(d);
        else if(order==2) v=std::move(dd);
        else if(outside && mode==ExtrapolationMode::Linear)
            for(size_t j=0;j<=p_;++j) v[j]+=(x-edge)*d[j];
        v.resize(p_+1);
        for(double w:v) if(!std::isfinite(w)) INTERP_ERROR("BSpline: basis overflow");
        return {s-p_,std::move(v)};
    }
};
} // namespace core

/** @~english
 * @brief Tensor-product B-spline coefficient representation.
 * @tparam T Sample or coefficient value type supporting the arithmetic required by the algorithm.
 * @tparam N Number of spatial dimensions.
 * @~french
 * @brief Représentation par coefficients B-spline en produit tensoriel.
 * @tparam T Type des valeurs ou coefficients supportant les opérations requises par l'algorithme.
 * @tparam N Nombre de dimensions spatiales.
 * @~
 */
template<typename T,size_t N>
class TensorBSplineInterpolator {
    static_assert(N>0,"Positive spline dimension required");
public:
    /** @~english
     * @brief Physical coordinate vector.
     * @~french
     * @brief Vecteur de coordonnées physiques.
     * @~
     */
    using Point=std::array<double,N>;
    /** @~english
     * @brief Knot vectors by axis.
     * @~french
     * @brief Vecteurs de nœuds par axe.
     * @~
     */
    using Knots=std::array<std::vector<double>,N>;
    /** @~english
     * @brief Polynomial degrees by axis.
     * @~french
     * @brief Degrés polynomiaux par axe.
     * @~
     */
    using Degrees=std::array<size_t,N>;
    /** @~english
     * @brief Derivative orders by axis.
     * @~french
     * @brief Ordres de dérivation par axe.
     * @~
     */
    using Orders=std::array<unsigned,N>;
private:
    std::vector<core::BSplineBasis> bases_;
    std::array<size_t,N> strides_{};
    std::vector<T> coeff_;
    ExtrapolationMode mode_;
    /** @~english
     * @brief Local basis weights.
     * @~french
     * @brief Poids locaux de base.
     * @~
     */
    using Weights=std::array<core::BSplineBasis::Weights,N>;
    T contract(const Weights& w,size_t d,size_t offset) const {
        if(d==N) return coeff_[offset];
        offset+=w[d].first*strides_[d];
        T out=contract(w,d+1,offset)*w[d].values[0];
        for(size_t j=1;j<w[d].values.size();++j)
            out=out+contract(w,d+1,offset+j*strides_[d])*w[d].values[j];
        return out;
    }
    template<size_t... I>
    std::array<T,N> gradient_impl(const Point& p,std::index_sequence<I...>) const {
        return {{derivative(p,I)...}};
    }
public:
    /**
     * @~english
     * @brief Construct a TensorBSplineInterpolator instance.
     * @param knots Knot coordinates defining the polynomial representation.
     * @param degrees B-spline polynomial degree along each axis.
     * @param coefficients Polynomial or spline coefficients in representation order.
     * @param mode Extrapolation policy.
     * @~french
     * @brief Construit une instance de TensorBSplineInterpolator.
     * @param knots Nœuds définissant la représentation polynomiale.
     * @param degrees Degré polynomial de la B-spline selon chaque axe.
     * @param coefficients Coefficients polynomiaux ou de spline dans l'ordre de la représentation.
     * @param mode Politique d'extrapolation.
     * @~
     */
    TensorBSplineInterpolator(Knots knots,Degrees degrees,std::vector<T> coefficients,
        ExtrapolationMode mode=ExtrapolationMode::None)
        :coeff_(std::move(coefficients)),mode_(mode) {
        for(size_t d=0;d<N;++d) bases_.emplace_back(std::move(knots[d]),degrees[d]);
        size_t count=1;
        for(size_t d=N;d>0;--d) {
            strides_[d-1]=count;
            if(count>std::numeric_limits<size_t>::max()/bases_[d-1].size())
                INTERP_ERROR("BSpline: coefficient shape overflow");
            count*=bases_[d-1].size();
        }
        if(count!=coeff_.size()) INTERP_ERROR("BSpline: coefficient shape mismatch");
    }
    const core::BSplineBasis& basis(size_t d) const {return bases_.at(d);}
    /**
     * @~english
     * @brief Evaluate the requested mixed partial derivative.
     * @param p Query coordinate(s).
     * @param orders Derivative order along each axis.
     * @return Derivative specified by the orders.
     * @~french
     * @brief Évalue la dérivée partielle mixte demandée.
     * @param p Coordonnée(s) d'évaluation.
     * @param orders Ordre de dérivation selon chaque axe.
     * @return Dérivée spécifiée par les ordres.
     * @~
     */
    T partial(const Point& p,const Orders& orders) const {
        INTERPOLATION_DETAIL_ZONE("TensorBSplineInterpolator::partial");
        Weights w{};
        for(size_t d=0;d<N;++d) w[d]=bases_[d].weights(p[d],orders[d],mode_);
        return contract(w,0,0);
    }
    /**
     * @~english
     * @brief Evaluate the interpolant at the query coordinate.
     * @param p Query coordinate(s).
     * @return Interpolated value.
     * @~french
     * @brief Évalue l'interpolant à la coordonnée demandée.
     * @param p Coordonnée(s) d'évaluation.
     * @return Valeur interpolée.
     * @~
     */
    T eval(const Point& p) const {return partial(p,Orders{});}
    /**
     * @~english
     * @brief Evaluate the first derivative in physical coordinates.
     * @param p Query coordinate(s).
     * @param d Zero-based derivative axis.
     * @return First derivative (partial derivative for a multidimensional query).
     * @~french
     * @brief Évalue la dérivée première en coordonnées physiques.
     * @param p Coordonnée(s) d'évaluation.
     * @param d Indice de l'axe de dérivation, à partir de zéro.
     * @return Dérivée première (partielle en plusieurs dimensions).
     * @~
     */
    T derivative(const Point& p,size_t d) const {
        if(d>=N) INTERP_ERROR("BSpline: invalid axis");
        Orders o{};o[d]=1;return partial(p,o);
    }
    /**
     * @~english
     * @brief Evaluate the second derivative in physical coordinates.
     * @param p Query coordinate(s).
     * @param d Zero-based derivative axis.
     * @param e Zero-based derivative axis.
     * @return Second derivative, possibly mixed.
     * @~french
     * @brief Évalue la dérivée seconde en coordonnées physiques.
     * @param p Coordonnée(s) d'évaluation.
     * @param d Indice de l'axe de dérivation, à partir de zéro.
     * @param e Indice de l'axe de dérivation, à partir de zéro.
     * @return Dérivée seconde, éventuellement mixte.
     * @~
     */
    T second_derivative(const Point& p,size_t d,size_t e) const {
        if(d>=N || e>=N) INTERP_ERROR("BSpline: invalid axis");
        Orders o{};++o[d];++o[e];return partial(p,o);
    }
    /**
     * @~english
     * @brief Evaluate all first partial derivatives in physical coordinates.
     * @param p Query point.
     * @return Derivatives in axis order.
     * @~french
     * @brief Évalue toutes les dérivées partielles premières en coordonnées physiques.
     * @param p Point d'évaluation.
     * @return Dérivées dans l'ordre des axes.
     * @~
     */
    std::array<T,N> gradient(const Point& p) const {
        return gradient_impl(p,std::make_index_sequence<N>{});
    }
    /**
     * @~english
     * @brief Evaluate queries in input order.
     * @param points Query coordinate(s).
     * @return One interpolated value per query.
     * @~french
     * @brief Évalue les requêtes dans leur ordre d'entrée.
     * @param points Coordonnée(s) d'évaluation.
     * @return Une valeur interpolée par requête.
     * @~
     */
    std::vector<T> eval_batch(const std::vector<Point>& points) const {
        INTERPOLATION_DETAIL_ZONE("TensorBSplineInterpolator::eval_batch");
        std::vector<T> out;out.reserve(points.size());
        for(const auto& p:points) out.push_back(eval(p));
        return out;
    }
};

/** @~english
 * @brief Univariate B-spline coefficient representation.
 * @tparam T Sample or coefficient value type supporting the arithmetic required by the algorithm.
 * @~french
 * @brief Représentation unidimensionnelle par coefficients B-spline.
 * @tparam T Type des valeurs ou coefficients supportant les opérations requises par l'algorithme.
 * @~
 */
template<typename T>
class BSplineInterpolator {
    core::BSplineBasis basis_;
    std::vector<T> coeff_;
    ExtrapolationMode mode_;
    T evaluate(double x,unsigned order) const {
        INTERPOLATION_DETAIL_ZONE("BSplineInterpolator::evaluate");
        auto w=basis_.weights(x,order,mode_);
        T out=coeff_[w.first]*w.values[0];
        for(size_t j=1;j<w.values.size();++j) out=out+coeff_[w.first+j]*w.values[j];
        return out;
    }
public:
    /**
     * @~english
     * @brief Construct a BSplineInterpolator instance.
     * @param knots Knot coordinates defining the polynomial representation.
     * @param degree B-spline polynomial degree.
     * @param coefficients Polynomial or spline coefficients in representation order.
     * @param mode Extrapolation policy.
     * @~french
     * @brief Construit une instance de BSplineInterpolator.
     * @param knots Nœuds définissant la représentation polynomiale.
     * @param degree Degré polynomial de la B-spline.
     * @param coefficients Coefficients polynomiaux ou de spline dans l'ordre de la représentation.
     * @param mode Politique d'extrapolation.
     * @~
     */
    BSplineInterpolator(std::vector<double> knots,size_t degree,std::vector<T> coefficients,
        ExtrapolationMode mode=ExtrapolationMode::None)
        :basis_(std::move(knots),degree),coeff_(std::move(coefficients)),mode_(mode) {
        if(coeff_.size()!=basis_.size()) INTERP_ERROR("BSpline: coefficient count mismatch");
    }
    /** @~english
     * @brief Underlying polynomial basis.
     * @~french
     * @brief Base polynomiale sous-jacente.
     * @~
     */
    const core::BSplineBasis& basis() const {return basis_;}
    /** @~english
     * @brief Return stored coefficients in representation order.
     * @~french
     * @brief Renvoie : Coefficients stockés dans l'ordre de représentation.
     * @~
     */
    const std::vector<T>& coefficients() const {return coeff_;}
    /**
     * @~english
     * @brief Evaluate the interpolant at the query coordinate.
     * @param x Query coordinate(s).
     * @return Interpolated value.
     * @~french
     * @brief Évalue l'interpolant à la coordonnée demandée.
     * @param x Coordonnée(s) d'évaluation.
     * @return Valeur interpolée.
     * @~
     */
    T eval(double x) const {return evaluate(x,0);}
    /**
     * @~english
     * @brief Evaluate the first derivative in physical coordinates.
     * @param x Query coordinate(s).
     * @return First derivative (partial derivative for a multidimensional query).
     * @~french
     * @brief Évalue la dérivée première en coordonnées physiques.
     * @param x Coordonnée(s) d'évaluation.
     * @return Dérivée première (partielle en plusieurs dimensions).
     * @~
     */
    T derivative(double x) const {return evaluate(x,1);}
    /**
     * @~english
     * @brief Evaluate the second derivative in physical coordinates.
     * @param x Query coordinate(s).
     * @return Second derivative, possibly mixed.
     * @~french
     * @brief Évalue la dérivée seconde en coordonnées physiques.
     * @param x Coordonnée(s) d'évaluation.
     * @return Dérivée seconde, éventuellement mixte.
     * @~
     */
    T second_derivative(double x) const {return evaluate(x,2);}
    // Independent de Boor evaluation on the closed base interval.
    /**
     * @~english
     * @brief Evaluate the B-spline using the de Boor algorithm.
     * @param x Query coordinate(s).
     * @return Spline value.
     * @~french
     * @brief Évalue la B-spline par l'algorithme de de Boor.
     * @param x Coordonnée(s) d'évaluation.
     * @return Valeur de la spline.
     * @~
     */
    T eval_de_boor(double x) const {
        if(!std::isfinite(x) || x<basis_.lower() || x>basis_.upper()) return eval(x);
        const size_t p=basis_.degree(),s=basis_.span(x);
        const auto& u=basis_.knots();
        std::vector<T> d(coeff_.begin()+s-p,coeff_.begin()+s+1);
        for(size_t r=1;r<=p;++r)
            for(size_t j=p+1;j-->r;) {
                const size_t i=s-p+j;
                const double h=u[i+p-r+1]-u[i];
                const double a=h>0?(x-u[i])/h:0;
                d[j]=lerp(d[j-1],d[j],a);
            }
        return d[p];
    }
    /**
     * @~english
     * @brief Evaluate queries in input order.
     * @param points Query coordinate(s).
     * @return One interpolated value per query.
     * @~french
     * @brief Évalue les requêtes dans leur ordre d'entrée.
     * @param points Coordonnée(s) d'évaluation.
     * @return Une valeur interpolée par requête.
     * @~
     */
    std::vector<T> eval_batch(const std::vector<double>& points) const {
        INTERPOLATION_DETAIL_ZONE("BSplineInterpolator::eval_batch");
        std::vector<T> out;out.reserve(points.size());
        for(double p:points) out.push_back(eval(p));
        return out;
    }
};

#if defined(INTERPOLATION_WITH_EIGEN) && INTERPOLATION_WITH_EIGEN
// Tensor-product collocation on a Cartesian sample grid, using
// successive axis-wise QR solves rather than a full Kronecker matrix.
template<size_t N>
/**
 * @~english
 * @brief Fit scalar tensor B-spline coefficients by successive axis-wise least-squares solves.
 * @param knots Knot vector or segment boundaries.
 * @param degrees Degree along each axis.
 * @param axes Sample coordinate vectors, one per axis.
 * @param values Sample values in grid or cloud order.
 * @param mode Extrapolation policy.
 * @return Constructed interpolator.
 * @~french
 * @brief Ajuste les coefficients scalaires B-spline tensoriels par résolutions successives de moindres carrés selon les axes.
 * @param knots Vecteur de nœuds ou bornes des segments.
 * @param degrees Degré selon chaque axe.
 * @param axes Vecteurs de coordonnées échantillonnées, un par axe.
 * @param values Valeurs dans l'ordre de la grille ou du nuage.
 * @param mode Politique d'extrapolation.
 * @return Interpolateur construit.
 * @~
 */
TensorBSplineInterpolator<double,N> fit_tensor_bspline(
    typename TensorBSplineInterpolator<double,N>::Knots knots,
    typename TensorBSplineInterpolator<double,N>::Degrees degrees,
    const std::array<std::vector<double>,N>& axes,std::vector<double> values,
    ExtrapolationMode mode=ExtrapolationMode::None) {
    std::array<size_t,N> shape{};
    size_t total=1;
    for(size_t d=0;d<N;++d) {
        shape[d]=axes[d].size();
        if(!shape[d] || total>std::numeric_limits<size_t>::max()/shape[d])
            INTERP_ERROR("BSpline: invalid sample shape");
        total*=shape[d];
    }
    if(values.size()!=total) INTERP_ERROR("BSpline: sample shape mismatch");
    for(double v:values) if(!std::isfinite(v)) INTERP_ERROR("BSpline: nonfinite sample");
    for(size_t d=0;d<N;++d) {
        core::BSplineBasis b(knots[d],degrees[d]);
        const size_t m=shape[d],n=b.size();
        if(m<n) INTERP_ERROR("BSpline: insufficient axis samples");
        Eigen::MatrixXd a=Eigen::MatrixXd::Zero(m,n);
        for(size_t i=0;i<m;++i) {
            auto w=b.weights(axes[d][i],0,ExtrapolationMode::Throw);
            for(size_t j=0;j<w.values.size();++j) a(i,w.first+j)=w.values[j];
        }
        Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qr(a);
        if(qr.rank()!=a.cols()) INTERP_ERROR("BSpline: rank deficient axis");
        size_t stride=1;
        for(size_t j=d+1;j<N;++j) stride*=shape[j];
        const size_t outer=total/m/stride;
        std::vector<double> next(outer*n*stride);
        Eigen::VectorXd rhs(m);
        for(size_t i=0;i<outer;++i) for(size_t j=0;j<stride;++j) {
            for(size_t k=0;k<m;++k) rhs(k)=values[(i*m+k)*stride+j];
            Eigen::VectorXd c=qr.solve(rhs);
            if(!c.allFinite()) INTERP_ERROR("BSpline: nonfinite fit");
            for(size_t k=0;k<n;++k) next[(i*n+k)*stride+j]=c(k);
        }
        shape[d]=n;total=next.size();values=std::move(next);
    }
    return TensorBSplineInterpolator<double,N>(std::move(knots),degrees,std::move(values),mode);
}

// Scalar collocation / least squares with explicit knot vector.
/**
 * @~english
 * @brief Fit scalar B-spline coefficients by least squares with rank checking.
 * @param knots Knot vector or segment boundaries.
 * @param degree Polynomial degree.
 * @param x Sample coordinates.
 * @param y Sample values.
 * @param mode Extrapolation policy.
 * @return Constructed interpolator.
 * @~french
 * @brief Ajuste les coefficients scalaires B-spline par moindres carrés avec contrôle du rang.
 * @param knots Vecteur de nœuds ou bornes des segments.
 * @param degree Degré polynomial.
 * @param x Coordonnées des échantillons.
 * @param y Valeurs échantillonnées.
 * @param mode Politique d'extrapolation.
 * @return Interpolateur construit.
 * @~
 */
inline BSplineInterpolator<double> fit_bspline(std::vector<double> knots,size_t degree,
    const std::vector<double>& x,const std::vector<double>& y,
    ExtrapolationMode mode=ExtrapolationMode::None) {
    core::BSplineBasis b(knots,degree);
    if(x.size()!=y.size() || x.size()<b.size()) INTERP_ERROR("BSpline: insufficient samples");
    Eigen::MatrixXd a=Eigen::MatrixXd::Zero(x.size(),b.size());
    Eigen::VectorXd rhs(x.size());
    for(size_t i=0;i<x.size();++i) {
        if(!std::isfinite(y[i])) INTERP_ERROR("BSpline: nonfinite sample");
        auto w=b.weights(x[i],0,ExtrapolationMode::Throw);
        for(size_t j=0;j<w.values.size();++j) a(i,w.first+j)=w.values[j];
        rhs(i)=y[i];
    }
    Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qr(a);
    if(qr.rank()!=a.cols()) INTERP_ERROR("BSpline: rank deficient collocation");
    Eigen::VectorXd c=qr.solve(rhs);
    if(!c.allFinite()) INTERP_ERROR("BSpline: nonfinite fit");
    return BSplineInterpolator<double>(std::move(knots),degree,
        std::vector<double>(c.data(),c.data()+c.size()),mode);
}
#endif


namespace core {
/** Immutable scattered geometry with positive per-axis metric scales.
 * Distance is Euclidean in scaled coordinates. Exact duplicate points
 * are rejected; the caller must consolidate repeated observations.
 */
/** @~english
 * @brief Immutable scattered coordinates with scaled distance and deterministic neighbor selection.
 * @tparam N Number of spatial dimensions.
 * @~french
 * @brief Coordonnées dispersées immuables avec distance mise à l'échelle et sélection déterministe des voisins.
 * @tparam N Nombre de dimensions spatiales.
 * @~
 */
template<size_t N>
class ScatteredPointCloud {
    static_assert(N>0,"Positive point dimension required");
public:
    /** @~english
     * @brief Physical coordinate vector.
     * @~french
     * @brief Vecteur de coordonnées physiques.
     * @~
     */
    using Point=std::array<double,N>;
    /** @~english
     * @brief Neighbor index and metric distance.
     * @~french
     * @brief Indice du voisin et distance métrique.
     * @~
     */
    struct Neighbor {
        /** @~english
         * @brief Original sample index.
         * @~french
         * @brief Indice original de l'échantillon.
         * @~
         */
        size_t index;
        /** @~english
         * @brief Scaled distance to the query.
         * @~french
         * @brief Distance mise à l'échelle jusqu'à la requête.
         * @~
         */
        double distance;
    };
private:
    std::vector<Point> points_;
    Point scales_;
public:
    static Point unit_scales() {Point s{};s.fill(1.);return s;}
    /**
     * @~english
     * @brief Construct a ScatteredPointCloud instance.
     * @param points Scattered sample coordinates.
     * @param scales Positive coordinate scales for the distance metric.
     * @~french
     * @brief Construit une instance de ScatteredPointCloud.
     * @param points Coordonnées des échantillons dispersés.
     * @param scales Échelles positives des coordonnées pour la métrique.
     * @~
     */
    explicit ScatteredPointCloud(std::vector<Point> points,Point scales=unit_scales())
        :points_(std::move(points)),scales_(scales) {
        if(points_.empty()) INTERP_ERROR("Scattered: empty point cloud");
        for(double s:scales_) if(!(s>0) || !std::isfinite(s))
            INTERP_ERROR("Scattered: invalid metric scale");
        for(const auto& p:points_) validate(p);
        auto sorted=points_;std::sort(sorted.begin(),sorted.end());
        if(std::adjacent_find(sorted.begin(),sorted.end())!=sorted.end())
            INTERP_ERROR("Scattered: duplicate points");
    }
    static void validate(const Point& p) {
        for(double q:p) if(!std::isfinite(q)) INTERP_ERROR("Scattered: nonfinite coordinate");
    }
    /** @~english
     * @brief Original sample coordinates.
     * @~french
     * @brief Coordonnées originales des échantillons.
     * @~
     */
    const std::vector<Point>& points() const {return points_;}
    /** @~english
     * @brief Metric coordinate scales.
     * @~french
     * @brief Échelles des coordonnées de la métrique.
     * @~
     */
    const Point& scales() const {return scales_;}
    /** @~english
     * @brief Return number of entries in the represented collection.
     * @~french
     * @brief Renvoie : Nombre d'éléments de la collection représentée.
     * @~
     */
    size_t size() const {return points_.size();}
    /**
     * @~english
     * @brief Compute scaled Euclidean distance with finite-result checks.
     * @param a First point.
     * @param b Second point.
     * @return Scaled distance.
     * @~french
     * @brief Calcule la distance euclidienne mise à l'échelle avec contrôle du résultat fini.
     * @param a Premier point.
     * @param b Second point.
     * @return Distance mise à l'échelle.
     * @~
     */
    double distance(const Point& a,const Point& b) const {
        validate(a);validate(b);
        double r=0;
        for(size_t d=0;d<N;++d) {
            // A raw coordinate difference may overflow even when the scaled distance is finite.
            double q=core::normalized_difference(a[d],b[d],scales_[d]);
            r=std::hypot(r,q);
        }
        if(!std::isfinite(r) || (r==0 && a!=b))
            INTERP_ERROR("Scattered: metric overflow or underflow");
        return r;
    }
    /** @~english
     * @brief Select neighbors by a linear scan, sorted by distance then original index.
     * @param p Query point.
     * @param count Maximum count; zero selects all eligible points.
     * @param radius Positive inclusive radius in scaled metric coordinates.
     * @return Selected neighbors, possibly empty.
     * @~french
     * @brief Sélectionne les voisins par parcours linéaire, triés par distance puis indice original.
     * @param p Point de requête.
     * @param count Nombre maximal ; zéro sélectionne tous les voisins admissibles.
     * @param radius Rayon inclusif positif dans la métrique mise à l'échelle.
     * @return Voisins sélectionnés, éventuellement aucun.
     * @~
     */
    std::vector<Neighbor> neighbors(const Point& p,size_t count=0,
        double radius=std::numeric_limits<double>::infinity()) const {
        INTERPOLATION_DETAIL_ZONE("ScatteredPointCloud::neighbors");
        validate(p);
        if(!(radius>0)) INTERP_ERROR("Scattered: invalid radius");
        std::vector<Neighbor> out;out.reserve(points_.size());
        for(size_t i=0;i<points_.size();++i) {
            double d=distance(p,points_[i]);
            if(d<=radius) out.push_back({i,d});
        }
        auto less=[](const Neighbor& a,const Neighbor& b) {
            return a.distance==b.distance?a.index<b.index:a.distance<b.distance;
        };
        if(count && count<out.size()) {
            std::partial_sort(out.begin(),out.begin()+count,out.end(),less);
            out.resize(count);
        } else std::sort(out.begin(),out.end(),less);
        return out;
    }
};
} // namespace core

/** Shepard inverse-distance weighting. Defined everywhere with at least
 * one neighbor inside the optional radius. No convex-hull restriction.
 * count=0 uses all neighbors; exact sample hits return the sample value.
 */
/** @~english
 * @brief Inverse-distance weighted interpolation of scattered samples.
 * @tparam T Sample or coefficient value type supporting the arithmetic required by the algorithm.
 * @tparam N Number of spatial dimensions.
 * @~french
 * @brief Interpolation de données dispersées par pondération inverse des distances.
 * @tparam T Type des valeurs ou coefficients supportant les opérations requises par l'algorithme.
 * @tparam N Nombre de dimensions spatiales.
 * @~
 */
template<typename T,size_t N>
class IDWInterpolator {
public:
    /** @~english
     * @brief Scattered point cloud type.
     * @~french
     * @brief Type de nuage de points dispersés.
     * @~
     */
    using Cloud=core::ScatteredPointCloud<N>;
    /** @~english
     * @brief Physical coordinate vector.
     * @~french
     * @brief Vecteur de coordonnées physiques.
     * @~
     */
    using Point=typename Cloud::Point;
    /** @~english
     * @brief Algorithm configuration.
     * @~french
     * @brief Configuration de l'algorithme.
     * @~
     */
    struct Options {
        /** @~english
         * @brief Positive inverse-distance exponent.
         * @~french
         * @brief Exposant positif de pondération inverse des distances.
         * @~
         */
        double power=2.;
        /** @~english
         * @brief Maximum neighbor count; zero selects all eligible points.
         * @~french
         * @brief Nombre maximal de voisins ; zéro sélectionne tous les points admissibles.
         * @~
         */
        size_t neighbors=0;
        /** @~english
         * @brief Inclusive radius in scaled metric coordinates.
         * @~french
         * @brief Rayon inclusif dans la métrique mise à l'échelle.
         * @~
         */
        double radius=std::numeric_limits<double>::infinity();
    };
private:
    std::shared_ptr<const Cloud> cloud_;
    std::vector<T> values_;
    Options options_;
public:
    IDWInterpolator(std::shared_ptr<const Cloud> cloud,std::vector<T> values,
        Options options=Options{}):cloud_(std::move(cloud)),values_(std::move(values)),options_(options) {
        if(!cloud_ || cloud_->size()!=values_.size())
            INTERP_ERROR("IDW: invalid sample shape");
        if(!(options_.power>0) || !std::isfinite(options_.power) || !(options_.radius>0))
            INTERP_ERROR("IDW: invalid power or radius");
    }
    IDWInterpolator(std::vector<Point> points,std::vector<T> values,
        Options options=Options{},Point scales=Cloud::unit_scales())
        :IDWInterpolator(std::make_shared<Cloud>(std::move(points),scales),
            std::move(values),options) {}
    /** @~english
     * @brief Underlying immutable point cloud.
     * @~french
     * @brief Nuage de points immuable sous-jacent.
     * @~
     */
    const Cloud& cloud() const {return *cloud_;}
    /** @~english
     * @brief Return stored sample or nodal data in representation order.
     * @~french
     * @brief Renvoie : Données échantillonnées ou nodales dans l'ordre de représentation.
     * @~
     */
    const std::vector<T>& ydata() const {return values_;}
    /**
     * @~english
     * @brief Evaluate the interpolant at the query coordinate.
     * @param p Query coordinate(s).
     * @return Interpolated value.
     * @~french
     * @brief Évalue l'interpolant à la coordonnée demandée.
     * @param p Coordonnée(s) d'évaluation.
     * @return Valeur interpolée.
     * @~
     */
    T eval(const Point& p) const {
        INTERPOLATION_DETAIL_ZONE("IDWInterpolator::eval");
        auto ns=cloud_->neighbors(p,options_.neighbors,options_.radius);
        if(ns.empty()) INTERP_ERROR("IDW: no neighbor within radius");
        if(ns.front().distance==0) return values_[ns.front().index];
        // Relative distances avoid overflow near a sample.
        const double nearest=ns.front().distance;
        std::vector<double> weights(ns.size(), 1.0);
        double sum=1.0;
        for(size_t j=1;j<ns.size();++j) {
            weights[j]=std::pow(nearest/ns[j].distance,options_.power);
            sum+=weights[j];
        }
        // Normalize before accumulation to avoid overflowing the numerator.
        return core::normalized_weighted_sum<T>(weights,sum,
            [&](size_t j)->const T& {return values_[ns[j].index];});
    }
    /**
     * @~english
     * @brief Evaluate queries in input order.
     * @param points Query coordinate(s).
     * @return One interpolated value per query.
     * @~french
     * @brief Évalue les requêtes dans leur ordre d'entrée.
     * @param points Coordonnée(s) d'évaluation.
     * @return Une valeur interpolée par requête.
     * @~
     */
    std::vector<T> eval_batch(const std::vector<Point>& points) const {
        INTERPOLATION_DETAIL_ZONE("IDWInterpolator::eval_batch");
        std::vector<T> out;out.reserve(points.size());
        for(const auto& p:points) out.push_back(eval(p));
        return out;
    }
    /** @~english
     * @brief Evaluate a contiguous array of queries in input order.
     * @param points Input array of at least n queries.
     * @param n Number of queries.
     * @param out Writable array of at least n values.
     * @~french
     * @brief Évalue un tableau contigu de requêtes dans l'ordre d'entrée.
     * @param points Tableau d'au moins n requêtes.
     * @param n Nombre de requêtes.
     * @param out Tableau accessible en écriture d'au moins n valeurs.
     * @~
     */
    void eval_batch(const Point* points,size_t n,T* out) const {
        INTERPOLATION_DETAIL_ZONE("IDWInterpolator::eval_batch");
        core::validate_batch(points,n,out);
        for(size_t i=0;i<n;++i) out[i]=eval(points[i]);
    }
};
/** @~english
 * @brief Alias for inverse-distance weighted interpolation.
 * @tparam T Value type.
 * @~french
 * @brief Alias de l'interpolation par pondération inverse des distances.
 * @tparam T Type des valeurs.
 * @~
 */
template<typename T,size_t N>
using ShepardInterpolator=IDWInterpolator<T,N>;


/** @~english
 * @brief Radial kernel families for scattered interpolation.
 * @~french
 * @brief Familles de noyaux radiaux pour données dispersées.
 * @~
 */
enum class RBFKernel {
    /** @~english
     * @brief Gaussian radial kernel.
     * @~french
     * @brief Noyau radial gaussien.
     * @~
     */
    Gaussian,
    /** @~english
     * @brief Multiquadric radial kernel.
     * @~french
     * @brief Noyau radial multiquadrique.
     * @~
     */
    Multiquadric,
    /** @~english
     * @brief Inverse multiquadric radial kernel.
     * @~french
     * @brief Noyau radial multiquadrique inverse.
     * @~
     */
    InverseMultiquadric,
    /** @~english
     * @brief Thin-plate spline kernel.
     * @~french
     * @brief Noyau spline plaque mince.
     * @~
     */
    ThinPlateSpline,
    /** @~english
     * @brief Polyharmonic kernel with configurable order.
     * @~french
     * @brief Noyau polyharmonique d'ordre configurable.
     * @~
     */
    Polyharmonic,
    /** @~english
     * @brief Compactly supported C2 Wendland kernel.
     * @~french
     * @brief Noyau de Wendland C2 à support compact.
     * @~
     */
    WendlandC2
};

namespace core {
/**
 * @~english
 * @brief Evaluate a radial kernel.
 * @param kernel Kernel family.
 * @param r Scaled radial distance.
 * @param epsilon Shape parameter.
 * @param order Polyharmonic order.
 * @return Kernel value.
 * @~french
 * @brief Évalue un noyau radial.
 * @param kernel Famille de noyau.
 * @param r Distance radiale mise à l'échelle.
 * @param epsilon Paramètre de forme.
 * @param order Ordre polyharmonique.
 * @return Valeur du noyau.
 * @~
 */
inline double rbf_value(RBFKernel kernel,double r,double epsilon,unsigned order) {
    if(!(r>=0) || !std::isfinite(r) || !(epsilon>0) || !std::isfinite(epsilon))
        INTERP_ERROR("RBF: invalid distance or shape");
    const double t=epsilon*r;
    double v=0;
    switch(kernel) {
    case RBFKernel::Gaussian: v=std::exp(-t*t);break;
    case RBFKernel::Multiquadric: v=-std::hypot(1.,t);break;
    case RBFKernel::InverseMultiquadric: v=1/std::hypot(1.,t);break;
    case RBFKernel::ThinPlateSpline: v=r==0?0:r*r*std::log(r);break;
    case RBFKernel::Polyharmonic:
        if(order<1 || order>5) INTERP_ERROR("RBF: unsupported polyharmonic order");
        v=r==0?0:std::pow(r,double(order))*(order%2?1.:std::log(r));
        if(order==1 || order==4 || order==5) v=-v;
        break;
    case RBFKernel::WendlandC2:
        if(t<1) {double q=1-t;v=q*q*q*q*(1+4*t);}break;
    default: INTERP_ERROR("RBF: unknown kernel");
    }
    if(!std::isfinite(v)) INTERP_ERROR("RBF: kernel overflow");
    return v;
}
/**
 * @~english
 * @brief Determine the minimum augmentation degree used by the kernel implementation.
 * @param k Kernel family.
 * @param order Polyharmonic order.
 * @return Minimum degree; zero alone does not distinguish optional augmentation.
 * @~french
 * @brief Détermine le degré minimal d'augmentation utilisé par l'implémentation du noyau.
 * @param k Famille de noyau.
 * @param order Ordre polyharmonique.
 * @return Degré minimal ; zéro seul ne distingue pas une augmentation facultative.
 * @~
 */
inline unsigned rbf_min_polynomial_degree(RBFKernel k,unsigned order) {
    switch(k) {
    case RBFKernel::Multiquadric:return 0;
    case RBFKernel::ThinPlateSpline:return 1;
    case RBFKernel::Polyharmonic:return order/2;
    default:return 0;
    }
}
} // namespace core

/** @~english
 * @brief Radial basis function interpolation with optional polynomial augmentation.
 * @tparam T Sample or coefficient value type supporting the arithmetic required by the algorithm.
 * @tparam N Number of spatial dimensions.
 * @~french
 * @brief Interpolation par fonctions de base radiales avec augmentation polynomiale optionnelle.
 * @tparam T Type des valeurs ou coefficients supportant les opérations requises par l'algorithme.
 * @tparam N Nombre de dimensions spatiales.
 * @~
 */
template<typename T,size_t N>
class RBFInterpolator {
public:
    /** @~english
     * @brief Scattered point cloud type.
     * @~french
     * @brief Type de nuage de points dispersés.
     * @~
     */
    using Cloud=core::ScatteredPointCloud<N>;
    /** @~english
     * @brief Physical coordinate vector.
     * @~french
     * @brief Vecteur de coordonnées physiques.
     * @~
     */
    using Point=typename Cloud::Point;
    /** @~english
     * @brief Monomial exponents by axis.
     * @~french
     * @brief Exposants des monômes par axe.
     * @~
     */
    using Powers=std::array<unsigned,N>;
    /** @~english
     * @brief Algorithm configuration.
     * @~french
     * @brief Configuration de l'algorithme.
     * @~
     */
    struct Options {
        /** @~english
         * @brief Radial kernel family.
         * @~french
         * @brief Famille de noyaux radiaux.
         * @~
         */
        RBFKernel kernel=RBFKernel::Gaussian;
        /** @~english
         * @brief Positive kernel shape parameter.
         * @~french
         * @brief Paramètre de forme positif du noyau.
         * @~
         */
        double epsilon=1.;
        /** @~english
         * @brief Polyharmonic order, from one to five.
         * @~french
         * @brief Ordre polyharmonique, de un à cinq.
         * @~
         */
        unsigned polyharmonic_order=3;
        /** @~english
         * @brief Polynomial augmentation degree; -1 selects the automatic minimum or none for positive definite kernels.
         * @~french
         * @brief Degré d'augmentation polynomiale ; -1 sélectionne le minimum automatique ou aucune augmentation pour les noyaux définis positifs.
         * @~
         */
        int polynomial_degree=-1; // automatic minimum, or no polynomial for PD kernels
        /** @~english
         * @brief Nonnegative diagonal regularization of the kernel system.
         * @~french
         * @brief Régularisation diagonale non négative du système de noyaux.
         * @~
         */
        double regularization=0.;
    };
private:
    std::shared_ptr<const Cloud> cloud_;
    Options options_;
    std::vector<Powers> powers_;
    std::vector<T> weights_,polynomial_;
    void enumerate(Powers& p,size_t d,unsigned remaining) {
        if(d==N) {if(!remaining) powers_.push_back(p);return;}
        for(unsigned k=0;k<=remaining;++k) {
            p[d]=k;enumerate(p,d+1,remaining-k);
        }
    }
    void initialize() {
        if(!cloud_ || !(options_.epsilon>0) || !std::isfinite(options_.epsilon) ||
            !(options_.regularization>=0) || !std::isfinite(options_.regularization) ||
            options_.polynomial_degree< -1 || options_.polynomial_degree>2)
            INTERP_ERROR("RBF: invalid options");
        core::rbf_value(options_.kernel,0,options_.epsilon,options_.polyharmonic_order);
        const bool conditional=options_.kernel==RBFKernel::Multiquadric ||
            options_.kernel==RBFKernel::ThinPlateSpline || options_.kernel==RBFKernel::Polyharmonic;
        if(options_.kernel==RBFKernel::WendlandC2 && N>3)
            INTERP_ERROR("RBF: Wendland C2 supported only through dimension three");
        if(conditional) {
            int min_degree=int(core::rbf_min_polynomial_degree(options_.kernel,options_.polyharmonic_order));
            if(options_.polynomial_degree==-1) options_.polynomial_degree=min_degree;
            if(options_.polynomial_degree<min_degree) INTERP_ERROR("RBF: insufficient polynomial degree");
        }
        Powers p{};
        for(int d=0;d<=options_.polynomial_degree;++d) enumerate(p,0,unsigned(d));
    }
    double monomial(const Point& p,const Powers& a) const {
        double v=1;
        const auto& origin=cloud_->points().front();
        for(size_t d=0;d<N;++d) if(a[d]) {
            // Use the same robust coordinate scaling as the radial distance for polynomial terms.
            double q=core::normalized_difference(p[d],origin[d],cloud_->scales()[d]);
            for(unsigned k=0;k<a[d];++k) v*=q;
        }
        if(!std::isfinite(v)) INTERP_ERROR("RBF: polynomial overflow");
        return v;
    }
    double kernel(const Point& a,const Point& b) const {
        return core::rbf_value(options_.kernel,cloud_->distance(a,b),
            options_.epsilon,options_.polyharmonic_order);
    }
public:
    RBFInterpolator(std::shared_ptr<const Cloud> cloud,std::vector<T> weights,
        std::vector<T> polynomial,Options options=Options{})
        :cloud_(std::move(cloud)),options_(options),weights_(std::move(weights)),
         polynomial_(std::move(polynomial)) {
        initialize();
        if(weights_.size()!=cloud_->size() || polynomial_.size()!=powers_.size())
            INTERP_ERROR("RBF: coefficient shape mismatch");
    }
    /** @~english
     * @brief Underlying immutable point cloud.
     * @~french
     * @brief Nuage de points immuable sous-jacent.
     * @~
     */
    const Cloud& cloud() const {return *cloud_;}
    /** @~english
     * @brief Stored algorithm configuration.
     * @~french
     * @brief Configuration stockée de l'algorithme.
     * @~
     */
    const Options& options() const {return options_;}
    /** @~english
     * @brief Monomial exponents in coefficient order.
     * @~french
     * @brief Exposants des monômes dans l'ordre des coefficients.
     * @~
     */
    const std::vector<Powers>& polynomial_powers() const {return powers_;}
    /** @~english
     * @brief Radial coefficients.
     * @~french
     * @brief Coefficients radiaux.
     * @~
     */
    const std::vector<T>& weights() const {return weights_;}
    /** @~english
     * @brief Polynomial augmentation coefficients.
     * @~french
     * @brief Coefficients d'augmentation polynomiale.
     * @~
     */
    const std::vector<T>& polynomial_coefficients() const {return polynomial_;}
    /**
     * @~english
     * @brief Evaluate the interpolant at the query coordinate.
     * @param p Query coordinate(s).
     * @return Interpolated value.
     * @~french
     * @brief Évalue l'interpolant à la coordonnée demandée.
     * @param p Coordonnée(s) d'évaluation.
     * @return Valeur interpolée.
     * @~
     */
    T eval(const Point& p) const {
        INTERPOLATION_DETAIL_ZONE("RBFInterpolator::eval");
        Cloud::validate(p);
        T out=weights_[0]*kernel(p,cloud_->points()[0]);
        for(size_t i=1;i<weights_.size();++i)
            out=out+weights_[i]*kernel(p,cloud_->points()[i]);
        for(size_t i=0;i<polynomial_.size();++i)
            out=out+polynomial_[i]*monomial(p,powers_[i]);
        return out;
    }
    /**
     * @~english
     * @brief Evaluate queries in input order.
     * @param points Query coordinate(s).
     * @return One interpolated value per query.
     * @~french
     * @brief Évalue les requêtes dans leur ordre d'entrée.
     * @param points Coordonnée(s) d'évaluation.
     * @return Une valeur interpolée par requête.
     * @~
     */
    std::vector<T> eval_batch(const std::vector<Point>& points) const {
        INTERPOLATION_DETAIL_ZONE("RBFInterpolator::eval_batch");
        std::vector<T> out;out.reserve(points.size());
        for(const auto& p:points) out.push_back(eval(p));
        return out;
    }
#if defined(INTERPOLATION_WITH_EIGEN) && INTERPOLATION_WITH_EIGEN
    // Generic RHS: factor the scalar system once, apply its QR solve
    // to scalar unit vectors to obtain a linear combination of samples.
    /**
     * @~english
     * @brief Fit coefficients to the supplied samples using the Eigen-backed linear algebra implementation.
     * @param cloud Shared immutable point cloud.
     * @param values Sample values in grid or cloud order.
     * @param options Algorithm configuration.
     * @return Constructed interpolator.
     * @~french
     * @brief Ajuste les coefficients aux échantillons fournis avec l'implémentation algébrique Eigen.
     * @param cloud Nuage de points immuable partagé.
     * @param values Valeurs dans l'ordre de la grille ou du nuage.
     * @param options Configuration de l'algorithme.
     * @return Interpolateur construit.
     * @~
     */
    static RBFInterpolator fit(std::shared_ptr<const Cloud> cloud,
        const std::vector<T>& values,Options options=Options{}) {
        INTERPOLATION_DETAIL_ZONE("RBFInterpolator::fit");
        if(!cloud || values.size()!=cloud->size()) INTERP_ERROR("RBF: invalid sample shape");
        RBFInterpolator out(cloud,options);
        const size_t n=cloud->size(),m=out.powers_.size();
        if(m>n || n>size_t(std::numeric_limits<Eigen::Index>::max())-m)
            INTERP_ERROR("RBF: invalid system size");
        Eigen::MatrixXd a=Eigen::MatrixXd::Zero(n+m,n+m);
        for(size_t i=0;i<n;++i) {
            for(size_t j=0;j<=i;++j)
                a(i,j)=a(j,i)=out.kernel(cloud->points()[i],cloud->points()[j]);
            a(i,i)+=options.regularization;
            for(size_t j=0;j<m;++j)
                a(i,n+j)=a(n+j,i)=out.monomial(cloud->points()[i],out.powers_[j]);
        }
        if(!a.allFinite()) INTERP_ERROR("RBF: nonfinite system");
        Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qr(a);
        if(qr.rank()!=a.cols()) INTERP_ERROR("RBF: rank deficient system");
        Eigen::MatrixXd rhs=Eigen::MatrixXd::Zero(n+m,n);
        rhs.topRows(n).setIdentity();
        Eigen::MatrixXd c=qr.solve(rhs);
        if(!c.allFinite()) INTERP_ERROR("RBF: nonfinite solution operator");
        for(size_t i=0;i<n+m;++i) {
            T v=values[0]*c(i,0);
            for(size_t j=1;j<n;++j) v=v+values[j]*c(i,j);
            if(i<n) out.weights_.push_back(v);else out.polynomial_.push_back(v);
        }
        return out;
    }
    /**
     * @~english
     * @brief Fit coefficients to the supplied samples using the Eigen-backed linear algebra implementation.
     * @param points Scattered sample coordinates.
     * @param values Sample values in grid or cloud order.
     * @param options Algorithm configuration.
     * @param scales Positive metric coordinate scales.
     * @return Constructed interpolator.
     * @~french
     * @brief Ajuste les coefficients aux échantillons fournis avec l'implémentation algébrique Eigen.
     * @param points Coordonnées des échantillons dispersés.
     * @param values Valeurs dans l'ordre de la grille ou du nuage.
     * @param options Configuration de l'algorithme.
     * @param scales Échelles positives des coordonnées de la métrique.
     * @return Interpolateur construit.
     * @~
     */
    static RBFInterpolator fit(std::vector<Point> points,const std::vector<T>& values,
        Options options=Options{},Point scales=Cloud::unit_scales()) {
        INTERPOLATION_DETAIL_ZONE("RBFInterpolator::fit");
        return fit(std::make_shared<Cloud>(std::move(points),scales),values,options);
    }
private:
    /**
     * @~english
     * @brief Construct a RBFInterpolator instance.
     * @param cloud Shared immutable scattered point cloud.
     * @param options Algorithm configuration.
     * @~french
     * @brief Construit une instance de RBFInterpolator.
     * @param cloud Nuage de points dispersés immuable partagé.
     * @param options Configuration de l'algorithme.
     * @~
     */
    RBFInterpolator(std::shared_ptr<const Cloud> cloud,Options options)
        :cloud_(std::move(cloud)),options_(options) {initialize();}
#endif
};


namespace core {
/** Nested dyadic hierarchy on [0,1]. Level zero contains both endpoints;
 * level l>0 contains odd multiples of 2^-l.
 */
/** @~english
 * @brief Hierarchical dyadic grid with weighted total-level truncation.
 * @tparam N Number of spatial dimensions.
 * @~french
 * @brief Grille dyadique hiérarchique tronquée selon un niveau total pondéré.
 * @tparam N Nombre de dimensions spatiales.
 * @~
 */
template<size_t N>
class SparseGrid {
    static_assert(N>0,"Positive sparse grid dimension required");
public:
    /** @~english
     * @brief Physical coordinate vector.
     * @~french
     * @brief Vecteur de coordonnées physiques.
     * @~
     */
    using Point=std::array<double,N>;
    /** @~english
     * @brief Hierarchical levels by axis.
     * @~french
     * @brief Niveaux hiérarchiques par axe.
     * @~
     */
    using Levels=std::array<unsigned,N>;
    /** @~english
     * @brief Hierarchical indices by axis.
     * @~french
     * @brief Indices hiérarchiques par axe.
     * @~
     */
    using Indices=std::array<size_t,N>;
    /** @~english
     * @brief Hierarchical sparse-grid node.
     * @~french
     * @brief Nœud hiérarchique de grille creuse.
     * @~
     */
    struct Node {
        /** @~english
         * @brief Hierarchical levels by axis.
         * @~french
         * @brief Niveaux hiérarchiques par axe.
         * @~
         */
        Levels levels;
        /** @~english
         * @brief Hierarchical indices by axis.
         * @~french
         * @brief Indices hiérarchiques par axe.
         * @~
         */
        Indices indices;
        /** @~english
         * @brief Physical node coordinates.
         * @~french
         * @brief Coordonnées physiques du nœud.
         * @~
         */
        Point point;
    };
private:
    Point lower_,upper_,width_;
    Levels costs_;
    unsigned budget_;
    size_t limit_;
    std::vector<Node> nodes_;
    void indices(Node& n,size_t d) {
        if(d==N) {
            if(nodes_.size()>=limit_) INTERP_ERROR("SparseGrid: node limit exceeded");
            nodes_.push_back(n);return;
        }
        unsigned l=n.levels[d];
        size_t end=l?size_t(1)<<l:1;
        for(size_t i=l?1:0;i<=end;i+=l?2:1) {
            n.indices[d]=i;
            double t=std::ldexp(double(i),-int(l));
            n.point[d]=t==1?upper_[d]:lower_[d]+width_[d]*t;
            indices(n,d+1);
        }
    }
    void levels(Node& n,size_t d,unsigned remaining) {
        if(d==N) {if(!remaining) indices(n,0);return;}
        for(unsigned l=0;l<=remaining/costs_[d];++l) {
            n.levels[d]=l;levels(n,d+1,remaining-l*costs_[d]);
        }
    }
public:
    static Levels unit_costs() {Levels c{};c.fill(1);return c;}
    /**
     * @~english
     * @brief Construct a SparseGrid instance.
     * @param lower Lower domain bounds.
     * @param upper Upper domain bounds.
     * @param budget Weighted total-level budget.
     * @param costs Positive per-axis level costs.
     * @param max_nodes Maximum permitted number of grid nodes.
     * @~french
     * @brief Construit une instance de SparseGrid.
     * @param lower Bornes inférieures du domaine.
     * @param upper Bornes supérieures du domaine.
     * @param budget Budget de niveau total pondéré.
     * @param costs Coûts de niveau positifs par axe.
     * @param max_nodes Nombre maximal de nœuds autorisé.
     * @~
     */
    SparseGrid(Point lower,Point upper,unsigned budget,Levels costs=unit_costs(),
        size_t max_nodes=1000000)
        :lower_(lower),upper_(upper),costs_(costs),budget_(budget),limit_(max_nodes) {
        if(!limit_ || budget_>30 || budget_>=std::numeric_limits<size_t>::digits)
            INTERP_ERROR("SparseGrid: invalid budget or node limit");
        for(size_t d=0;d<N;++d) {
            width_[d]=upper_[d]-lower_[d];
            if(!std::isfinite(lower_[d]) || !std::isfinite(upper_[d]) ||
               !(width_[d]>0) || !std::isfinite(width_[d]) || !costs_[d])
                INTERP_ERROR("SparseGrid: invalid bounds or level cost");
            const double step=std::ldexp(width_[d],-int(budget_/costs_[d]));
            if(!(step>0) || lower_[d]+step==lower_[d] || upper_[d]-step==upper_[d])
                INTERP_ERROR("SparseGrid: unresolved physical nodes");
        }
        Node n{};
        for(unsigned q=0;q<=budget_;++q) levels(n,0,q);
        // Reject physical coordinate collisions caused by rounding.
        std::vector<Point> p;p.reserve(nodes_.size());
        for(const auto& v:nodes_) p.push_back(v.point);
        std::sort(p.begin(),p.end());
        if(std::adjacent_find(p.begin(),p.end())!=p.end())
            INTERP_ERROR("SparseGrid: duplicate physical nodes");
    }
    /** @~english
     * @brief Hierarchical nodes in representation order.
     * @~french
     * @brief Nœuds hiérarchiques dans l'ordre de représentation.
     * @~
     */
    const std::vector<Node>& nodes() const {return nodes_;}
    /** @~english
     * @brief Return number of entries in the represented collection.
     * @~french
     * @brief Renvoie : Nombre d'éléments de la collection représentée.
     * @~
     */
    size_t size() const {return nodes_.size();}
    /** @~english
     * @brief Lower domain bound.
     * @~french
     * @brief Borne inférieure du domaine.
     * @~
     */
    const Point& lower() const {return lower_;}
    /** @~english
     * @brief Upper domain bound.
     * @~french
     * @brief Borne supérieure du domaine.
     * @~
     */
    const Point& upper() const {return upper_;}
    unsigned budget() const {return budget_;}
    /** @~english
     * @brief Level costs by axis.
     * @~french
     * @brief Coûts de niveau par axe.
     * @~
     */
    const Levels& costs() const {return costs_;}
    /**
     * @~english
     * @brief Map physical coordinates to the unit hypercube coordinate system.
     * @param p Physical query.
     * @param mode Extrapolation policy.
     * @return Normalized coordinates, possibly outside the unit cube.
     * @~french
     * @brief Transforme les coordonnées physiques vers le repère de l'hypercube unité.
     * @param p Requête physique.
     * @param mode Politique d'extrapolation.
     * @return Coordonnées normalisées, éventuellement hors du cube unité.
     * @~
     */
    Point normalize(const Point& p,ExtrapolationMode mode) const {
        Point t{};
        for(size_t d=0;d<N;++d) {
            if(!std::isfinite(p[d])) INTERP_ERROR("SparseGrid: nonfinite query");
            if(mode==ExtrapolationMode::Throw && (p[d]<lower_[d] || p[d]>upper_[d]))
                INTERP_ERROR("SparseGrid: outside domain");
            const double q=mode==ExtrapolationMode::None?clamp(p[d],lower_[d],upper_[d]):p[d];
            // Avoid overflowing the physical displacement before mapping to the unit domain.
            t[d]=core::normalized_difference(q,lower_[d],width_[d]);
            if(!std::isfinite(t[d])) INTERP_ERROR("SparseGrid: coordinate overflow");
        }
        return t;
    }
    /**
     * @~english
     * @brief Evaluate the tensor product of hierarchical one-dimensional basis functions.
     * @param n Hierarchical node descriptor.
     * @param t Normalized coordinates.
     * @return Tensor basis value.
     * @~french
     * @brief Évalue le produit tensoriel des fonctions de base hiérarchiques unidimensionnelles.
     * @param n Descripteur du nœud hiérarchique.
     * @param t Coordonnées normalisées.
     * @return Valeur de la base tensorielle.
     * @~
     */
    static double basis(const Node& n,const Point& t) {
        double v=1;
        for(size_t d=0;d<N;++d) {
            const unsigned l=n.levels[d];
            const size_t i=n.indices[d];
            double w;
            if(!l) w=i?t[d]:1-t[d];
            else {
                const double u=std::ldexp(t[d],int(l));
                // Continue the first/last linear cell outside the domain.
                if(t[d]<0 && i==1) w=u;
                else if(t[d]>1 && i==(size_t(1)<<l)-1) w=std::ldexp(1-t[d],int(l));
                else w=std::max(0.,1-std::abs(u-double(i)));
            }
            v*=w;
            if(v==0) break;
        }
        if(!std::isfinite(v)) INTERP_ERROR("SparseGrid: basis overflow");
        return v;
    }
};
} // namespace core

/** Hierarchical tensor hat interpolation on a downward-closed Smolyak
 * index set sum(cost[d]*level[d]) <= budget. Samples follow grid.nodes().
 */
/** @~english
 * @brief Hierarchical sparse-grid interpolation using surpluses.
 * @tparam T Sample or coefficient value type supporting the arithmetic required by the algorithm.
 * @tparam N Number of spatial dimensions.
 * @~french
 * @brief Interpolation hiérarchique sur grille creuse utilisant les surplus.
 * @tparam T Type des valeurs ou coefficients supportant les opérations requises par l'algorithme.
 * @tparam N Nombre de dimensions spatiales.
 * @~
 */
template<typename T,size_t N>
class SparseGridInterpolator {
public:
    /** @~english
     * @brief Underlying grid type.
     * @~french
     * @brief Type de grille sous-jacente.
     * @~
     */
    using Grid=core::SparseGrid<N>;
    /** @~english
     * @brief Physical coordinate vector.
     * @~french
     * @brief Vecteur de coordonnées physiques.
     * @~
     */
    using Point=typename Grid::Point;
private:
    std::shared_ptr<const Grid> grid_;
    std::vector<T> surplus_;
    ExtrapolationMode mode_;
public:
    /**
     * @~english
     * @brief Construct a SparseGridInterpolator instance.
     * @param grid Shared immutable rectilinear grid.
     * @param values Sample values in the ordering defined by the grid or mesh.
     * @param mode Extrapolation policy.
     * @~french
     * @brief Construit une instance de SparseGridInterpolator.
     * @param grid Grille rectiligne immuable partagée.
     * @param values Valeurs dans l'ordre défini par la grille ou le maillage.
     * @param mode Politique d'extrapolation.
     * @~
     */
    SparseGridInterpolator(std::shared_ptr<const Grid> grid,const std::vector<T>& values,
        ExtrapolationMode mode=ExtrapolationMode::None)
        :grid_(std::move(grid)),mode_(mode) {
        if(!grid_ || values.size()!=grid_->size()) INTERP_ERROR("SparseGrid: invalid sample shape");
        surplus_.reserve(values.size());
        for(size_t i=0;i<values.size();++i) {
            const auto& node=grid_->nodes()[i];
            Point t{};
            for(size_t d=0;d<N;++d) t[d]=std::ldexp(double(node.indices[d]),-int(node.levels[d]));
            T s=values[i];
            for(size_t j=0;j<i;++j) {
                double w=Grid::basis(grid_->nodes()[j],t);
                if(w!=0) s=s+surplus_[j]*(-w);
            }
            surplus_.push_back(s);
        }
    }
    template<typename F>
    /**
     * @~english
     * @brief Sample the callable on hierarchical grid nodes and construct the surplus representation.
     * @param grid Shared hierarchical grid.
     * @param f Callable evaluated at sample coordinates.
     * @param mode Extrapolation policy.
     * @return Constructed interpolator.
     * @~french
     * @brief Échantillonne la fonction aux nœuds de la grille hiérarchique et construit la représentation par surplus.
     * @param grid Grille hiérarchique partagée.
     * @param f Fonction évaluée aux coordonnées échantillonnées.
     * @param mode Politique d'extrapolation.
     * @return Interpolateur construit.
     * @~
     */
    static SparseGridInterpolator from_function(std::shared_ptr<const Grid> grid,F f,
        ExtrapolationMode mode=ExtrapolationMode::None) {
        if(!grid) INTERP_ERROR("SparseGrid: null grid");
        std::vector<T> values;values.reserve(grid->size());
        for(const auto& n:grid->nodes()) values.push_back(f(n.point));
        return SparseGridInterpolator(std::move(grid),values,mode);
    }
    /** @~english
     * @brief Return underlying immutable grid.
     * @~french
     * @brief Renvoie : Grille immuable sous-jacente.
     * @~
     */
    const Grid& grid() const {return *grid_;}
    /** @~english
     * @brief Return hierarchical coefficients in node order.
     * @~french
     * @brief Renvoie : Coefficients hiérarchiques dans l'ordre des nœuds.
     * @~
     */
    const std::vector<T>& surpluses() const {return surplus_;}
    /**
     * @~english
     * @brief Evaluate the interpolant at the query coordinate.
     * @param p Query coordinate(s).
     * @return Interpolated value.
     * @~french
     * @brief Évalue l'interpolant à la coordonnée demandée.
     * @param p Coordonnée(s) d'évaluation.
     * @return Valeur interpolée.
     * @~
     */
    T eval(const Point& p) const {
        INTERPOLATION_DETAIL_ZONE("SparseGridInterpolator::eval");
        auto t=grid_->normalize(p,mode_);
        T out=surplus_[0]*Grid::basis(grid_->nodes()[0],t);
        for(size_t i=1;i<surplus_.size();++i) {
            double w=Grid::basis(grid_->nodes()[i],t);
            if(w!=0) out=out+surplus_[i]*w;
        }
        return out;
    }
    /**
     * @~english
     * @brief Evaluate queries in input order.
     * @param points Query coordinate(s).
     * @return One interpolated value per query.
     * @~french
     * @brief Évalue les requêtes dans leur ordre d'entrée.
     * @param points Coordonnée(s) d'évaluation.
     * @return Une valeur interpolée par requête.
     * @~
     */
    std::vector<T> eval_batch(const std::vector<Point>& points) const {
        INTERPOLATION_DETAIL_ZONE("SparseGridInterpolator::eval_batch");
        std::vector<T> out;out.reserve(points.size());
        for(const auto& p:points) out.push_back(eval(p));
        return out;
    }
};


/** @~english
 * @brief Termination reason for adaptive sparse-grid construction.
 * @~french
 * @brief Motif d'arrêt de la construction adaptative.
 * @~
 */
enum class SparseGridStatus {
    /** @~english
     * @brief Frontier indicator meets tolerance; no global error guarantee.
     * @~french
     * @brief Indicateur du front inférieur ou égal à la tolérance ; aucune garantie d'erreur globale.
     * @~
     */
    ToleranceReached,
    /** @~english
     * @brief Evaluation budget prevents further refinement.
     * @~french
     * @brief Budget d'évaluations empêchant un raffinement supplémentaire.
     * @~
     */
    EvaluationBudget,
    /** @~english
     * @brief Maximum level prevents further refinement.
     * @~french
     * @brief Niveau maximal empêchant un raffinement supplémentaire.
     * @~
     */
    LevelLimit
};

/** Dimension-adaptive hierarchical interpolation. Active frontier blocks
 * are sampled once and included in the approximation immediately.
 * Unsampled features may be missed even when the frontier indicator is zero.
 */
/** @~english
 * @brief Dimension-adaptive hierarchical sparse-grid interpolation.
 * @tparam T Sample or coefficient value type supporting the arithmetic required by the algorithm.
 * @tparam N Number of spatial dimensions.
 * @~french
 * @brief Interpolation hiérarchique sur grille creuse adaptative en dimension.
 * @tparam T Type des valeurs ou coefficients supportant les opérations requises par l'algorithme.
 * @tparam N Nombre de dimensions spatiales.
 * @~
 */
template<typename T,size_t N>
class AdaptiveSparseGridInterpolator {
public:
    /** @~english
     * @brief Underlying grid type.
     * @~french
     * @brief Type de grille sous-jacente.
     * @~
     */
    using Grid=core::SparseGrid<N>;
    /** @~english
     * @brief Physical coordinate vector.
     * @~french
     * @brief Vecteur de coordonnées physiques.
     * @~
     */
    using Point=typename Grid::Point;
    /** @~english
     * @brief Hierarchical levels by axis.
     * @~french
     * @brief Niveaux hiérarchiques par axe.
     * @~
     */
    using Levels=typename Grid::Levels;
    /** @~english
     * @brief Hierarchical grid node type.
     * @~french
     * @brief Type de nœud de grille hiérarchique.
     * @~
     */
    using Node=typename Grid::Node;
    /** @~english
     * @brief Algorithm configuration.
     * @~french
     * @brief Configuration de l'algorithme.
     * @~
     */
    struct Options {
        /** @~english
         * @brief Target frontier indicator, not a rigorous global error bound. Unsampled features may be missed.
         * @~french
         * @brief Indicateur cible du front, et non borne rigoureuse de l'erreur globale. Des variations non échantillonnées peuvent être ignorées.
         * @~
         */
        double tolerance=1e-6;
        /** @~english
         * @brief Maximum total refinement level.
         * @~french
         * @brief Niveau total maximal de raffinement.
         * @~
         */
        unsigned max_level=12;
        /** @~english
         * @brief Maximum number of function evaluations.
         * @~french
         * @brief Nombre maximal d'évaluations de la fonction.
         * @~
         */
        size_t max_evaluations=10000;
        /** @~english
         * @brief Initial isotropic total level.
         * @~french
         * @brief Niveau total isotrope initial.
         * @~
         */
        unsigned initial_level=1;
        /** @~english
         * @brief Extrapolation policy.
         * @~french
         * @brief Politique d'extrapolation.
         * @~
         */
        ExtrapolationMode mode=ExtrapolationMode::None;
    };
    /** @~english
     * @brief Adaptive refinement termination report.
     * @~french
     * @brief Rapport d'arrêt du raffinement adaptatif.
     * @~
     */
    struct Diagnostics {
        /** @~english
         * @brief Termination reason.
         * @~french
         * @brief Motif d'arrêt.
         * @~
         */
        SparseGridStatus status=SparseGridStatus::LevelLimit;
        /** @~english
         * @brief Number of sampled function values.
         * @~french
         * @brief Nombre de valeurs échantillonnées.
         * @~
         */
        size_t evaluations=0;
        /** @~english
         * @brief Sum of maximum surplus norms of active blocks, including level-limited blocks.
         * @~french
         * @brief Somme des normes maximales des surplus des blocs actifs, y compris ceux au niveau maximal.
         * @~
         */
        double frontier_indicator=0;
    };
private:
    /** @~english
     * @brief Adaptive refinement block.
     * @~french
     * @brief Bloc de raffinement adaptatif.
     * @~
     */
    struct Block {
        /** @~english
         * @brief Hierarchical levels by axis.
         * @~french
         * @brief Niveaux hiérarchiques par axe.
         * @~
         */
        Levels levels;
        /** @~english
         * @brief Block surplus indicator.
         * @~french
         * @brief Indicateur de surplus du bloc.
         * @~
         */
        double indicator;
        /** @~english
         * @brief Whether the block has been expanded.
         * @~french
         * @brief Indique si le bloc a été développé.
         * @~
         */
        bool expanded;
    };
    Point lower_,upper_;
    Options options_;
    Diagnostics diagnostics_;
    std::vector<Node> nodes_;
    std::vector<T> surplus_;
    std::vector<Block> blocks_;
    /**
     * @~english
     * @brief Construct a AdaptiveSparseGridInterpolator instance.
     * @param lower Lower domain bounds.
     * @param upper Upper domain bounds.
     * @param options Algorithm configuration.
     * @~french
     * @brief Construit une instance de AdaptiveSparseGridInterpolator.
     * @param lower Bornes inférieures du domaine.
     * @param upper Bornes supérieures du domaine.
     * @param options Configuration de l'algorithme.
     * @~
     */
    AdaptiveSparseGridInterpolator(Point lower,Point upper,Options options)
        :lower_(lower),upper_(upper),options_(options) {
        if(!(options.tolerance>=0) || !std::isfinite(options.tolerance) ||
           options.max_level>30 || options.max_level>=std::numeric_limits<size_t>::digits ||
           options.initial_level>options.max_level || !options.max_evaluations)
            INTERP_ERROR("AdaptiveSparseGrid: invalid options");
        for(size_t d=0;d<N;++d) {
            double h=upper[d]-lower[d],step=std::ldexp(h,-int(options.max_level));
            if(!(h>0) || !std::isfinite(h) || !(step>0) ||
               lower[d]+step==lower[d] || upper[d]-step==upper[d])
                INTERP_ERROR("AdaptiveSparseGrid: invalid or unresolved bounds");
        }
    }
    size_t find(const Levels& l) const {
        INTERPOLATION_DETAIL_ZONE("AdaptiveSparseGridInterpolator::find");
        for(size_t i=0;i<blocks_.size();++i) if(blocks_[i].levels==l) return i;
        return blocks_.size();
    }
    bool admissible(const Levels& l) const {
        for(size_t d=0;d<N;++d) if(l[d]) {
            auto p=l;--p[d];
            auto i=find(p);
            if(i==blocks_.size() || !blocks_[i].expanded) return false;
        }
        return true;
    }
    size_t count(const Levels& l,size_t cap) const {
        size_t n=1;
        for(unsigned v:l) {
            size_t k=v?size_t(1)<<(v-1):2;
            if(n>cap/k) return 0;
            n*=k;
        }
        return n;
    }
    template<typename F,typename Norm>
    void sample(Node& node,size_t d,F& f,Norm& norm,double& indicator) {
        if(d==N) {
            Point t{};
            for(size_t j=0;j<N;++j) t[j]=std::ldexp(double(node.indices[j]),-int(node.levels[j]));
            T s=f(node.point);
            for(size_t j=0;j<nodes_.size();++j) {
                double w=Grid::basis(nodes_[j],t);
                if(w!=0) s=s+surplus_[j]*(-w);
            }
            double e=norm(s);
            if(!(e>=0) || !std::isfinite(e)) INTERP_ERROR("AdaptiveSparseGrid: invalid surplus norm");
            indicator=std::max(indicator,e);
            nodes_.push_back(node);surplus_.push_back(std::move(s));
            ++diagnostics_.evaluations;return;
        }
        unsigned l=node.levels[d];
        size_t end=l?size_t(1)<<l:1;
        for(size_t i=l?1:0;i<=end;i+=l?2:1) {
            node.indices[d]=i;
            double t=std::ldexp(double(i),-int(l));
            node.point[d]=t==1?upper_[d]:lower_[d]+(upper_[d]-lower_[d])*t;
            sample(node,d+1,f,norm,indicator);
        }
    }
    template<typename F,typename Norm>
    void add(const Levels& l,F& f,Norm& norm) {
        Node node{};node.levels=l;double e=0;
        sample(node,0,f,norm,e);blocks_.push_back({l,e,false});
    }
    template<typename F,typename Norm>
    void seed(Levels& l,size_t d,unsigned remaining,F& f,Norm& norm) {
        if(d==N) {
            if(remaining) return;
            if(!count(l,options_.max_evaluations-diagnostics_.evaluations))
                INTERP_ERROR("AdaptiveSparseGrid: insufficient initial budget");
            add(l,f,norm);return;
        }
        for(unsigned k=0;k<=remaining;++k) {
            l[d]=k;seed(l,d+1,remaining-k,f,norm);
        }
    }
public:
    template<typename F,typename Norm>
    /**
     * @~english
     * @brief Sample the callable on hierarchical grid nodes and construct the surplus representation.
     * @param lower Lower domain bounds.
     * @param upper Upper domain bounds.
     * @param f Callable evaluated at sample coordinates.
     * @param norm Callable returning a nonnegative scalar surplus norm.
     * @param options Algorithm configuration.
     * @return Constructed interpolator.
     * @~french
     * @brief Échantillonne la fonction aux nœuds de la grille hiérarchique et construit la représentation par surplus.
     * @param lower Bornes inférieures du domaine.
     * @param upper Bornes supérieures du domaine.
     * @param f Fonction évaluée aux coordonnées échantillonnées.
     * @param norm Fonction retournant une norme scalaire non négative du surplus.
     * @param options Configuration de l'algorithme.
     * @return Interpolateur construit.
     * @~
     */
    static AdaptiveSparseGridInterpolator from_function(Point lower,Point upper,F f,Norm norm,
        Options options=Options{}) {
        AdaptiveSparseGridInterpolator out(lower,upper,options);
        Levels l{};
        for(unsigned q=0;q<=options.initial_level;++q) out.seed(l,0,q,f,norm);
        // All strict ancestors of the initial frontier are already expanded.
        for(auto& b:out.blocks_) {
            unsigned sum=0;for(unsigned k:b.levels) sum+=k;
            b.expanded=sum<options.initial_level;
        }
        for(;;) {
            size_t best=out.blocks_.size();double total=0;
            for(size_t i=0;i<out.blocks_.size();++i) if(!out.blocks_[i].expanded) {
                total+=out.blocks_[i].indicator;
                unsigned level=0;
                for(unsigned k:out.blocks_[i].levels) level+=k;
                // Saturated blocks still contribute to the frontier indicator.
                if(level<options.max_level &&
                   (best==out.blocks_.size() || out.blocks_[i].indicator>out.blocks_[best].indicator))
                    best=i;
            }
            out.diagnostics_.frontier_indicator=total;
            if(total<=options.tolerance) {
                out.diagnostics_.status=SparseGridStatus::ToleranceReached;break;
            }
            if(best==out.blocks_.size()) {out.diagnostics_.status=SparseGridStatus::LevelLimit;break;}
            auto parent=out.blocks_[best].levels;
            out.blocks_[best].expanded=true;
            std::vector<Levels> children;
            size_t remaining=options.max_evaluations-out.diagnostics_.evaluations;
            for(size_t d=0;d<N;++d) {
                auto child=parent;++child[d];
                unsigned sum=0;for(unsigned k:child) sum+=k;
                if(sum>options.max_level) continue;
                if(out.find(child)!=out.blocks_.size() || !out.admissible(child)) continue;
                size_t n=out.count(child,remaining);
                if(!n) {
                    out.blocks_[best].expanded=false;
                    out.diagnostics_.status=SparseGridStatus::EvaluationBudget;
                    return out;
                }
                remaining-=n;children.push_back(child);
            }
            for(const auto& child:children) out.add(child,f,norm);
        }
        return out;
    }
    template<typename F>
    /**
     * @~english
     * @brief Sample the callable on hierarchical grid nodes and construct the surplus representation.
     * @param lower Lower domain bounds.
     * @param upper Upper domain bounds.
     * @param f Callable evaluated at sample coordinates.
     * @param options Algorithm configuration.
     * @return Constructed interpolator.
     * @~french
     * @brief Échantillonne la fonction aux nœuds de la grille hiérarchique et construit la représentation par surplus.
     * @param lower Bornes inférieures du domaine.
     * @param upper Bornes supérieures du domaine.
     * @param f Fonction évaluée aux coordonnées échantillonnées.
     * @param options Configuration de l'algorithme.
     * @return Interpolateur construit.
     * @~
     */
    static AdaptiveSparseGridInterpolator from_function(Point lower,Point upper,F f,
        Options options=Options{}) {
        return from_function(lower,upper,f,[](const T& v){using std::abs;return double(abs(v));},options);
    }
    /** @~english
     * @brief Return adaptive construction termination report.
     * @~french
     * @brief Renvoie : Rapport d'arrêt de la construction adaptative.
     * @~
     */
    const Diagnostics& diagnostics() const {return diagnostics_;}
    /** @~english
     * @brief Hierarchical nodes in representation order.
     * @~french
     * @brief Nœuds hiérarchiques dans l'ordre de représentation.
     * @~
     */
    const std::vector<Node>& nodes() const {return nodes_;}
    /** @~english
     * @brief Return hierarchical coefficients in node order.
     * @~french
     * @brief Renvoie : Coefficients hiérarchiques dans l'ordre des nœuds.
     * @~
     */
    const std::vector<T>& surpluses() const {return surplus_;}
    /**
     * @~english
     * @brief Evaluate the interpolant at the query coordinate.
     * @param p Query coordinate(s).
     * @return Interpolated value.
     * @~french
     * @brief Évalue l'interpolant à la coordonnée demandée.
     * @param p Coordonnée(s) d'évaluation.
     * @return Valeur interpolée.
     * @~
     */
    T eval(const Point& p) const {
        INTERPOLATION_DETAIL_ZONE("AdaptiveSparseGridInterpolator::eval");
        Point t{};
        for(size_t d=0;d<N;++d) {
            if(!std::isfinite(p[d])) INTERP_ERROR("AdaptiveSparseGrid: nonfinite query");
            if(options_.mode==ExtrapolationMode::Throw && (p[d]<lower_[d] || p[d]>upper_[d]))
                INTERP_ERROR("AdaptiveSparseGrid: outside domain");
            double q=options_.mode==ExtrapolationMode::None?clamp(p[d],lower_[d],upper_[d]):p[d];
            // Normalize the physical displacement before evaluating the hierarchical basis.
            t[d]=core::normalized_difference(q,lower_[d],upper_[d]-lower_[d]);
            if(!std::isfinite(t[d])) INTERP_ERROR("AdaptiveSparseGrid: coordinate overflow");
        }
        T out=surplus_[0]*Grid::basis(nodes_[0],t);
        for(size_t i=1;i<nodes_.size();++i) {
            double w=Grid::basis(nodes_[i],t);
            if(w!=0) out=out+surplus_[i]*w;
        }
        return out;
    }
    /**
     * @~english
     * @brief Evaluate queries in input order.
     * @param points Query coordinate(s).
     * @return One interpolated value per query.
     * @~french
     * @brief Évalue les requêtes dans leur ordre d'entrée.
     * @param points Coordonnée(s) d'évaluation.
     * @return Une valeur interpolée par requête.
     * @~
     */
    std::vector<T> eval_batch(const std::vector<Point>& points) const {
        INTERPOLATION_DETAIL_ZONE("AdaptiveSparseGridInterpolator::eval_batch");
        std::vector<T> out;out.reserve(points.size());
        for(const auto& p:points) out.push_back(eval(p));
        return out;
    }
};

} // namespace interpolation

#undef INTERPOLATION_DETAIL_ZONE

// EOF
