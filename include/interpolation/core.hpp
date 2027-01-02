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
// The version header is generated from the root VERSION file by CMake or Conan
// and is never checked in. Direct header-only usage without it falls back to
// an "unknown" version string.
#if defined(__has_include)
#if __has_include("interpolation/version.hpp")
#include "interpolation/version.hpp"
#endif
#endif
#ifndef INTERPOLATION_VERSION
#define INTERPOLATION_VERSION "unknown"
#endif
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


} // namespace interpolation
