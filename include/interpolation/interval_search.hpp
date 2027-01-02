#pragma once
#include "interpolation/numerics.hpp"

namespace interpolation {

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


} // namespace interpolation
