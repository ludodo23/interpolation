#pragma once
#include "interpolation/core.hpp"

namespace interpolation {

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



} // namespace interpolation
