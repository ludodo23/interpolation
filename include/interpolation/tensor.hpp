#pragma once
#include "interpolation/core.hpp"

namespace interpolation {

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

#endif

} // namespace interpolation
