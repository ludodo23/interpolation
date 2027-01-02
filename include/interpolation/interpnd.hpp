#pragma once
#include "interpolation/tensor.hpp"

namespace interpolation {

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
