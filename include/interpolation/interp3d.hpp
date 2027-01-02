#pragma once
#include "interpolation/interpnd.hpp"

namespace interpolation {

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
 * @brief Convenience alias for the TriquinticHermite specialization.
 * @tparam T Value type.
 * @~french
 * @brief Alias pratique de la spécialisation TriquinticHermite.
 * @tparam T Type des valeurs.
 * @~
 */
template<typename T>
using TriquinticHermiteInterpolator=TensorHermiteInterpolator<T,3,2>;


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
 * @brief Convenience alias for the TetrahedralMesh specialization.
 * @tparam T Value type.
 * @~french
 * @brief Alias pratique de la spécialisation TetrahedralMesh.
 * @tparam T Type des valeurs.
 * @~
 */
template<typename T>
using TetrahedralMeshInterpolator=SimplexInterpolator<T,3>;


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



} // namespace interpolation
