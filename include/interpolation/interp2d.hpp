#pragma once
#include "interpolation/interpnd.hpp"

namespace interpolation {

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

} // namespace interpolation
