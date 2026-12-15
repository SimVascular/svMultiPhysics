// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#ifndef SVMP_FE_HEXAHEDRON_QUADRATURE_H
#define SVMP_FE_HEXAHEDRON_QUADRATURE_H

/**
 * @file HexahedronQuadrature.h
 * @brief Tensor product quadrature on the reference cube.
 * @ingroup FE_Quadrature
 */

#include "FE/Quadrature/QuadratureRule.h"

namespace svmp::FE::quadrature {

/** @addtogroup FE_Quadrature
 * @{
 */

/**
 * @brief Tensor product of three line rules on @f$[-1,1]^3@f$.
 *
 * Each factor must be a nonempty Line rule on @f$[-1,1]@f$ with weights
 * summing to 2 within roundoff. The declared degree of each factor must
 * meet its directional target.
 *
 * The z index varies fastest. Sample @f$(i n_y+j)n_z+k@f$ has point
 * @f$(x_i,y_j,z_k)@f$ and weight @f$w_i^x w_j^y w_k^z@f$. All factors
 * retain their order, including duplicate nodes and signed or zero weights.
 *
 * @param px Minimum degree in @f$x@f$ (0 through 255).
 * @param py Minimum degree in @f$y@f$ (0 through 255).
 * @param pz Minimum degree in @f$z@f$ (0 through 255).
 * @param x_rule Line rule for the first coordinate.
 * @param y_rule Line rule for the second coordinate.
 * @param z_rule Line rule for the third coordinate.
 * @return Owning Hex rule with measure 8 and the smallest declared factor degree.
 * @throws InvalidArgumentException If an input violates these requirements
 *         or the product exceeds @f$128^3@f$ points.
 * @throws ConvergenceException If a weight is nonfinite or the weights
 *         do not sum to the cube volume 8 within roundoff.
 */
[[nodiscard]] QuadratureRule make_hexahedron_rule(int px, int py, int pz,
    const QuadratureRule& x_rule, const QuadratureRule& y_rule, const QuadratureRule& z_rule);

/**
 * @brief Reuse one line rule in all three directions.
 * @details Equivalent to make_hexahedron_rule(p, p, p, line_rule, line_rule, line_rule)
 * with the same validation and ordering.
 * @param p Minimum degree in each coordinate (0 through 255).
 * @param line_rule Line rule with 1 through 128 points and degree at least @p p.
 * @return Owning Hex rule with the line degree and @f$n^3@f$ samples for
 *         @f$n@f$ line points.
 */
[[nodiscard]] QuadratureRule make_hexahedron_rule(int p, const QuadratureRule& line_rule);

/** @} */

} // namespace svmp::FE::quadrature

#endif // SVMP_FE_HEXAHEDRON_QUADRATURE_H
