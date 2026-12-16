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
 * summing to 2 within roundoff.
 *
 * The z index varies fastest. Sample @f$(i n_y+j)n_z+k@f$ has point
 * @f$(x_i,y_j,z_k)@f$ and weight @f$w_i^x w_j^y w_k^z@f$. All factors
 * retain their order, including duplicate nodes and signed or zero weights.
 * For reduced integration, pass the reduced targets and matching factors.
 *
 * @param px Minimum degree in x (0 to 255).
 * @param py Minimum degree in y (0 to 255).
 * @param pz Minimum degree in z (0 to 255).
 * @param x_rule Line rule with declared exactness @f$e_x \geq p_x@f$.
 * @param y_rule Line rule with declared exactness @f$e_y \geq p_y@f$.
 * @param z_rule Line rule with declared exactness @f$e_z \geq p_z@f$.
 * @return Hex rule with measure 8 and total-degree exactness @f$\min(e_x,e_y,e_z)@f$.
 * @throws InvalidArgumentException If a target or factor is invalid, or
 *         @f$n_x n_y n_z@f$ exceeds @f$128^3@f$ points.
 * @throws ConvergenceException If product weights are nonfinite or fail
 *         to reproduce measure 8 within roundoff.
 */
[[nodiscard]] QuadratureRule make_hexahedron_rule(int px, int py, int pz,
    const QuadratureRule& x_rule, const QuadratureRule& y_rule, const QuadratureRule& z_rule);

/**
 * @brief Reuse one line rule in all three directions of @f$[-1,1]^3@f$.
 * @details Equivalent to make_hexahedron_rule(p, p, p, line_rule, line_rule, line_rule)
 * with the same ordering, validation and exceptions.
 * @param p Minimum degree in each direction (0 to 255).
 * @param line_rule Line rule with 1 to 128 points and exactness at least @p p.
 * @return Hex rule with the exactness of @p line_rule and @f$n^3@f$ samples
 *         for @f$n@f$ line points.
 */
[[nodiscard]] QuadratureRule make_hexahedron_rule(int p, const QuadratureRule& line_rule);

/** @} */

} // namespace svmp::FE::quadrature

#endif // SVMP_FE_HEXAHEDRON_QUADRATURE_H
