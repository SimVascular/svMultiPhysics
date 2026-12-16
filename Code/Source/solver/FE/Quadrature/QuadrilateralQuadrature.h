// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#ifndef SVMP_FE_QUADRILATERAL_QUADRATURE_H
#define SVMP_FE_QUADRILATERAL_QUADRATURE_H

/**
 * @file QuadrilateralQuadrature.h
 * @brief Tensor product quadrature on the reference square.
 * @ingroup FE_Quadrature
 */

#include "FE/Quadrature/QuadratureRule.h"

namespace svmp::FE::quadrature {

/** @addtogroup FE_Quadrature
 * @{
 */

/**
 * @brief Tensor product of two line rules on @f$[-1,1]^2@f$.
 *
 * Each factor must be a nonempty Line rule on @f$[-1,1]@f$ with weights
 * summing to 2 within roundoff.
 *
 * The y index varies fastest. Sample @f$i n_y + j@f$ has point
 * @f$(x_i,y_j,0)@f$ and weight @f$w_i^x w_j^y@f$. Both factors retain
 * their order, including duplicate nodes and signed or zero weights.
 * For reduced integration, pass the reduced targets and matching factors.
 *
 * @param px Minimum degree in x (0 to 255).
 * @param py Minimum degree in y (0 to 255).
 * @param x_rule Line rule with declared exactness @f$e_x \geq p_x@f$.
 * @param y_rule Line rule with declared exactness @f$e_y \geq p_y@f$.
 * @return Quad rule with measure 4 and total-degree exactness @f$\min(e_x,e_y)@f$.
 * @throws InvalidArgumentException If a target or factor is invalid, or
 *         @f$n_x n_y@f$ exceeds @f$128^2@f$ points.
 * @throws ConvergenceException If product weights are nonfinite or fail
 *         to reproduce measure 4 within roundoff.
 */
[[nodiscard]] QuadratureRule make_quadrilateral_rule(
    int px, int py, const QuadratureRule& x_rule, const QuadratureRule& y_rule);

/**
 * @brief Reuse one line rule in both directions of @f$[-1,1]^2@f$.
 * @details Equivalent to make_quadrilateral_rule(p, p, line_rule, line_rule),
 * with the same ordering, validation and exceptions.
 * @param p Minimum degree in each direction (0 to 255).
 * @param line_rule Line rule with 1 to 128 points and exactness at least @p p.
 * @return Quad rule with the exactness of @p line_rule and @f$n^2@f$ samples
 *         for @f$n@f$ line points.
 */
[[nodiscard]] QuadratureRule make_quadrilateral_rule(int p, const QuadratureRule& line_rule);

/** @} */

} // namespace svmp::FE::quadrature

#endif // SVMP_FE_QUADRILATERAL_QUADRATURE_H
