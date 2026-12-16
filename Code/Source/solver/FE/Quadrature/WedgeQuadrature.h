// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#ifndef SVMP_FE_WEDGE_QUADRATURE_H
#define SVMP_FE_WEDGE_QUADRATURE_H

/**
 * @file WedgeQuadrature.h
 * @brief Product quadrature on the unit triangle times @f$[-1,1]@f$.
 * @ingroup FE_Quadrature
 */

#include "FE/Quadrature/QuadratureRule.h"

namespace svmp::FE::quadrature {

/** @addtogroup FE_Quadrature
 * @{
 */

/**
 * @brief Tensor product of a triangle rule and a line rule on the reference wedge.
 *
 * Triangle node @f$(x_i,y_i)@f$ and line node @f$z_j@f$ produce the wedge
 * node @f$(x_i,y_i,z_j)@f$ with weight @f$w_i^t w_j^z@f$.
 * The z index varies fastest. Both factors retain their supplied order,
 * including duplicate nodes and signed or zero weights. The solver's WDG
 * order requires a separate permutation.
 *
 * Hybrid Lobatto uses Lobatto nodes only along z. For reduced integration,
 * supply the reduced degree targets and matching factors.
 *
 * @param pt Target total degree in x and y (0 to 254).
 * @param pz Target degree in z (0 to 255).
 * @param triangle_rule Nonempty Triangle rule of measure 1/2 and exactness
 *        @f$e_t\geq p_t@f$. Nodes must satisfy @f$x,y\geq 0@f$ and
 *        @f$x+y\leq 1@f$ within roundoff.
 * @param line_rule Nonempty Line rule on @f$[-1,1]@f$ with measure 2 and
 *        declared exactness @f$e_z\geq p_z@f$.
 * @return Owning Wedge rule with measure 1 and exactness @f$\min(e_t,e_z)@f$.
 * @throws InvalidArgumentException If a target or factor is invalid, or
 *         @f$n_t n_z@f$ exceeds 2097152 points.
 * @throws ConvergenceException If product weights are nonfinite or fail to
 *         reproduce the wedge measure within roundoff.
 */
[[nodiscard]] QuadratureRule make_wedge_rule(
    int pt, int pz, const QuadratureRule& triangle_rule, const QuadratureRule& line_rule);

/**
 * @brief Request the same degree from both wedge factors.
 * @details Equivalent to make_wedge_rule(p, p, triangle_rule, line_rule),
 * with the same ordering, validation and exceptions.
 * @param p Target total degree in [0, 254] after any reduction.
 * @param triangle_rule Rule on the unit right triangle.
 * @param line_rule Rule on @f$[-1,1]@f$.
 * @return Owning Wedge rule with the smaller declared factor degree.
 */
[[nodiscard]] QuadratureRule make_wedge_rule(
    int p, const QuadratureRule& triangle_rule, const QuadratureRule& line_rule);

/** @} */

} // namespace svmp::FE::quadrature

#endif // SVMP_FE_WEDGE_QUADRATURE_H
