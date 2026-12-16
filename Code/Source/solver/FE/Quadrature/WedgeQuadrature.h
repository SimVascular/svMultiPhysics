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
 * @brief Generate a product rule on the unit triangle times @f$[-1,1]@f$.
 *
 * Requests through degree 19 use a symmetric triangle rule. Higher degrees
 * use a Duffy triangle rule. The z direction uses Gauss-Legendre in both
 * cases and varies fastest. Degree 2 gives the six-node WDG rule before
 * the solver permutation.
 *
 * @param requested_exactness Minimum total degree in [0, 254].
 * @return Wedge rule with the smaller of the two delivered factor degrees.
 * @throws InvalidArgumentException If the request is outside [0, 254].
 * @throws ConvergenceException If generation or weight validation fails.
 */
[[nodiscard]] QuadratureRule make_wedge_rule(int requested_exactness);

/**
 * @brief Tensor product of a triangle rule and a line rule on the reference wedge.
 *
 * Triangle node @f$(x_i,y_i)@f$ and line node @f$z_j@f$ produce the wedge
 * node @f$(x_i,y_i,z_j)@f$ with weight @f$w_i^t w_j^z@f$.
 * The z index varies fastest. Both factors retain their supplied order,
 * including duplicate nodes and signed or zero weights. The solver's WDG
 * order requires a separate permutation.
 *
 * For hybrid Lobatto integration, supply a Lobatto rule only along z.
 *
 * @param triangle_rule Nonempty Triangle rule of measure 1/2 and declared
 *        exactness @f$e_t@f$. Nodes must satisfy @f$x,y\geq 0@f$ and
 *        @f$x+y\leq 1@f$ within roundoff.
 * @param line_rule Nonempty Line rule on @f$[-1,1]@f$ with measure 2 and
 *        declared exactness @f$e_z@f$.
 * @return Wedge rule with measure 1 and exactness @f$\min(e_t,e_z)@f$.
 * @throws InvalidArgumentException If a factor is invalid or
 *         @f$n_t n_z@f$ exceeds @f$128^3@f$ points.
 * @throws ConvergenceException If product weights are nonfinite or fail to
 *         reproduce the wedge measure within roundoff.
 */
[[nodiscard]] QuadratureRule make_wedge_rule(
    const QuadratureRule& triangle_rule, const QuadratureRule& line_rule);

/** @} */

} // namespace svmp::FE::quadrature

#endif // SVMP_FE_WEDGE_QUADRATURE_H
