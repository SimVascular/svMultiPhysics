// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#ifndef SVMP_FE_TETRAHEDRON_QUADRATURE_H
#define SVMP_FE_TETRAHEDRON_QUADRATURE_H

/**
 * @file TetrahedronQuadrature.h
 * @brief Standard, centroid and Duffy quadrature on the unit right tetrahedron.
 * @ingroup FE_Quadrature
 */

#include "FE/Quadrature/QuadratureRule.h"

namespace svmp::FE::quadrature {

/** @addtogroup FE_Quadrature
 * @{
 */

/**
 * @brief Return the project bound on requested tetrahedron exactness.
 * @return 253, permitting a 128-point Gauss factor.
 */
[[nodiscard]] constexpr int max_tetrahedron_exactness() noexcept
{
    return 253;
}

/**
 * @brief Return the centroid rule on the unit tetrahedron.
 * @return A rule with point @f$(1/4,1/4,1/4)@f$ and weight @f$1/6@f$, exact for
 *         all polynomials of total degree at most one.
 */
[[nodiscard]] QuadratureRule make_tetrahedron_centroid_rule();

/**
 * @brief Generate a tetrahedron rule with the minimum requested polynomial exactness.
 *
 * Requests through degree 8 use make_symmetric_tetrahedron_rule(). Higher
 * degrees use a Duffy rule with Gauss-Legendre factors of minimum degrees
 * @f$p+2@f$, @f$p+1@f$ and @f$p@f$.
 *
 * @param requested_exactness Minimum total degree @f$p@f$ in [0, 253].
 * @return Tetra rule reporting its delivered exactness.
 * @throws InvalidArgumentException If the request is outside [0, 253].
 * @throws ConvergenceException If generation or weight validation fails.
 */
[[nodiscard]] QuadratureRule make_tetrahedron_rule(int requested_exactness);

/**
 * @brief Build a Duffy quadrature rule on the unit tetrahedron
 *        @f$x,y,z\ge0,\ x+y+z\le1@f$ from three line rules.
 *
 * Each input must be a nonempty @c CellFamily::Line rule with nodes in @f$[-1,1]@f$
 * and weights summing to 2 within roundoff. For each triple of nodes, apply
 * @f$t\mapsto(t+1)/2@f$ to get @f$(u,v,w)@f$ in the unit cube. If the
 * original weights are @f$a,b,c@f$, the mapped point and its weight are
 * @f[
 * (x,y,z)=\bigl(u,(1-u)v,(1-u)(1-v)w\bigr),\qquad
 * W=\frac{abc}{8}(1-u)^2(1-v).
 * @f]
 * The three interval scalings give @f$1/8@f$. The Jacobian @f$(1-u)^2(1-v)@f$
 * adds two polynomial degrees in @f$u@f$ and one in @f$v@f$.
 *
 * All node triples retain input order (@f$w@f$ varies fastest), including
 * repeated points and zero or negative weights.
 *
 * @param u_rule First line rule with declared exactness @f$e_u\ge 2@f$.
 * @param v_rule Second line rule with declared exactness @f$e_v\ge 1@f$.
 * @param w_rule Third line rule with declared exactness @f$e_w@f$.
 * @return A rule with reported degree @f$\min(e_u-2,e_v-1,e_w)@f$.
 *         The generator checks weight sums and trusts the declared input degrees.
 * @throws InvalidArgumentException If an input violates these requirements or
 *         the product exceeds @f$128^3@f$ points.
 * @throws ConvergenceException If a mapped weight is nonfinite or the weights
 *         do not sum to the tetrahedron volume @f$1/6@f$ within roundoff.
 * @see [Eibner and Melenk, Eqs. (3) and (4)](https://doi.org/10.1007/978-3-540-75199-1_62)
 */
[[nodiscard]] QuadratureRule make_tetrahedron_rule(
    const QuadratureRule& u_rule, const QuadratureRule& v_rule, const QuadratureRule& w_rule);

/** @} */

} // namespace svmp::FE::quadrature

#endif // SVMP_FE_TETRAHEDRON_QUADRATURE_H
