// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#ifndef SVMP_FE_TETRAHEDRON_QUADRATURE_H
#define SVMP_FE_TETRAHEDRON_QUADRATURE_H

/**
 * @file TetrahedronQuadrature.h
 * @brief Centroid and bounded Duffy quadrature on the unit right tetrahedron.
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
 * Every request uses all node triples in input order (@f$w@f$ varies fastest),
 * including repeated points and zero or negative weights. This also holds for
 * degrees 0 and 1. Use make_tetrahedron_centroid_rule() for the one-point rule.
 *
 * @param requested_exactness Minimum total polynomial degree @f$p@f$ (0 through 253).
 * @param u_rule First line rule, with exactness @f$e_u\ge p+2@f$.
 * @param v_rule Second line rule, with exactness @f$e_v\ge p+1@f$.
 * @param w_rule Third line rule, with exactness @f$e_w\ge p@f$.
 * @return A rule with reported degree @f$\min(e_u-2,e_v-1,e_w)@f$.
 *         The generator checks weight sums and trusts the declared input degrees.
 * @throws InvalidArgumentException If an input violates these requirements or
 *         the product exceeds @f$128^3@f$ points.
 * @throws ConvergenceException If a mapped weight is nonfinite or the weights
 *         do not sum to the tetrahedron volume @f$1/6@f$ within roundoff.
 * @see [Eibner and Melenk, Eqs. (3) and (4)](https://doi.org/10.1007/978-3-540-75199-1_62)
 */
[[nodiscard]] QuadratureRule make_tetrahedron_rule(
    int requested_exactness, const QuadratureRule& u_rule,
    const QuadratureRule& v_rule, const QuadratureRule& w_rule);

/**
 * @brief Reuse one line rule in all three Duffy directions.
 * @details Equivalent to make_tetrahedron_rule(requested_exactness, line_rule,
 * line_rule, line_rule); all its contracts apply. For validated @f$p@f$,
 * make_gauss_legendre_rule(p + 2) gives the smallest repeated Gauss factor:
 * @f$n=\lfloor p/2\rfloor+2@f$ points and tetrahedron degree @f$2n-3@f$.
 * @param requested_exactness Minimum total degree @f$p\in[0,253]@f$.
 * @param line_rule Line factor with @f$1\leq n\leq128@f$ and @f$e\geq p+2@f$.
 * @return Owning Tetra rule with @f$n^3@f$ samples and exactness @f$e-2@f$.
 */
[[nodiscard]] QuadratureRule make_tetrahedron_rule(
    int requested_exactness, const QuadratureRule& line_rule);

/** @} */

} // namespace svmp::FE::quadrature

#endif // SVMP_FE_TETRAHEDRON_QUADRATURE_H
