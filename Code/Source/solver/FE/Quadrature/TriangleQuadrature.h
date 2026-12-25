// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#ifndef SVMP_FE_TRIANGLE_QUADRATURE_H
#define SVMP_FE_TRIANGLE_QUADRATURE_H

/**
 * @file TriangleQuadrature.h
 * @brief Standard, centroid and Duffy quadrature on the unit right triangle.
 * @ingroup FE_Quadrature
 */

#include "FE/Quadrature/QuadratureRule.h"

namespace svmp::FE::quadrature {

/** @addtogroup FE_Quadrature
 * @{
 */

/**
 * @brief Return the upper limit on requested triangle exactness.
 * @return 254, permitting a 128-point Gauss factor.
 */
[[nodiscard]] constexpr int max_triangle_exactness() noexcept
{
    return 254;
}

/**
 * @brief Return the degree-one centroid rule: point @f$(1/3,1/3,0)@f$, weight @f$1/2@f$.
 * @return Triangle rule for constant or linear integration.
 */
[[nodiscard]] QuadratureRule make_triangle_centroid_rule();

/**
 * @brief Generate a triangle rule with the minimum requested polynomial exactness.
 *
 * Requests through degree 19 use make_symmetric_triangle_rule(). Higher
 * degrees use a Duffy rule with Gauss-Legendre factors of minimum degrees
 * @f$p+1@f$ and @f$p@f$.
 *
 * @param requested_exactness Minimum total degree @f$p@f$ in [0, 254].
 * @return Triangle rule reporting its delivered exactness.
 * @throws InvalidArgumentException If the request is outside [0, 254].
 * @throws ConvergenceException If generation or weight validation fails.
 */
[[nodiscard]] QuadratureRule make_triangle_rule(int requested_exactness);

/**
 * @brief Transpose the product of two canonical line rules into a Duffy triangle rule.
 *
 * @details Duffy maps the unit square onto @f$x,y\geq0,\ x+y\leq1@f$ by
 * @f$(x,y)=(u,(1-u)v)@f$, collapsing the edge @f$u=1@f$ to vertex @f$(1,0)@f$.
 * For supplied points @f$\xi_i,\eta_j@f$ and weights @f$a_i,b_j@f$,
 * @f[
 * u_i=(\xi_i+1)/2,\quad v_j=(\eta_j+1)/2,\quad
 * \mathbf{x}_{ij}=(u_i,(1-u_i)v_j,0),\quad W_{ij}=a_i b_j(1-u_i)/4.
 * @f]
 * Weights include both interval scalings and the Jacobian @f$(1-\xi_i)/2@f$,
 * which stays positive at interior nodes even when @f$u_i@f$ rounds to one.
 * Including the Jacobian, @f$x^a y^b@f$ becomes @f$u^a(1-u)^{b+1}v^b@f$.
 * The map reduces the usable degree in @f$u@f$ by one.
 *
 * Both line rules retain their input order, with @f$v@f$ varying fastest.
 * Duplicate and collapsed nodes and signed or zero weights are preserved.
 *
 * Each rule requires @f$|\sum w-M|\leq\tau\max(M,\sum|w|)@f$, with @f$M=2@f$
 * for each line, @f$M=1/2@f$ for the triangle, and @f$\tau=256\epsilon@f$ for
 * binary64 machine epsilon @f$\epsilon@f$. Mapped points lie in the triangle up
 * to rounding; no clipping or weight rescaling is performed.
 *
 * @param u_rule Nonempty Line rule on @f$[-1,1]@f$ with declared exactness @f$e_u\geq 1@f$.
 * @param v_rule Nonempty Line rule on @f$[-1,1]@f$ with declared exactness @f$e_v@f$.
 * @return Triangle rule with exactness @f$\min(e_u-1,e_v)@f$ and @f$n_u n_v@f$ nodes.
 * @throws InvalidArgumentException If a factor is invalid or
 *         @f$n_u n_v@f$ exceeds @f$128^2@f$ points.
 * @throws ConvergenceException If the mapped weights do not reproduce measure
 *         @f$1/2@f$, for example after an overflowed product or when @p u_rule
 *         does not integrate linear functions exactly.
 */
[[nodiscard]] QuadratureRule make_triangle_rule(
    const QuadratureRule& u_rule, const QuadratureRule& v_rule);

/** @} */

} // namespace svmp::FE::quadrature

#endif // SVMP_FE_TRIANGLE_QUADRATURE_H
