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
 * @brief Generate a Gauss-Legendre product rule on @f$[-1,1]^3@f$.
 * @param requested_exactness Minimum total degree in [0, 255].
 * @return Hex rule with the same Gauss rule on all three axes, z varying fastest.
 *         The reported exactness is the degree delivered by the line rule.
 * @throws InvalidArgumentException If the request is outside [0, 255].
 * @throws ConvergenceException If generation or weight validation fails.
 */
[[nodiscard]] QuadratureRule make_hexahedron_rule(int requested_exactness);

/**
 * @brief Tensor product of three line rules on @f$[-1,1]^3@f$.
 *
 * Each factor must be a nonempty Line rule on @f$[-1,1]@f$ with weights
 * summing to 2 within roundoff.
 *
 * The z index varies fastest. Node @f$(i n_y+j)n_z+k@f$ has coordinates
 * @f$(x_i,y_j,z_k)@f$ and weight @f$w_i^x w_j^y w_k^z@f$. All factors
 * retain their order, including duplicate nodes and signed or zero weights.
 *
 * @param x_rule Line rule in x with declared exactness @f$e_x@f$.
 * @param y_rule Line rule in y with declared exactness @f$e_y@f$.
 * @param z_rule Line rule in z with declared exactness @f$e_z@f$.
 * @return Hex rule with measure 8 and total-degree exactness @f$\min(e_x,e_y,e_z)@f$.
 * @throws InvalidArgumentException If a factor is invalid or
 *         @f$n_x n_y n_z@f$ exceeds @f$128^3@f$ points.
 * @throws ConvergenceException If product weights are nonfinite or fail
 *         to reproduce measure 8 within roundoff.
 */
[[nodiscard]] QuadratureRule make_hexahedron_rule(
    const QuadratureRule& x_rule, const QuadratureRule& y_rule, const QuadratureRule& z_rule);

/** @} */

} // namespace svmp::FE::quadrature

#endif // SVMP_FE_HEXAHEDRON_QUADRATURE_H
