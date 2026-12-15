// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#ifndef SVMP_FE_SYMMETRIC_TETRAHEDRON_QUADRATURE_H
#define SVMP_FE_SYMMETRIC_TETRAHEDRON_QUADRATURE_H

/**
 * @file SymmetricTetrahedronQuadrature.h
 * @brief Tabulated symmetric quadrature on the unit tetrahedron.
 * @ingroup FE_Quadrature
 */

#include "FE/Quadrature/QuadratureRule.h"

namespace svmp::FE::quadrature {

/** @addtogroup FE_Quadrature
 * @{
 */

/**
 * @brief Return the highest tabulated symmetric tetrahedron degree.
 * @return 8.
 */
[[nodiscard]] constexpr int max_symmetric_tetrahedron_exactness() noexcept
{
    return 8;
}

/**
 * @brief Return a symmetric rule on @f$x,y,z\geq 0,\ x+y+z\leq 1@f$.
 *
 * Requests 0 and 1 return make_tetrahedron_centroid_rule(). Higher requests
 * deliver the requested degree. The point counts by delivered degree are
 *
 * | Degree | 1 | 2 | 3 | 4  | 5  | 6  | 7  | 8  |
 * |--------|---|---|---|----|----|----|----|----|
 * | Points | 1 | 4 | 5 | 11 | 15 | 24 | 31 | 45 |
 *
 * Each orbit contains the distinct permutations of the barycentric coordinates
 * @f$(1-x-y-z,x,y,z)@f$ in a fixed order, with equal weight per point.
 * Orbits are grouped by increasing size (1, 4, 6, 12). The resulting order
 * differs from the legacy TET4 and TET10 sample orders.
 *
 * Degree 5 includes face centers and degree 7 includes edge midpoints.
 * Degrees 3, 4 and 8 have a negative centroid weight. Degree 7 has four
 * negative weights. Weights sum to the volume @f$1/6@f$ within @f$10^{-15}@f$.
 *
 * @note Keast's Table 1 (p. 342) omits the minus sign on the degree-8 centroid
 * weight. The other weights already sum to more than @f$1/6@f$, so the
 * negative sign discussed on p. 343 is required to integrate constants.
 *
 * @param[in] requested_exactness Minimum total polynomial degree in [0, 8].
 * @return A Tetra rule whose QuadratureRule::polynomial_exactness() gives the delivered degree.
 * @throws InvalidArgumentException For requests outside [0, 8].
 * @see [Liu and Vinokur, Table 5, rows 1g–4g](https://ntrs.nasa.gov/api/citations/19970022203/downloads/19970022203.pdf#page=22)
 * @see [Keast, Moderate-degree tetrahedral quadrature formulas](https://doi.org/10.1016/0045-7825%2886%2990059-9)
 */
[[nodiscard]] QuadratureRule make_symmetric_tetrahedron_rule(int requested_exactness);

/** @} */

} // namespace svmp::FE::quadrature

#endif // SVMP_FE_SYMMETRIC_TETRAHEDRON_QUADRATURE_H
