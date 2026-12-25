// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

/**
 * @file TriangleQuadrature.cpp
 * @brief Standard and Duffy quadrature on the unit triangle.
 * @ingroup FE_Quadrature
 */

#include "FE/Quadrature/TriangleQuadrature.h"

#include "FE/Common/FEException.h"
#include "FE/Quadrature/DuffyQuadrature.h"
#include "FE/Quadrature/GaussQuadrature.h"
#include "FE/Quadrature/SymmetricTriangleQuadrature.h"

#include <algorithm>
#include <cstddef>
#include <string>
#include <utility>
#include <vector>

namespace svmp::FE::quadrature {
namespace {

constexpr std::size_t kMaximumProductPoints = 128u * 128u;

} // namespace

QuadratureRule make_triangle_centroid_rule()
{
    return QuadratureRule(svmp::CellFamily::Triangle, 1, {{1.0 / 3.0, 1.0 / 3.0, 0.0}}, {0.5});
}

/** @cond INTERNAL */
QuadratureRule detail::make_gauss_triangle(int p, const QuadratureRule& v_rule)
{
    // The Jacobian adds one degree in u. An even request already covers it.
    if (v_rule.polynomial_exactness() > p) {
        return make_triangle_rule(v_rule, v_rule);
    }
    return make_triangle_rule(make_gauss_legendre_rule(p + 1), v_rule);
}

/** @endcond */

QuadratureRule make_triangle_rule(int requested_exactness)
{
    svmp::throw_if<InvalidArgumentException>(
        requested_exactness < 0 || requested_exactness > max_triangle_exactness(),
        "Triangle generator: requested_exactness must be in [0, 254]");
    if (requested_exactness <= max_symmetric_triangle_exactness()) {
        return make_symmetric_triangle_rule(requested_exactness);
    }
    return detail::make_gauss_triangle(requested_exactness, make_gauss_legendre_rule(requested_exactness));
}

QuadratureRule make_triangle_rule(const QuadratureRule& u_rule, const QuadratureRule& v_rule)
{
    const std::size_t n_u = u_rule.num_points();
    const std::size_t n_v = v_rule.num_points();
    svmp::check<InvalidArgumentException>(
        n_u != 0 && n_v != 0, "Triangle Duffy generator: empty input rule");
    // Bound the product and both validation sums before multiplication or allocation.
    svmp::check<InvalidArgumentException>(
        n_u <= kMaximumProductPoints / n_v,
        "Triangle Duffy generator: product exceeds " + std::to_string(kMaximumProductPoints) + " samples");
    detail::validate_line_rule(u_rule, /*required_exactness=*/1, kMaximumProductPoints,
        "Triangle Duffy generator: u_rule");
    detail::validate_line_rule(v_rule, /*required_exactness=*/0, kMaximumProductPoints,
        "Triangle Duffy generator: v_rule");

    // Checked interval nodes and the Duffy map establish containment up to rounding.
    std::vector<QuadPoint> points(n_u * n_v, QuadPoint::Zero());
    std::vector<double> weights(points.size());
    for (std::size_t i = 0; i < n_u; ++i) {
        const auto [u, remaining] = detail::to_unit_interval(u_rule.point(i)[0]);
        // Two interval factors of 1/2 and the Duffy Jacobian (1-u).
        const double u_weight = u_rule.weight(i);
        const double u_scale = remaining / 4.0;
        const double outer_weight = u_weight * u_scale;
        const bool scale_outer = detail::needs_scaled_product(outer_weight, u_weight, u_scale);
        for (std::size_t j = 0; j < n_v; ++j) {
            const std::size_t q = i * n_v + j;
            const double v = (v_rule.point(j)[0] + 1.0) / 2.0;
            points[q] = QuadPoint{u, remaining * v, 0.0};
            const double v_weight = v_rule.weight(j);
            weights[q] = scale_outer
                ? detail::scaled_product({u_weight, v_weight, remaining}, -2)
                : outer_weight * v_weight;
        }
    }
    // Given both factor measures, this checks the u_rule first moment and
    // rejects overflowed products.
    svmp::check<ConvergenceException>(detail::reproduces_measure(weights, 0.5, kMaximumProductPoints),
        "Triangle Duffy generator: output weights do not reproduce measure 1/2");

    // x^a y^b maps to u^a (1-u)^(b+1) v^b, so u_rule needs one degree more than it delivers.
    const int polynomial_exactness = std::min(u_rule.polynomial_exactness() - 1, v_rule.polynomial_exactness());
    return QuadratureRule(
        svmp::CellFamily::Triangle, polynomial_exactness, std::move(points), std::move(weights));
}

} // namespace svmp::FE::quadrature
