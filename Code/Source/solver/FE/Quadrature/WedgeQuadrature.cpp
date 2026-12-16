// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

/**
 * @file WedgeQuadrature.cpp
 * @brief Generate or compose triangle and line rules on the reference wedge.
 * @ingroup FE_Quadrature
 */

#include "FE/Quadrature/WedgeQuadrature.h"

#include "FE/Common/FEException.h"
#include "FE/Quadrature/DuffyQuadrature.h"
#include "FE/Quadrature/GaussQuadrature.h"
#include "FE/Quadrature/SymmetricTriangleQuadrature.h"
#include "FE/Quadrature/TriangleQuadrature.h"

#include <algorithm>
#include <cstddef>
#include <limits>
#include <utility>
#include <vector>

namespace svmp::FE::quadrature {
namespace {

constexpr std::size_t kMaximumProductPoints = 128u * 128u * 128u;

void validate_triangle_rule(const QuadratureRule& triangle_rule)
{
    svmp::throw_if<InvalidArgumentException>(triangle_rule.cell_family() != svmp::CellFamily::Triangle,
        "Wedge generator: triangle_rule must have Triangle family");

    // A Duffy point on the sloping edge can round to x + y slightly above one.
    const auto outside = [](const QuadPoint& point) {
        constexpr double tolerance = 8.0 * std::numeric_limits<double>::epsilon();
        const double x = point[0], y = point[1];
        return x < 0.0 || x > 1.0 || y < 0.0 || y > 1.0 || x + y > 1.0 + tolerance;
    };
    const auto points = triangle_rule.points();
    svmp::throw_if<InvalidArgumentException>(std::any_of(points.begin(), points.end(), outside),
        "Wedge generator: triangle_rule contains a point outside the unit triangle");
    svmp::throw_if<InvalidArgumentException>(
        !detail::reproduces_measure(triangle_rule.weights(), 0.5, kMaximumProductPoints),
        "Wedge generator: triangle_rule weights do not reproduce measure 1/2");
}

} // namespace

QuadratureRule make_wedge_rule(int requested_exactness)
{
    svmp::throw_if<InvalidArgumentException>(
        requested_exactness < 0 || requested_exactness > max_triangle_exactness(),
        "Wedge generator: requested_exactness must be in [0, 254]");

    const auto line = make_gauss_legendre_rule(requested_exactness);
    if (requested_exactness <= max_symmetric_triangle_exactness()) {
        return make_wedge_rule(make_symmetric_triangle_rule(requested_exactness), line);
    }

    // The Duffy Jacobian adds one degree in u. Reuse the z rule if it covers that degree.
    const auto triangle = line.polynomial_exactness() > requested_exactness
        ? make_triangle_rule(requested_exactness, line)
        : make_triangle_rule(requested_exactness, make_gauss_legendre_rule(requested_exactness + 1), line);
    return make_wedge_rule(triangle, line);
}

QuadratureRule make_wedge_rule(const QuadratureRule& triangle_rule, const QuadratureRule& line_rule)
{
    const std::size_t nt = triangle_rule.num_points();
    const std::size_t nz = line_rule.num_points();
    svmp::throw_if<InvalidArgumentException>(nt == 0 || nz == 0, "Wedge generator: empty input rule");
    svmp::throw_if<InvalidArgumentException>(nt > kMaximumProductPoints / nz,
        "Wedge generator: product exceeds 2097152 samples");
    validate_triangle_rule(triangle_rule);
    detail::validate_line_rule(line_rule, /*required_exactness=*/0, kMaximumProductPoints,
        "Wedge generator: line_rule");

    std::vector<QuadPoint> points(nt * nz);
    std::vector<double> weights(points.size());
    for (std::size_t i = 0; i < nt; ++i) {
        const auto& xy = triangle_rule.point(i);
        for (std::size_t j = 0; j < nz; ++j) {
            const std::size_t q = i * nz + j;
            points[q] = QuadPoint{xy[0], xy[1], line_rule.point(j)[0]};
            weights[q] = triangle_rule.weight(i) * line_rule.weight(j);
        }
    }

    svmp::throw_if<ConvergenceException>(!detail::reproduces_measure(weights, 1.0, kMaximumProductPoints),
        "Wedge generator: output weights do not reproduce measure 1");
    const int degree = std::min(triangle_rule.polynomial_exactness(), line_rule.polynomial_exactness());
    return QuadratureRule(svmp::CellFamily::Wedge, degree, std::move(points), std::move(weights));
}

} // namespace svmp::FE::quadrature
