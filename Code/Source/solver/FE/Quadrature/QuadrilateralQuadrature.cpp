// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

/**
 * @file QuadrilateralQuadrature.cpp
 * @brief Compose supplied line rules on the reference square.
 * @ingroup FE_Quadrature
 */

#include "FE/Quadrature/QuadrilateralQuadrature.h"

#include "FE/Common/FEException.h"
#include "FE/Quadrature/DuffyQuadrature.h"
#include "FE/Quadrature/GaussQuadrature.h"

#include <algorithm>
#include <cstddef>
#include <utility>
#include <vector>

namespace svmp::FE::quadrature {
namespace {

constexpr std::size_t kMaximumProductPoints = 128u * 128u;

} // namespace

QuadratureRule make_quadrilateral_rule(
    int px, int py, const QuadratureRule& x_rule, const QuadratureRule& y_rule)
{
    svmp::throw_if<InvalidArgumentException>(
        std::min(px, py) < 0 || std::max(px, py) > max_gauss_legendre_exactness(),
        "Quadrilateral generator: each requested degree must be in [0, 255]");

    const std::size_t nx = x_rule.num_points();
    const std::size_t ny = y_rule.num_points();
    svmp::throw_if<InvalidArgumentException>(nx == 0 || ny == 0,
        "Quadrilateral generator: empty input rule");
    svmp::throw_if<InvalidArgumentException>(nx > kMaximumProductPoints / ny,
        "Quadrilateral generator: product exceeds 16384 samples");
    detail::validate_line_rule(x_rule, px, kMaximumProductPoints, "Quadrilateral generator: x_rule");
    detail::validate_line_rule(y_rule, py, kMaximumProductPoints, "Quadrilateral generator: y_rule");

    std::vector<QuadPoint> points(nx * ny);
    std::vector<double> weights(points.size());
    for (std::size_t i = 0; i < nx; ++i) {
        for (std::size_t j = 0; j < ny; ++j) {
            const std::size_t q = i * ny + j;
            points[q] = QuadPoint{x_rule.point(i)[0], y_rule.point(j)[0], 0.0};
            weights[q] = x_rule.weight(i) * y_rule.weight(j);
        }
    }

    svmp::throw_if<ConvergenceException>(!detail::reproduces_measure(weights, 4.0, kMaximumProductPoints),
        "Quadrilateral generator: output weights do not reproduce measure 4");
    const int exactness = std::min(x_rule.polynomial_exactness(), y_rule.polynomial_exactness());
    return QuadratureRule(svmp::CellFamily::Quad, exactness, std::move(points), std::move(weights));
}

QuadratureRule make_quadrilateral_rule(int p, const QuadratureRule& line_rule)
{
    return make_quadrilateral_rule(p, p, line_rule, line_rule);
}

} // namespace svmp::FE::quadrature
