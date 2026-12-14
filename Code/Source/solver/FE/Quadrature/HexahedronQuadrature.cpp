// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

/**
 * @file HexahedronQuadrature.cpp
 * @brief Tensor products of supplied line rules on the reference cube.
 * @ingroup FE_Quadrature
 */

#include "FE/Quadrature/HexahedronQuadrature.h"

#include "FE/Common/FEException.h"
#include "FE/Quadrature/DuffyQuadrature.h"
#include "FE/Quadrature/GaussQuadrature.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

namespace svmp::FE::quadrature {
namespace {

constexpr std::size_t kMaximumProductPoints = 128u * 128u * 128u;

} // namespace

QuadratureRule make_hexahedron_rule(int px, int py, int pz,
    const QuadratureRule& x_rule, const QuadratureRule& y_rule, const QuadratureRule& z_rule)
{
    svmp::throw_if<InvalidArgumentException>(
        std::min({px, py, pz}) < 0 || std::max({px, py, pz}) > max_gauss_legendre_exactness(),
        "Hexahedron generator: each requested degree must be in [0, 255]");

    const std::size_t nx = x_rule.num_points();
    const std::size_t ny = y_rule.num_points();
    const std::size_t nz = z_rule.num_points();
    svmp::throw_if<InvalidArgumentException>(nx == 0 || ny == 0 || nz == 0,
        "Hexahedron generator: empty input rule");
    svmp::throw_if<InvalidArgumentException>(nx > kMaximumProductPoints / ny / nz,
        "Hexahedron generator: product exceeds 2097152 samples");
    detail::validate_line_rule(x_rule, px, kMaximumProductPoints, "Hexahedron generator: x_rule");
    detail::validate_line_rule(y_rule, py, kMaximumProductPoints, "Hexahedron generator: y_rule");
    detail::validate_line_rule(z_rule, pz, kMaximumProductPoints, "Hexahedron generator: z_rule");

    std::vector<QuadPoint> points(nx * ny * nz);
    std::vector<double> weights(points.size());
    for (std::size_t i = 0; i < nx; ++i) {
        const double wx = x_rule.weight(i);
        for (std::size_t j = 0; j < ny; ++j) {
            const double wy = y_rule.weight(j);
            const double xy = wx * wy;
            // The third factor can bring an out-of-range partial product back into range.
            const bool rescale = !std::isfinite(xy) || detail::needs_scaled_product(xy, wx, wy);
            for (std::size_t k = 0; k < nz; ++k) {
                const std::size_t q = (i * ny + j) * nz + k;
                points[q] = QuadPoint{x_rule.point(i)[0], y_rule.point(j)[0], z_rule.point(k)[0]};
                const double wz = z_rule.weight(k);
                weights[q] = rescale ? detail::scaled_product({wx, wy, wz}, 0) : xy * wz;
            }
        }
    }

    svmp::throw_if<ConvergenceException>(!detail::reproduces_measure(weights, 8.0, kMaximumProductPoints),
        "Hexahedron generator: output weights do not reproduce measure 8");
    const int degree = std::min({
        x_rule.polynomial_exactness(), y_rule.polynomial_exactness(), z_rule.polynomial_exactness()});
    return QuadratureRule(svmp::CellFamily::Hex, degree, std::move(points), std::move(weights));
}

QuadratureRule make_hexahedron_rule(int p, const QuadratureRule& line_rule)
{
    return make_hexahedron_rule(p, p, p, line_rule, line_rule, line_rule);
}

} // namespace svmp::FE::quadrature
