// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

/**
 * @file TensorProductQuadrature.cpp
 * @brief Tensor products of line rules on the reference square and cube.
 * @ingroup FE_Quadrature
 */

#include "FE/Quadrature/HexahedronQuadrature.h"
#include "FE/Quadrature/QuadrilateralQuadrature.h"

#include "FE/Common/FEException.h"
#include "FE/Quadrature/DuffyQuadrature.h"
#include "FE/Quadrature/GaussQuadrature.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

namespace svmp::FE::quadrature {
namespace {

struct LineFactor {
    int target;
    const QuadratureRule& rule;
    const char* context;
};

/// Compose two or three line rules in axis order, varying the last index fastest.
template <std::size_t Dim>
QuadratureRule make_tensor_product_rule(const std::array<LineFactor, Dim>& factors)
{
    static_assert(Dim == 2 || Dim == 3);
    constexpr bool square = Dim == 2;
    constexpr auto family = square ? svmp::CellFamily::Quad : svmp::CellFamily::Hex;
    constexpr double measure = square ? 4.0 : 8.0;
    constexpr std::size_t max_points = square ? 128u * 128u : 128u * 128u * 128u;

    const auto invalid_target = [](const LineFactor& factor) {
        return factor.target < 0 || factor.target > max_gauss_legendre_exactness();
    };
    svmp::throw_if<InvalidArgumentException>(std::any_of(factors.begin(), factors.end(), invalid_target),
        square ? "Quadrilateral generator: each requested degree must be in [0, 255]"
               : "Hexahedron generator: each requested degree must be in [0, 255]");

    const auto& x_rule = factors[0].rule;
    const auto& y_rule = factors[1].rule;
    const std::size_t nx = x_rule.num_points();
    const std::size_t ny = y_rule.num_points();
    const std::size_t nz = square ? 1 : factors[2].rule.num_points();
    svmp::throw_if<InvalidArgumentException>(nx == 0 || ny == 0 || nz == 0,
        square ? "Quadrilateral generator: empty input rule" : "Hexahedron generator: empty input rule");
    svmp::throw_if<InvalidArgumentException>(nx > max_points / ny / nz,
        square ? "Quadrilateral generator: product exceeds 16384 samples"
               : "Hexahedron generator: product exceeds 2097152 samples");

    int exactness = x_rule.polynomial_exactness();
    for (const auto& factor : factors) {
        detail::validate_line_rule(factor.rule, factor.target, max_points, factor.context);
        exactness = std::min(exactness, factor.rule.polynomial_exactness());
    }

    std::vector<QuadPoint> points(nx * ny * nz);
    std::vector<double> weights(points.size());
    for (std::size_t i = 0; i < nx; ++i) {
        const double x = x_rule.point(i)[0];
        const double wx = x_rule.weight(i);
        for (std::size_t j = 0; j < ny; ++j) {
            const double y = y_rule.point(j)[0];
            const double wy = y_rule.weight(j);
            const double xy = wx * wy;
            const std::size_t offset = (i * ny + j) * nz;
            if constexpr (square) {
                points[offset] = QuadPoint{x, y, 0.0};
                weights[offset] = xy;
            } else {
                const auto& z_rule = factors[2].rule;
                // The third weight can bring an overflowed or underflowed product back into range.
                const bool rescale = !std::isfinite(xy) || detail::needs_scaled_product(xy, wx, wy);
                for (std::size_t k = 0; k < nz; ++k) {
                    const double wz = z_rule.weight(k);
                    points[offset + k] = QuadPoint{x, y, z_rule.point(k)[0]};
                    weights[offset + k] = rescale ? detail::scaled_product({wx, wy, wz}, 0) : xy * wz;
                }
            }
        }
    }

    svmp::throw_if<ConvergenceException>(!detail::reproduces_measure(weights, measure, max_points),
        square ? "Quadrilateral generator: output weights do not reproduce measure 4"
               : "Hexahedron generator: output weights do not reproduce measure 8");
    return QuadratureRule(family, exactness, std::move(points), std::move(weights));
}

} // namespace

QuadratureRule make_quadrilateral_rule(
    int px, int py, const QuadratureRule& x_rule, const QuadratureRule& y_rule)
{
    return make_tensor_product_rule(std::array{
        LineFactor{px, x_rule, "Quadrilateral generator: x_rule"},
        LineFactor{py, y_rule, "Quadrilateral generator: y_rule"}});
}

QuadratureRule make_quadrilateral_rule(int p, const QuadratureRule& line_rule)
{
    return make_quadrilateral_rule(p, p, line_rule, line_rule);
}

QuadratureRule make_hexahedron_rule(int px, int py, int pz,
    const QuadratureRule& x_rule, const QuadratureRule& y_rule, const QuadratureRule& z_rule)
{
    return make_tensor_product_rule(std::array{
        LineFactor{px, x_rule, "Hexahedron generator: x_rule"},
        LineFactor{py, y_rule, "Hexahedron generator: y_rule"},
        LineFactor{pz, z_rule, "Hexahedron generator: z_rule"}});
}

QuadratureRule make_hexahedron_rule(int p, const QuadratureRule& line_rule)
{
    return make_hexahedron_rule(p, p, p, line_rule, line_rule, line_rule);
}

} // namespace svmp::FE::quadrature
