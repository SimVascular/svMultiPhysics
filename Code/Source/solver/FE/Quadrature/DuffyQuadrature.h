// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#ifndef SVMP_FE_DUFFY_QUADRATURE_H
#define SVMP_FE_DUFFY_QUADRATURE_H

#include "FE/Quadrature/QuadratureRule.h"

#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <limits>
#include <span>
#include <utility>

// Internal helpers for Duffy and tensor product quadrature.
namespace svmp::FE::quadrature::detail {

/** @cond INTERNAL */

// Use the degree-p Gauss rule for v so a wedge can reuse its z rule.
QuadratureRule make_gauss_triangle(int p, const QuadratureRule& v_rule);

// Map line_node in [-1,1] to u = (1 + line_node) / 2 and 1 - u = (1 - line_node) / 2.
// Using the original node preserves the distance to the endpoint even when u rounds to 1.
inline std::pair<double, double> to_unit_interval(double line_node)
{
    return {(1.0 + line_node) / 2.0, (1.0 - line_node) / 2.0};
}

// Return true when the product of two nonzero factors underflows to zero or a subnormal.
// In that case, use scaled_product on the original factors to compute the final weight.
inline bool needs_scaled_product(double product, double left, double right)
{
    return (std::abs(product) < std::numeric_limits<double>::min()) &&
        (left != 0.0) && (right != 0.0);
}

// Return 2^exponent times the product of the finite weight and Jacobian factors.
double scaled_product(std::initializer_list<double> factors, int exponent);

// Check that the weights are finite and sum to measure within roundoff relative to
// max(measure, sum(abs(weights))). The power-of-two count bound maximum_points
// scales the signed and absolute sums to prevent overflow.
bool reproduces_measure(std::span<const double> weights, double measure, std::size_t maximum_points);

// Require a Line rule with nodes in [-1,1], declared degree at least required_exactness,
// and weights summing to 2 within tolerance. The caller has already bounded the count
// by maximum_points. InvalidArgumentException includes context to identify the factor.
void validate_line_rule(const QuadratureRule& rule, int required_exactness, std::size_t maximum_points,
    const char* context);

/** @endcond */

} // namespace svmp::FE::quadrature::detail

#endif // SVMP_FE_DUFFY_QUADRATURE_H
