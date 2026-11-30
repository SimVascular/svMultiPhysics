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

namespace svmp::FE::quadrature::detail {

/** @cond INTERNAL */

// Return 1 - u for u = (1 + line_node) / 2, where line_node is in [-1,1].
// Using the original node preserves the distance to the endpoint even when u rounds to 1.
inline double unit_interval_complement(double line_node)
{
    return (1.0 - line_node) / 2.0;
}

// Return true when two nonzero factors produce a zero or subnormal product.
// In that case, use scaled_product on the original factors to compute the final weight.
inline bool needs_scaled_product(double product, double left, double right)
{
    return (std::abs(product) < std::numeric_limits<double>::min()) &&
        (left != 0.0) && (right != 0.0);
}

// Return 2^exponent times the product of the finite weight and Jacobian factors.
double scaled_product(std::initializer_list<double> factors, int exponent);

// maximum_points is the provider's power-of-two cap, checked before validating any rule.
bool reproduces_measure(std::span<const double> weights, double measure, std::size_t maximum_points);
void validate_line_rule(const QuadratureRule& rule, int required_exactness, std::size_t maximum_points,
    const char* context);

/** @endcond */

} // namespace svmp::FE::quadrature::detail

#endif // SVMP_FE_DUFFY_QUADRATURE_H
