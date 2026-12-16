// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#ifndef SVMP_COMMON_MATH_EXACTSUM_H
#define SVMP_COMMON_MATH_EXACTSUM_H

#include <span>

namespace svmp::math {

/**
 * @brief Correctly rounded sum of floating-point terms.
 * @ingroup SVMP_Math
 *
 * @details Returns the double nearest the exact sum of @p terms, with ties
 * rounded to even. The result therefore does not depend on the order of the
 * terms: every permutation gives the same bits.
 *
 * Ordinary summation rounds after every addition, so its result depends on the
 * order of the terms and can lose every significant digit to cancellation:
 * @code
 * std::array<double, 3> terms{1e16, 1.0, -1e16};
 * double ordinary = (1e16 + 1.0) - 1e16;  // 0, since 1e16 + 1 rounds to 1e16
 * double exact = exact_sum(terms);        // 1
 * @endcode
 * Compensated (Neumaier) summation recovers that example but is not always
 * correctly rounded either: for the terms 1, 2^-53 and 2^-106 it returns 1,
 * while the correctly rounded sum is 1 + 2^-52.
 *
 * The algorithm keeps the running sum exactly, as a short list of
 * nonoverlapping partial sums built with error-free additions, and rounds once
 * at the end (J. R. Shewchuk, "Adaptive precision floating-point arithmetic and
 * fast robust geometric predicates", Discrete Comput. Geom. 18, 1997; the same
 * algorithm as Python's math.fsum). The partial sums are stored in @p terms, so
 * no memory is allocated. The cost grows with the number of partial sums, at
 * most quadratically in the number of terms; the function is meant for short
 * sums.
 *
 * Special values follow IEEE 754 addition. An exact zero sum is -0.0 only when
 * every term is -0.0. If a term is infinite or NaN, the result is the infinity
 * or NaN of ordinary summation. The result is not guaranteed if an intermediate
 * sum overflows, which requires terms whose magnitudes add up to about the
 * largest finite double: it is then the ordinary left-to-right sum, which may
 * depend on the order of the terms.
 *
 * @param terms Terms to add. Used as workspace: their values are overwritten.
 * @return The correctly rounded sum of the terms, or +0.0 if there are none.
 */
[[nodiscard]] double exact_sum(std::span<double> terms) noexcept;

} // namespace svmp::math

#endif // SVMP_COMMON_MATH_EXACTSUM_H
