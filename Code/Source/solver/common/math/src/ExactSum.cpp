// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#include "math/ExactSum.h"

#include <cmath>
#include <cstddef>
#include <utility>

namespace svmp::math {

double exact_sum(std::span<double> terms) noexcept {
    if (terms.empty()) {
        return 0.0;
    }

    // terms[0, count) holds the partial sums: they do not overlap, increase in
    // magnitude, and add up exactly to the terms added so far. Adding term k
    // leaves at most count + 1 <= k + 1 partial sums, so they never overwrite a
    // term that has not been added yet.
    double ordinary = -0.0;
    std::size_t count = 0;
    for (std::size_t k = 0; k < terms.size(); ++k) {
        double x = terms[k];
        ordinary += x;
        std::size_t kept = 0;
        for (std::size_t p = 0; p < count; ++p) {
            double y = terms[p];
            if (std::abs(x) < std::abs(y)) {
                std::swap(x, y);
            }
            // Since |x| >= |y|, hi + lo == x + y exactly (Fast2Sum).
            const double hi = x + y;
            const double lo = y - (hi - x);
            if (lo != 0.0) {
                terms[kept++] = lo;
            }
            x = hi;
        }
        count = kept;
        if (x != 0.0) {
            terms[count++] = x;
        }
    }

    // An infinite or NaN term, or overflow: the ordinary sum has the IEEE result.
    if (!std::isfinite(ordinary)) {
        return ordinary;
    }

    // The exact sum is zero. IEEE addition gives -0.0 only when every term is
    // -0.0, and the ordinary sum is then -0.0 too.
    if (count == 0) {
        return ordinary == 0.0 ? ordinary : 0.0;
    }

    // Add the partial sums from the largest down, until an addition rounds.
    std::size_t p = count - 1;
    double sum = terms[p];
    double lo = 0.0;
    while (p > 0) {
        const double x = sum;
        const double y = terms[--p];
        sum = x + y;
        lo = y - (sum - x);
        if (lo != 0.0) {
            break;
        }
    }

    // If that addition was a tie, it rounded to even. The smaller partial sums
    // left over decide the tie: when they have the sign of the rounding error
    // lo, the exact sum lies past the midpoint, so round the other way.
    if (p > 0 && ((lo < 0.0 && terms[p - 1] < 0.0) || (lo > 0.0 && terms[p - 1] > 0.0))) {
        const double y = 2.0 * lo;
        const double x = sum + y;
        if (y == x - sum) {
            sum = x;
        }
    }

    // An intermediate partial sum overflowed.
    return std::isfinite(sum) ? sum : ordinary;
}

} // namespace svmp::math
