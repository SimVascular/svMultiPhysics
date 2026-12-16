// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

/**
 * @file test_ExactSum.cpp
 * @brief Tests for svmp::math::exact_sum(), the correctly rounded sum.
 *
 * Every expected value is known exactly: the terms cancel to a known double,
 * or a known part of the sum decides the rounding. Results are compared bit
 * for bit, so the sign of zero counts, and each case is checked in every order
 * of its terms (or in a random order), since the sum must not depend on it.
 */

#include <gtest/gtest.h>

#include "math/ExactSum.h"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <random>
#include <vector>

using svmp::math::exact_sum;

namespace {

std::uint64_t bits(double x) {
    return std::bit_cast<std::uint64_t>(x);
}

// Checks exact_sum() for every order of the terms.
void expect_sum_in_every_order(std::vector<double> terms, double expected) {
    std::sort(terms.begin(), terms.end());
    do {
        std::vector<double> workspace = terms;
        const double sum = exact_sum(workspace);
        EXPECT_EQ(bits(sum), bits(expected)) << std::hexfloat << "sum " << sum << ", expected " << expected;
    } while (std::next_permutation(terms.begin(), terms.end()));
}

} // namespace

TEST(ExactSum, RecoversTermsLostToCancellation) {
    // Ordinary summation gives 0 or 1 depending on the order.
    expect_sum_in_every_order({1e16, -1e16, 1.0}, 1.0);
    // The exact sum is zero, but (1 + 1e16) - 1e16 - 1 == -1.
    expect_sum_in_every_order({1.0, 1e16, -1e16, -1.0}, 0.0);
}

TEST(ExactSum, RoundsSumsThatNeedMoreThanTwoDoubles) {
    // 1 + 2^-53 is halfway between 1 and 1 + 2^-52, and 2^-106 breaks the tie.
    // The exact sum needs 107 significant bits, more than two doubles hold.
    expect_sum_in_every_order({1.0, std::ldexp(1.0, -53), std::ldexp(1.0, -106)}, 1.0 + std::ldexp(1.0, -52));
}

TEST(ExactSum, RoundsTiesToEvenAndLetsSmallerTermsBreakThem) {
    const double half_ulp_of_one = std::ldexp(1.0, -53);
    expect_sum_in_every_order({1.0, half_ulp_of_one}, 1.0);
    expect_sum_in_every_order({1.0 + 2 * half_ulp_of_one, half_ulp_of_one}, 1.0 + 4 * half_ulp_of_one);
    // 1e16 + 1 is halfway between 1e16 and 1e16 + 2.
    expect_sum_in_every_order({1e16, 1.0, 1e-16}, 1e16 + 2.0);
    expect_sum_in_every_order({1e16, 1.0, -1e-16}, 1e16);
}

TEST(ExactSum, MatchesConstructedSumsInRandomOrder) {
    // Each sum is t + ulp(t)/2 + s ulp(t)/2^30 plus pairs of terms that cancel,
    // so its correctly rounded value is t (s = -1), the even neighbor (s = 0)
    // or the next double after t (s = +1).
    std::mt19937_64 generator(842);
    std::uniform_int_distribution<std::uint64_t> mantissa(0, (std::uint64_t{1} << 52) - 1);
    std::uniform_int_distribution<int> exponent(-40, 40);
    std::uniform_int_distribution<int> side(-1, 1);
    std::uniform_int_distribution<int> pairs(0, 3);
    std::uniform_int_distribution<int> pair_scale(-60, 60);
    std::bernoulli_distribution negative;
    const auto random_double = [&](int scale) {
        return std::ldexp(1.0 + std::ldexp(static_cast<double>(mantissa(generator)), -52), scale);
    };

    for (int trial = 0; trial < 20000; ++trial) {
        const int e = exponent(generator);
        const double t = random_double(e);
        const double next = std::nextafter(t, std::numeric_limits<double>::infinity());
        const double ulp = next - t;
        const int s = side(generator);

        std::vector<double> terms{t, ulp / 2};
        if (s != 0) {
            terms.push_back(s * std::ldexp(ulp, -30));
        }
        for (int i = pairs(generator); i > 0; --i) {
            const double a = (negative(generator) ? -1.0 : 1.0) * random_double(e + pair_scale(generator));
            terms.push_back(a);
            terms.push_back(-a);
        }
        std::shuffle(terms.begin(), terms.end(), generator);

        const bool t_is_even = (bits(t) & 1) == 0;
        const double expected = s < 0 ? t : s > 0 ? next : (t_is_even ? t : next);
        const double sum = exact_sum(terms);
        ASSERT_EQ(bits(sum), bits(expected)) << "trial " << trial << std::hexfloat << ": t " << t << ", s " << s;
    }
}

TEST(ExactSum, FollowsIeeeAdditionForZerosAndSpecialValues) {
    const double inf = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();

    std::vector<double> none;
    EXPECT_EQ(bits(exact_sum(none)), bits(0.0));
    expect_sum_in_every_order({-0.0}, -0.0);
    expect_sum_in_every_order({-0.0, -0.0, -0.0}, -0.0);
    std::vector<double> mixed_zeros{-0.0, 0.0};
    EXPECT_EQ(bits(exact_sum(mixed_zeros)), bits(0.0));
    mixed_zeros = {0.0, -0.0};
    EXPECT_EQ(bits(exact_sum(mixed_zeros)), bits(0.0));
    expect_sum_in_every_order({1.0, -1.0}, 0.0);

    expect_sum_in_every_order({inf, 1.0}, inf);
    expect_sum_in_every_order({1.0, -inf, 2.0}, -inf);
    std::vector<double> opposite_infinities{inf, 1.0, -inf};
    EXPECT_TRUE(std::isnan(exact_sum(opposite_infinities)));
    std::vector<double> with_nan{1.0, nan, 2.0};
    EXPECT_TRUE(std::isnan(exact_sum(with_nan)));
}
