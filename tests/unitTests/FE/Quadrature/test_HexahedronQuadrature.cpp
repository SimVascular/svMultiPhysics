// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

/**
 * @file test_HexahedronQuadrature.cpp
 * @brief Tensor product, moment and solver compatibility tests for the reference cube.
 */

#include <gtest/gtest.h>

#include "FE/Common/FEException.h"
#include "FE/Quadrature/GaussLobattoQuadrature.h"
#include "FE/Quadrature/GaussQuadrature.h"
#include "FE/Quadrature/HexahedronQuadrature.h"
#include "QuadratureTestHelpers.h"
#include "ReferenceMonomialIntegrals.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <utility>
#include <vector>

namespace {

using namespace svmp::FE::quadrature;
using namespace svmp::FE::quadrature::test;
using svmp::CellFamily;
using svmp::FE::ConvergenceException;
using svmp::FE::InvalidArgumentException;

long double moment(const QuadratureRule& rule, int a, int b, int c)
{
    CompensatedSum sum;
    for (std::size_t q = 0; q < rule.num_points(); ++q) {
        const auto& p = rule.point(q);
        const long double w = rule.weight(q);
        sum.add(w * std::pow(p[0], a) * std::pow(p[1], b) * std::pow(p[2], c));
    }
    return sum.value();
}

void expect_moment(const QuadratureRule& rule, int a, int b, int c)
{
    const long double expected = line_monomial_integral(a) * line_monomial_integral(b)
        * line_monomial_integral(c);
    const long double tolerance = 2e-12L * (expected == 0.0L ? 8.0L : expected);
    EXPECT_LE(std::abs(moment(rule, a, b, c) - expected), tolerance)
        << "powers " << a << ',' << b << ',' << c;
}

void expect_directional_exactness(const QuadratureRule& rule, int ex, int ey, int ez)
{
    for (int a = 0; a <= ex; ++a) {
        for (int b = 0; b <= ey; ++b) {
            for (int c = 0; c <= ez; ++c) {
                expect_moment(rule, a, b, c);
            }
        }
    }
    // The next even power in each direction lies beyond the supplied Gauss rule.
    EXPECT_GT(std::abs(moment(rule, ex + 1, 0, 0) - 4 * line_monomial_integral(ex + 1)), 1e-8L);
    EXPECT_GT(std::abs(moment(rule, 0, ey + 1, 0) - 4 * line_monomial_integral(ey + 1)), 1e-8L);
    EXPECT_GT(std::abs(moment(rule, 0, 0, ez + 1) - 4 * line_monomial_integral(ez + 1)), 1e-8L);
}

void expect_product(const QuadratureRule& rule, const QuadratureRule& x,
    const QuadratureRule& y, const QuadratureRule& z)
{
    EXPECT_EQ(rule.cell_family(), CellFamily::Hex);
    EXPECT_EQ(rule.dimension(), 3u);
    EXPECT_EQ(rule.reference_cell_measure(), 8.0);
    ASSERT_EQ(rule.num_points(), x.num_points() * y.num_points() * z.num_points());
    for (std::size_t q = 0; q < rule.num_points(); ++q) {
        const auto i = q / z.num_points() / y.num_points();
        const auto j = (q / z.num_points()) % y.num_points();
        const auto k = q % z.num_points();
        const QuadPoint expected{x.point(i)[0], y.point(j)[0], z.point(k)[0]};
        ASSERT_EQ(rule.point(q), expected) << "sample " << q;
        ASSERT_EQ(rule.weight(q), x.weight(i) * y.weight(j) * z.weight(k)) << "sample " << q;
    }
}

QuadratureRule cancelling_line(double magnitude)
{
    return QuadratureRule(CellFamily::Line, 1, std::vector<QuadPoint>(4, QuadPoint::Zero()),
        {magnitude, 2.0, -magnitude, -0.0});
}

QuadratureRule reversed(const QuadratureRule& rule)
{
    return QuadratureRule(rule.cell_family(), rule.polynomial_exactness(),
        {rule.points().rbegin(), rule.points().rend()}, {rule.weights().rbegin(), rule.weights().rend()});
}

/// @test A degree zero request must preserve the supplied rule's full degree and sample order.
TEST(HexahedronImplementation, ReusesOneFactorForAllDirections)
{
    const auto line = make_gauss_legendre_rule(4);
    const auto rule = make_hexahedron_rule(4, line);
    expect_same_ordered_rule(rule, make_hexahedron_rule(4, 4, 4, line, line, line));
    expect_same_ordered_rule(rule, make_hexahedron_rule(0, line));
    expect_product(rule, line, line, line);
    EXPECT_EQ(rule.polynomial_exactness(), 5);
}

/// @test Use distinct factors to check that z varies fastest and only y includes endpoints.
TEST(HexahedronImplementation, KeepsDistinctFactorsInOrderWithZFastest)
{
    const auto x = make_gauss_legendre_rule(3);
    const auto y = make_gauss_lobatto_rule(5);
    const auto z = make_gauss_legendre_rule(7);
    const auto rule = make_hexahedron_rule(3, 5, 7, x, y, z);
    ASSERT_EQ(rule.num_points(), 32u);
    EXPECT_EQ(rule.polynomial_exactness(), 3);
    expect_product(rule, x, y, z);
    for (std::size_t q = 0; q < rule.num_points(); ++q) {
        EXPECT_LT(std::abs(rule.point(q)[0]), 1.0);
        EXPECT_EQ(std::abs(rule.point(q)[1]) == 1.0, q % 16 < 4 || q % 16 >= 12);
        EXPECT_LT(std::abs(rule.point(q)[2]), 1.0);
    }
}

/// @test Enforce the range [0, 255] on every axis even when a rule declares higher exactness.
TEST(HexahedronImplementation, BoundsEachTargetIndependentlyOfDeclaredExactness)
{
    constexpr int high = std::numeric_limits<int>::max();
    const QuadratureRule line(CellFamily::Line, high, {QuadPoint::Zero()}, {2.0});
    EXPECT_EQ(make_hexahedron_rule(255, line).polynomial_exactness(), high);
    for (int p : {std::numeric_limits<int>::min(), -1, 256, high}) {
        EXPECT_THROW((void)make_hexahedron_rule(p, line), InvalidArgumentException);
        EXPECT_THROW((void)make_hexahedron_rule(p, 0, 0, line, line, line), InvalidArgumentException);
        EXPECT_THROW((void)make_hexahedron_rule(0, p, 0, line, line, line), InvalidArgumentException);
        EXPECT_THROW((void)make_hexahedron_rule(0, 0, p, line, line, line), InvalidArgumentException);
    }
}

/// @test Place each invalid factor on all three axes in turn to catch missing directional checks.
TEST(HexahedronImplementation, ValidatesEveryLineFactor)
{
    const auto valid = make_gauss_legendre_rule(3);
    const auto reject = [&](const QuadratureRule& bad) {
        EXPECT_THROW((void)make_hexahedron_rule(3, 0, 0, bad, valid, valid), InvalidArgumentException);
        EXPECT_THROW((void)make_hexahedron_rule(0, 3, 0, valid, bad, valid), InvalidArgumentException);
        EXPECT_THROW((void)make_hexahedron_rule(0, 0, 3, valid, valid, bad), InvalidArgumentException);
    };
    reject(make_gauss_legendre_rule(1));
    reject(QuadratureRule(CellFamily::Quad, 3, {QuadPoint::Zero()}, {4.0}));
    reject(QuadratureRule(CellFamily::Line, 3, {{-1.01, 0.0, 0.0}}, {2.0}));
    reject(QuadratureRule(CellFamily::Line, 3, {{1.01, 0.0, 0.0}}, {2.0}));
    reject(QuadratureRule(CellFamily::Line, 3, {QuadPoint::Zero()}, {1.0}));
    auto empty = valid;
    const auto retained = std::move(empty);
    ASSERT_EQ(empty.num_points(), 0u);
    reject(empty);
    expect_same_ordered_rule(retained, valid);
}

/// @test A 129-point factor is valid when the full product fits within the point limit.
TEST(HexahedronImplementation, LimitsTheProductCountAcrossAllThreeAxes)
{
    const auto line = make_gauss_legendre_rule(255);
    const auto single = make_gauss_legendre_rule(1);
    const QuadratureRule split(CellFamily::Line, 1,
        std::vector<QuadPoint>(129, QuadPoint::Zero()), std::vector<double>(129, 2.0 / 129));
    EXPECT_EQ(make_hexahedron_rule(1, 1, 1, split, single, single).num_points(), 129u);
    EXPECT_THROW((void)make_hexahedron_rule(1, 1, 1, split, line, line), InvalidArgumentException);
    EXPECT_THROW((void)make_hexahedron_rule(1, 1, 1, line, split, line), InvalidArgumentException);
    EXPECT_THROW((void)make_hexahedron_rule(1, 1, 1, line, line, split), InvalidArgumentException);
}

/// @test Check the point counts and exactness limits of standard and reduced cube rules.
TEST(HexahedronQualification, IntegratesStandardAndReducedRulesThroughEachDeliveredDegree)
{
    // The reduced Legendre requests for degrees 2 and 4 are 1 and 3.
    struct Case { int p; std::size_t count; int degree; };
    for (const auto [p, count, degree] : {Case{0, 1, 1}, {1, 1, 1}, {2, 8, 3}, {3, 8, 3}, {4, 27, 5}}) {
        SCOPED_TRACE(p);
        const auto rule = make_hexahedron_rule(p, make_gauss_legendre_rule(p));
        ASSERT_EQ(rule.num_points(), count);
        EXPECT_EQ(rule.polynomial_exactness(), degree);
        expect_directional_exactness(rule, degree, degree, degree);
    }
    const auto lobatto = make_hexahedron_rule(4, make_gauss_lobatto_rule(4));
    ASSERT_EQ(lobatto.num_points(), 64u);
    EXPECT_EQ(lobatto.polynomial_exactness(), 5);
    expect_directional_exactness(lobatto, 5, 5, 5);
}

/// @test Track how reversing nodes or swapping axes changes sample order and directional degrees.
TEST(HexahedronQualification, PreservesMixedDegreesAndReversedAxes)
{
    const auto x = make_gauss_legendre_rule(3);
    const auto y = make_gauss_lobatto_rule(5);
    const auto z = make_gauss_legendre_rule(7);
    const auto rule = make_hexahedron_rule(2, 4, 6, x, y, z);
    EXPECT_EQ(rule.polynomial_exactness(), 3);
    expect_directional_exactness(rule, 3, 5, 7);
    expect_same_ordered_rule(make_hexahedron_rule(2, 4, 6, reversed(x), reversed(y), reversed(z)),
        reversed(rule));

    // Swapping axes preserves all moments through total degree 3 but changes the ordered samples.
    const auto swapped = make_hexahedron_rule(6, 4, 2, z, y, x);
    EXPECT_EQ(swapped.polynomial_exactness(), 3);
    expect_directional_exactness(swapped, 7, 5, 3);
    expect_product(swapped, z, y, x);
    EXPECT_NE(swapped.point(0), rule.point(0));
    const auto middle = make_hexahedron_rule(4, 2, 6, y, x, z);
    EXPECT_EQ(middle.polynomial_exactness(), 3);
    expect_product(middle, y, x, z);
}

/// @test Verify all 128 x 128 x 128 samples, the cube's volume and selected high-degree moments.
TEST(HexahedronQualification, ChecksStructureAndSelectedMomentsAtThePointLimit)
{
    const auto line = make_gauss_legendre_rule(255);
    const auto rule = make_hexahedron_rule(255, line);
    ASSERT_EQ(rule.num_points(), 2097152u);
    EXPECT_EQ(rule.polynomial_exactness(), 255);
    expect_product(rule, line, line, line);
    expect_moment(rule, 0, 0, 0);
    expect_moment(rule, 254, 0, 0);
    expect_moment(rule, 0, 0, 255);
    expect_moment(rule, 80, 84, 90);
}

/// @test Verify that cancellation preserves the cube volume and that zero keeps its sign.
TEST(HexahedronQualification, KeepsDuplicateNodesAndSignedWeightsThroughCancellation)
{
    const auto line = cancelling_line(0x1p+80);
    const auto single = make_gauss_legendre_rule(1);
    const auto rule = make_hexahedron_rule(1, 1, 1, single, line, single);
    expect_product(rule, single, line, single);
    EXPECT_TRUE(std::signbit(rule.weight(3)));
    EXPECT_EQ(moment(rule, 0, 0, 0), 8.0L);
}

/// @test Recover a finite weight when the first two factors overflow and the third is small.
TEST(HexahedronQualification, RecoversProductsAfterIntermediateOverflow)
{
    // The first pair gives 2^1024. Splitting the third factor keeps every product finite.
    const auto large = cancelling_line(0x1p+512);
    const QuadratureRule split(CellFamily::Line, 1, std::vector<QuadPoint>(4, QuadPoint::Zero()),
        {0.5, 0.5, 0.5, 0.5});
    const auto rule = make_hexahedron_rule(1, 1, 1, large, large, split);
    EXPECT_EQ(rule.weight(0), 0x1p+1023);
    EXPECT_EQ(rule.weight(8), -0x1p+1023);
}

/// @test Recover weights lost when the first product rounds to zero or a subnormal value.
TEST(HexahedronQualification, RecoversProductsAfterIntermediateUnderflow)
{
    const auto tiny = cancelling_line(0x1p-540);
    const auto large = cancelling_line(0x1p+1020);
    const auto rule = make_hexahedron_rule(1, 1, 1, tiny, tiny, large);
    EXPECT_EQ(rule.weight(0), 0x1p-60);
    EXPECT_EQ(rule.weight(2), -0x1p-60);
    EXPECT_EQ(make_hexahedron_rule(1, 1, 1, tiny, tiny, cancelling_line(64.0)).weight(0),
        std::numeric_limits<double>::denorm_min());
    // A nonzero subnormal intermediate can also lose a significant bit.
    const auto rounded = make_hexahedron_rule(1, 1, 1,
        cancelling_line(3 * 0x1p-537), cancelling_line(0x1p-538), large);
    EXPECT_EQ(rounded.weight(0), 3 * 0x1p-55);
}

/// @test Keep weights within tolerance unchanged and reject overflow or excessive volume error.
TEST(HexahedronQualification, ChecksTheOutputMeasureWithoutRenormalizing)
{
    EXPECT_THROW((void)make_hexahedron_rule(1, cancelling_line(0x1p+400)), ConvergenceException);
    // Each line passes the measure tolerance, but the three errors compound.
    const double w = 2.0 + 0x1p-44;
    const QuadratureRule perturbed(CellFamily::Line, 1, {QuadPoint::Zero()}, {w});
    const auto exact = make_gauss_legendre_rule(1);
    EXPECT_EQ(make_hexahedron_rule(1, 1, 1, perturbed, exact, exact).weight(0), 4.0 * w);
    EXPECT_THROW((void)make_hexahedron_rule(1, perturbed), ConvergenceException);
}

/// @test Compare HEX8, HEX20 and HEX27 points and weights in the order used by both solver tables.
TEST(HexahedronCompatibility, MatchesGenericAndMeshTablesForHex8Hex20AndHex27)
{
    // Both tables in nn_elem_gip.h use the same corner order. HEX20 and HEX27
    // then add 12 edge points, 6 face points and the center.
    constexpr std::array<std::size_t, 8> hex8{0, 4, 6, 2, 1, 5, 7, 3};
    constexpr std::array<std::size_t, 27> hex20_and_27{
        0, 18, 24, 6, 2, 20, 26, 8, 9, 21, 15, 3, 11, 23, 17, 5, 1, 19, 25, 7, 4, 22, 10, 16, 12, 14, 13};
    constexpr int signs[27][3] = {
        {-1,-1,-1}, { 1,-1,-1}, { 1, 1,-1}, {-1, 1,-1},
        {-1,-1, 1}, { 1,-1, 1}, { 1, 1, 1}, {-1, 1, 1},
        { 0,-1,-1}, { 1, 0,-1}, { 0, 1,-1}, {-1, 0,-1},
        { 0,-1, 1}, { 1, 0, 1}, { 0, 1, 1}, {-1, 0, 1},
        {-1,-1, 0}, { 1,-1, 0}, { 1, 1, 0}, {-1, 1, 0},
        {-1, 0, 0}, { 1, 0, 0}, { 0,-1, 0}, { 0, 1, 0}, { 0, 0,-1}, { 0, 0, 1}, { 0, 0, 0}};
    const auto linear = make_hexahedron_rule(2, make_gauss_legendre_rule(2));
    const auto quadratic = make_hexahedron_rule(4, make_gauss_legendre_rule(4));
    ASSERT_EQ(linear.num_points(), hex8.size());
    ASSERT_EQ(quadratic.num_points(), hex20_and_27.size());
    for (std::size_t n = 0; n < hex20_and_27.size(); ++n) {
        SCOPED_TRACE(n);
        const auto q = hex20_and_27[n];
        for (int d = 0; d < 3; ++d) {
            EXPECT_NEAR(quadratic.point(q)[d], signs[n][d] * std::sqrt(0.6), 2e-15);
            if (n < hex8.size()) {
                EXPECT_NEAR(linear.point(hex8[n])[d], signs[n][d] / std::sqrt(3.0), 2e-15);
            }
        }
        if (n < hex8.size()) {
            EXPECT_NEAR(linear.weight(hex8[n]), 1.0, 2e-15);
        }
        const int numerator = n < 8 ? 125 : n < 20 ? 200 : n < 26 ? 320 : 512;
        EXPECT_NEAR(quadratic.weight(q), numerator / 729.0, 2e-15);
    }
}

} // namespace
