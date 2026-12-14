// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

/**
 * @file test_WedgeQuadrature.cpp
 * @brief Wedge product rules, analytic moments and legacy WDG samples.
 */

#include <gtest/gtest.h>

#include "FE/Common/FEException.h"
#include "FE/Quadrature/GaussLobattoQuadrature.h"
#include "FE/Quadrature/GaussQuadrature.h"
#include "FE/Quadrature/SymmetricTriangleQuadrature.h"
#include "FE/Quadrature/TriangleQuadrature.h"
#include "FE/Quadrature/WedgeQuadrature.h"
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

QuadratureRule reversed(const QuadratureRule& rule)
{
    return QuadratureRule(rule.cell_family(), rule.polynomial_exactness(),
        {rule.points().rbegin(), rule.points().rend()},
        {rule.weights().rbegin(), rule.weights().rend()});
}

long double moment(const QuadratureRule& rule, int a, int b, int c)
{
    CompensatedSum sum;
    for (std::size_t q = 0; q < rule.num_points(); ++q) {
        const auto& point = rule.point(q);
        sum.add(static_cast<long double>(rule.weight(q)) * std::pow(point[0], a)
            * std::pow(point[1], b) * std::pow(point[2], c));
    }
    return sum.value();
}

void expect_moment(const QuadratureRule& rule, int a, int b, int c)
{
    const auto expected = triangle_monomial_integral(a, b) * line_monomial_integral(c);
    const auto scale = expected == 0.0L ? 1.0L : expected;
    EXPECT_LE(std::abs(moment(rule, a, b, c) - expected), 2e-12L * scale)
        << "powers " << a << ',' << b << ',' << c;
}

void expect_rule(const QuadratureRule& rule, std::size_t count, int degree)
{
    ASSERT_EQ(rule.num_points(), count);
    EXPECT_EQ(rule.cell_family(), CellFamily::Wedge);
    EXPECT_EQ(rule.dimension(), 3u);
    EXPECT_EQ(rule.reference_cell_measure(), 1.0);
    EXPECT_EQ(rule.polynomial_exactness(), degree);
    for (int a = 0; a <= degree; ++a) {
        for (int b = 0; b <= degree - a; ++b) {
            for (int c = 0; c <= degree - a - b; ++c) {
                expect_moment(rule, a, b, c);
            }
        }
    }
}

/// @test Reversing both factors must reverse the sample order and preserve each signed weight.
TEST(WedgeImplementation, PreservesOrderDuplicatesAndSignedWeights)
{
    const QuadratureRule triangle(CellFamily::Triangle, 0,
        {{0.25, 0.5, 0.0}, {0.25, 0.5, 0.0}, {1.0, 0.0, 0.0}}, {0.75, -0.25, 0.0});
    const QuadratureRule line(CellFamily::Line, 0, {{-1.0, 0.0, 0.0}, {0.5, 0.0, 0.0}}, {2.5, -0.5});
    const QuadratureRule expected(CellFamily::Wedge, 0,
        {{0.25, 0.5, -1.0}, {0.25, 0.5, 0.5}, {0.25, 0.5, -1.0},
         {0.25, 0.5, 0.5}, {1.0, 0.0, -1.0}, {1.0, 0.0, 0.5}},
        {1.875, -0.375, -0.625, 0.125, 0.0, 0.0});
    expect_same_ordered_rule(make_wedge_rule(0, triangle, line), expected);
    expect_same_ordered_rule(make_wedge_rule(0, 0, reversed(triangle), reversed(line)), reversed(expected));
}

/// @test A degree 4 triangle and degree 3 line must give a degree 3 wedge even for lower targets.
TEST(WedgeImplementation, ReportsTheSmallerDeliveredDegree)
{
    const auto triangle = make_symmetric_triangle_rule(4);
    const auto line = make_gauss_legendre_rule(2);
    const auto rule = make_wedge_rule(4, 2, triangle, line);
    expect_rule(rule, 12, 3);
    expect_moment(rule, 2, 2, 2);
    expect_same_ordered_rule(make_wedge_rule(0, triangle, line), rule);
    EXPECT_THROW((void)make_wedge_rule(5, 2, triangle, line), InvalidArgumentException);
    EXPECT_THROW((void)make_wedge_rule(4, triangle, line), InvalidArgumentException);
}

/// @test Enforce degree limits of 254 for triangle requests and 255 for line requests.
TEST(WedgeImplementation, BoundsRequestsIndependentlyOfTheDeclaredDegrees)
{
    const QuadratureRule triangle(CellFamily::Triangle, 300, {{0.25, 0.25, 0.0}}, {0.5});
    const QuadratureRule line(CellFamily::Line, 300, {{0.0, 0.0, 0.0}}, {2.0});
    EXPECT_EQ(make_wedge_rule(254, 255, triangle, line).polynomial_exactness(), 300);
    for (const int degree : {-1, 255, std::numeric_limits<int>::max()}) {
        EXPECT_THROW((void)make_wedge_rule(degree, triangle, line), InvalidArgumentException);
        EXPECT_THROW((void)make_wedge_rule(degree, 0, triangle, line), InvalidArgumentException);
    }
    for (const int degree : {-1, 256, std::numeric_limits<int>::max()}) {
        EXPECT_THROW((void)make_wedge_rule(0, degree, triangle, line), InvalidArgumentException);
    }
}

/// @test Reject empty factors and wedge products with more than 2,097,152 points.
TEST(WedgeImplementation, RejectsEmptyFactorsAndOversizedProducts)
{
    auto empty_triangle = make_triangle_centroid_rule();
    auto empty_line = make_gauss_legendre_rule(255);
    const auto triangle = std::move(empty_triangle);
    const auto line = std::move(empty_line);
    ASSERT_EQ(empty_triangle.num_points(), 0u);
    ASSERT_EQ(empty_line.num_points(), 0u);
    EXPECT_THROW((void)make_wedge_rule(0, empty_triangle, line), InvalidArgumentException);
    EXPECT_THROW((void)make_wedge_rule(0, triangle, empty_line), InvalidArgumentException);

    constexpr std::size_t count = 16385;
    const QuadratureRule large(CellFamily::Triangle, 0,
        std::vector<QuadPoint>(count, QuadPoint::Zero()), std::vector<double>(count, 0.5 / count));
    EXPECT_THROW((void)make_wedge_rule(0, large, line), InvalidArgumentException);
}

/// @test Reject factors with the wrong cell family, out-of-bounds nodes or incorrect weight sums.
TEST(WedgeImplementation, RejectsInvalidFamiliesDomainsAndMeasures)
{
    const auto triangle = make_triangle_centroid_rule();
    const auto line = make_gauss_legendre_rule(1);
    EXPECT_THROW((void)make_wedge_rule(0, line, triangle), InvalidArgumentException);
    EXPECT_THROW((void)make_wedge_rule(0, triangle, triangle), InvalidArgumentException);
    const QuadratureRule wrong_family(CellFamily::Quad, 0, {{0.0, 0.0, 0.0}}, {0.5});
    EXPECT_THROW((void)make_wedge_rule(0, wrong_family, line), InvalidArgumentException);
    for (const QuadPoint& point : {QuadPoint{-1e-12, 0.0, 0.0}, QuadPoint{0.0, -1e-12, 0.0},
                                   QuadPoint{0.5, 0.5 + 1e-12, 0.0}}) {
        const QuadratureRule exterior(CellFamily::Triangle, 0, {point}, {0.5});
        EXPECT_THROW((void)make_wedge_rule(0, exterior, line), InvalidArgumentException);
    }
    const QuadratureRule exterior(CellFamily::Line, 0, {{1.01, 0.0, 0.0}}, {2.0});
    const QuadratureRule bad_triangle(CellFamily::Triangle, 0, {{0.0, 0.0, 0.0}}, {0.51});
    const QuadratureRule bad_line(CellFamily::Line, 0, {{0.0, 0.0, 0.0}}, {1.99});
    EXPECT_THROW((void)make_wedge_rule(0, triangle, exterior), InvalidArgumentException);
    EXPECT_THROW((void)make_wedge_rule(0, bad_triangle, line), InvalidArgumentException);
    EXPECT_THROW((void)make_wedge_rule(0, triangle, bad_line), InvalidArgumentException);
}

/// @test Allow roundoff in x + y at the sloping edge without adjusting coordinates or weights.
TEST(WedgeImplementation, KeepsRoundoffAtTheSlopingEdgeWithoutClippingOrRescaling)
{
    const double epsilon = std::numeric_limits<double>::epsilon();
    const QuadratureRule triangle(CellFamily::Triangle, 0, {{0.5, 0.5 + epsilon, 0.0}}, {0.5 + epsilon});
    const auto rule = make_wedge_rule(0, triangle, make_gauss_legendre_rule(1));
    ASSERT_EQ(rule.num_points(), 1u);
    EXPECT_EQ(rule.point(0), triangle.point(0));
    EXPECT_EQ(rule.weight(0), 1.0 + 2.0 * epsilon);
}

/// @test Reject overflow or excessive volume error even when each factor passes validation.
TEST(WedgeImplementation, RejectsOverflowAndAccumulatedMeasureError)
{
    const double large = std::numeric_limits<double>::max();
    const QuadratureRule overflow(CellFamily::Triangle, 0,
        std::vector<QuadPoint>(3, QuadPoint::Zero()), {large, -large, 0.5});
    EXPECT_THROW((void)make_wedge_rule(0, overflow, make_gauss_legendre_rule(1)), ConvergenceException);

    // Both factors meet the 256-epsilon tolerance, but the product exceeds it.
    const double scale = 1.0 + 192.0 * std::numeric_limits<double>::epsilon();
    const QuadratureRule triangle(CellFamily::Triangle, 0, {{0.0, 0.0, 0.0}}, {0.5 * scale});
    const QuadratureRule line(CellFamily::Line, 0, {{0.0, 0.0, 0.0}}, {2.0 * scale});
    EXPECT_THROW((void)make_wedge_rule(0, triangle, line), ConvergenceException);
}

/// @test The six-point rule must integrate all quadratics exactly and miss the x^3 moment.
TEST(WedgeQualification, StandardRuleIntegratesQuadraticsAndMissesACubic)
{
    const auto rule = make_wedge_rule(2, make_symmetric_triangle_rule(2), make_gauss_legendre_rule(2));
    expect_rule(rule, 6, 2);
    EXPECT_GT(std::abs(moment(rule, 3, 0, 0) - 0.1L), 1e-3L);
}

/// @test Lobatto nodes must span both endpoints and the midpoint in z at each triangle node.
TEST(WedgeQualification, HybridUsesLobattoEndpointsOnlyAlongZ)
{
    const auto triangle = make_symmetric_triangle_rule(2);
    const auto rule = make_wedge_rule(2, triangle, make_gauss_lobatto_rule(2));
    ASSERT_NO_FATAL_FAILURE(expect_rule(rule, 9, 2));
    constexpr std::array z{-1.0, 0.0, 1.0};
    for (std::size_t q = 0; q < rule.num_points(); ++q) {
        EXPECT_EQ(rule.point(q)[0], triangle.point(q / 3)[0]);
        EXPECT_EQ(rule.point(q)[1], triangle.point(q / 3)[1]);
        EXPECT_EQ(rule.point(q)[2], z[q % 3]);
    }
}

/// @test The centroid rule must integrate all linear terms exactly and miss the z^2 moment.
TEST(WedgeQualification, ReducedDegreeTwoUsesTheLinearCentroidRule)
{
    const auto rule = make_wedge_rule(1, make_triangle_centroid_rule(), make_gauss_legendre_rule(1));
    expect_rule(rule, 1, 1);
    EXPECT_EQ(moment(rule, 0, 0, 2), 0.0L);
}

/// @test Check that a degree 2 wedge still integrates x*y*z^4 and x^2*z^5 with a degree 5 line.
TEST(WedgeQualification, UnequalTargetsRetainDirectionalExactness)
{
    const auto rule = make_wedge_rule(2, 4, make_symmetric_triangle_rule(2), make_gauss_legendre_rule(4));
    expect_rule(rule, 9, 2);
    expect_moment(rule, 1, 1, 4);
    expect_moment(rule, 2, 0, 5);
}

/// @test Check the negative weight at degree 3 and all moments at the symmetric limit of degree 19.
TEST(WedgeQualification, AcceptsSignedAndHighestDegreeSymmetricRules)
{
    const auto signed_rule = make_wedge_rule(3, make_symmetric_triangle_rule(3), make_gauss_legendre_rule(3));
    expect_rule(signed_rule, 8, 3);
    EXPECT_LT(signed_rule.weight(0), 0.0);
    expect_rule(make_wedge_rule(19, make_symmetric_triangle_rule(19), make_gauss_legendre_rule(19)), 730, 19);
}

/// @test Use a Duffy triangle to verify degree 20 exactness beyond the symmetric table limit.
TEST(WedgeQualification, UsesAnExplicitDuffyTriangleAboveTheSymmetricLimit)
{
    const auto line = make_gauss_legendre_rule(20);
    expect_rule(make_wedge_rule(20, make_triangle_rule(20, line), line), 11u * 11u * 11u, 20);
}

/// @test At capacity, check point order, positive weights, unit volume and high-degree moments.
TEST(WedgeQualification, MaximumProductPreservesSamplesAndHighDegreeMoments)
{
    const auto line = make_gauss_legendre_rule(255);
    const auto triangle = make_triangle_rule(254, line);
    const auto rule = make_wedge_rule(254, 255, triangle, line);
    ASSERT_EQ(rule.num_points(), 2097152u);
    EXPECT_EQ(rule.polynomial_exactness(), 254);
    CompensatedSum volume;
    for (std::size_t q = 0; q < rule.num_points(); ++q) {
        const auto& xy = triangle.point(q / 128);
        const double z = line.point(q % 128)[0];
        ASSERT_EQ(rule.point(q), (QuadPoint{xy[0], xy[1], z})) << q;
        ASSERT_GT(rule.weight(q), 0.0) << q;
        volume.add(rule.weight(q));
    }
    EXPECT_LE(std::abs(volume.value() - 1.0L), 2e-12L);
    expect_moment(rule, 127, 127, 0);
    expect_moment(rule, 0, 0, 254);
    expect_moment(rule, 1, 2, 255);
}

/// @test Reorder all six samples to check the points and weights against both WDG tables.
TEST(WedgeCompatibility, MatchesBothLegacyWdgTables)
{
    // Both WDG tables in nn_elem_gip.h visit the lower z level first.
    const auto rule = make_wedge_rule(2, make_symmetric_triangle_rule(2), make_gauss_legendre_rule(2));
    constexpr std::array<std::size_t, 6> indices{4, 0, 2, 5, 1, 3};
    constexpr double s = 2.0 / 3.0, t = 1.0 / 6.0;
    const double z = 1.0 / std::sqrt(3.0);
    const std::array<QuadPoint, 6> legacy{{
        {s, t, -z}, {t, s, -z}, {t, t, -z}, {s, t, z}, {t, s, z}, {t, t, z}}};
    ASSERT_EQ(rule.num_points(), indices.size());
    std::array<bool, 6> seen{};
    for (std::size_t i = 0; i < indices.size(); ++i) {
        const auto q = indices[i];
        ASSERT_LT(q, rule.num_points());
        EXPECT_FALSE(seen[q]);
        seen[q] = true;
        for (int d = 0; d < 3; ++d) {
            EXPECT_DOUBLE_EQ(rule.point(q)[d], legacy[i][d]);
        }
        EXPECT_DOUBLE_EQ(rule.weight(q), 1.0 / 6.0);
    }
}

} // namespace
