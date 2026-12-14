// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

/**
 * @file test_QuadrilateralQuadrature.cpp
 * @brief Tensor product and solver compatibility tests on the reference square.
 */

#include <gtest/gtest.h>

#include "FE/Common/FEException.h"
#include "FE/Quadrature/GaussLobattoQuadrature.h"
#include "FE/Quadrature/GaussQuadrature.h"
#include "FE/Quadrature/QuadrilateralQuadrature.h"
#include "QuadratureTestHelpers.h"
#include "ReferenceMonomialIntegrals.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <limits>
#include <utility>
#include <vector>

namespace {

using namespace svmp::FE::quadrature;
using namespace svmp::FE::quadrature::test;
using svmp::CellFamily;
using svmp::FE::ConvergenceException;
using svmp::FE::InvalidArgumentException;

long double moment(const QuadratureRule& rule, int a, int b)
{
    CompensatedSum sum;
    for (std::size_t q = 0; q < rule.num_points(); ++q) {
        const long double x = rule.point(q)[0], y = rule.point(q)[1];
        sum.add(rule.weight(q) * std::pow(x, a) * std::pow(y, b));
    }
    return sum.value();
}

void expect_moment(const QuadratureRule& rule, int a, int b)
{
    const long double expected = line_monomial_integral(a) * line_monomial_integral(b);
    const long double tolerance = 2e-12L * (expected == 0.0L ? 4.0L : expected);
    EXPECT_LE(std::abs(moment(rule, a, b) - expected), tolerance) << "powers " << a << ", " << b;
}

void expect_directional_degrees(const QuadratureRule& rule, int ex, int ey)
{
    EXPECT_EQ(rule.polynomial_exactness(), std::min(ex, ey));
    for (int a = 0; a <= ex; ++a) {
        for (int b = 0; b <= ey; ++b) {
            expect_moment(rule, a, b);
        }
    }
    // These small Gauss and Lobatto rules miss the next even power on each axis.
    EXPECT_GT(std::abs(moment(rule, ex + 1, 0) - 2 * line_monomial_integral(ex + 1)), 2e-12L);
    EXPECT_GT(std::abs(moment(rule, 0, ey + 1) - 2 * line_monomial_integral(ey + 1)), 2e-12L);
}

/// @test Both overloads must produce identical ordered samples when x and y use the same rule.
TEST(QuadrilateralImplementation, ReusesOneFactorInBothDirections)
{
    const auto line = make_gauss_legendre_rule(4);
    expect_same_ordered_rule(make_quadrilateral_rule(4, line),
        make_quadrilateral_rule(4, 4, line, line));
}

/// @test Pair Legendre in x with Lobatto in y to check that only y reaches the endpoints.
TEST(QuadrilateralImplementation, UsesLobattoEndpointsOnlyInTheSelectedDirection)
{
    const auto rule = make_quadrilateral_rule(2, 4, make_gauss_legendre_rule(2), make_gauss_lobatto_rule(4));
    ASSERT_EQ(rule.num_points(), 8u);
    EXPECT_EQ(rule.cell_family(), CellFamily::Quad);
    EXPECT_EQ(rule.dimension(), 2u);
    EXPECT_EQ(rule.reference_cell_measure(), 4.0);
    EXPECT_EQ(rule.polynomial_exactness(), 3);

    const double x = 1.0 / std::sqrt(3.0);
    const double y = 1.0 / std::sqrt(5.0);
    const double nodes[] = {-1.0, -y, y, 1.0};
    const double weights[] = {1.0 / 6.0, 5.0 / 6.0, 5.0 / 6.0, 1.0 / 6.0};
    for (std::size_t q = 0; q < rule.num_points(); ++q) {
        EXPECT_DOUBLE_EQ(rule.point(q)[0], q < 4 ? -x : x);
        EXPECT_DOUBLE_EQ(rule.point(q)[1], nodes[q % 4]);
        EXPECT_EQ(rule.point(q)[2], 0.0);
        EXPECT_DOUBLE_EQ(rule.weight(q), weights[q % 4]);
    }
}

/// @test Each requested degree must be in [0, 255] and within its line rule's exactness.
TEST(QuadrilateralImplementation, ChecksEachTargetAndItsLineDegree)
{
    // A large declared degree keeps the request bound independent of factor validation.
    const QuadratureRule high(CellFamily::Line, std::numeric_limits<int>::max(), {QuadPoint::Zero()}, {2.0});
    for (const int p : {std::numeric_limits<int>::min(), -1, 256, std::numeric_limits<int>::max()}) {
        EXPECT_THROW((void)make_quadrilateral_rule(p, 0, high, high), InvalidArgumentException);
        EXPECT_THROW((void)make_quadrilateral_rule(0, p, high, high), InvalidArgumentException);
    }
    const auto line = make_gauss_legendre_rule(2);
    EXPECT_THROW((void)make_quadrilateral_rule(4, 2, line, line), InvalidArgumentException);
    EXPECT_THROW((void)make_quadrilateral_rule(2, 4, line, line), InvalidArgumentException);
}

/// @test Check that a malformed rule on either axis produces a specific diagnostic.
TEST(QuadrilateralImplementation, RejectsInvalidFactorsInEitherDirection)
{
    auto empty = make_gauss_legendre_rule(1);
    const auto line = std::move(empty);
    ASSERT_EQ(empty.num_points(), 0u);
    const auto reject = [&](const QuadratureRule& bad, const char* diagnostic) {
        expect_invalid_argument_with_message([&] { (void)make_quadrilateral_rule(0, 0, bad, line); }, diagnostic);
        expect_invalid_argument_with_message([&] { (void)make_quadrilateral_rule(0, 0, line, bad); }, diagnostic);
    };
    reject(empty, "empty");
    reject(QuadratureRule(CellFamily::Triangle, 0, {QuadPoint::Zero()}, {2.0}), "Line");
    reject(QuadratureRule(CellFamily::Line, 0, {QuadPoint::Zero()}, {1.0}), "normalization");
    for (const double node : {-1.01, 1.01}) {
        reject(QuadratureRule(CellFamily::Line, 0, {{node, 0.0, 0.0}}, {2.0}), "[-1,1]");
    }
}

/// @test Reject nonfinite weights or a weight sum that differs from 4 beyond roundoff.
TEST(QuadrilateralImplementation, RejectsOverflowAndLossOfMeasure)
{
    const QuadratureRule cancelling(CellFamily::Line, 1,
        std::vector<QuadPoint>(3, QuadPoint::Zero()), {1e200, -1e200, 2.0});
    EXPECT_THROW((void)make_quadrilateral_rule(1, cancelling), ConvergenceException);

    // A 192-epsilon relative error passes the 256-epsilon line tolerance and doubles on squaring.
    constexpr double weight = 2.0 * (1.0 + 192 * std::numeric_limits<double>::epsilon());
    const QuadratureRule perturbed(CellFamily::Line, 1, {QuadPoint::Zero()}, {weight});
    const auto rule = make_quadrilateral_rule(1, 1, perturbed, make_gauss_legendre_rule(1));
    EXPECT_EQ(rule.weight(0), 2.0 * weight);
    EXPECT_THROW((void)make_quadrilateral_rule(1, perturbed), ConvergenceException);
}

/// @test Check point counts and the limits of polynomial exactness for standard and reduced rules.
TEST(QuadrilateralQualification, IntegratesStandardAndReducedProducts)
{
    // Requests 1 and 3 are the reduced targets for QUD4 and QUD8/QUD9, respectively.
    struct Fixture { int target; std::size_t count; int degree; };
    constexpr Fixture cases[] = {{0, 1, 1}, {1, 1, 1}, {2, 4, 3}, {3, 4, 3}, {4, 9, 5}};
    for (const auto& [p, count, degree] : cases) {
        SCOPED_TRACE(p);
        const auto rule = make_quadrilateral_rule(p, make_gauss_legendre_rule(p));
        EXPECT_EQ(rule.num_points(), count);
        expect_directional_degrees(rule, degree, degree);
    }
    const auto lobatto = make_quadrilateral_rule(4, make_gauss_lobatto_rule(4));
    EXPECT_EQ(lobatto.num_points(), 16u);
    expect_directional_degrees(lobatto, 5, 5);
}

/// @test Swapping the factors must exchange the degree limits of 3 and 5 between x and y.
TEST(QuadrilateralQualification, IntegratesThroughEachMixedFactorDegree)
{
    const auto gauss = make_gauss_legendre_rule(2);
    const auto lobatto = make_gauss_lobatto_rule(4);
    expect_directional_degrees(make_quadrilateral_rule(2, 4, gauss, lobatto), 3, 5);
    expect_directional_degrees(make_quadrilateral_rule(4, 2, lobatto, gauss), 5, 3);
}

/// @test Preserve reversed input order, duplicate nodes and their signed or zero weights.
TEST(QuadrilateralQualification, PreservesReversedDuplicateAndSignedSamples)
{
    const auto line = make_gauss_lobatto_rule(4);
    const QuadratureRule x(CellFamily::Line, 5, {line.points().rbegin(), line.points().rend()},
        {line.weights().rbegin(), line.weights().rend()});
    const QuadratureRule y(CellFamily::Line, 1,
        {{1.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {-1.0, 0.0, 0.0}},
        {-1.0, 2.0, 0.0, 1.0});
    const auto rule = make_quadrilateral_rule(4, 1, x, y);
    ASSERT_EQ(rule.num_points(), 16u);
    for (std::size_t q = 0; q < rule.num_points(); ++q) {
        EXPECT_EQ(rule.point(q)[0], x.point(q / 4)[0]);
        EXPECT_EQ(rule.point(q)[1], y.point(q % 4)[0]);
        EXPECT_EQ(rule.weight(q), x.weight(q / 4) * y.weight(q % 4));
    }
    expect_directional_degrees(rule, 5, 1);
}

/// @test Verify every sample of the 128 x 128 rule and selected high-degree moments.
TEST(QuadrilateralQualification, IntegratesSelectedMomentsAtCapacity)
{
    const auto line = make_gauss_legendre_rule(255);
    const auto rule = make_quadrilateral_rule(255, line);
    ASSERT_EQ(rule.num_points(), 128u * 128u);
    EXPECT_EQ(rule.polynomial_exactness(), 255);
    for (std::size_t q = 0; q < rule.num_points(); ++q) {
        const QuadPoint expected{line.point(q / 128)[0], line.point(q % 128)[0], 0.0};
        ASSERT_EQ(rule.point(q), expected) << "sample " << q;
        ASSERT_EQ(rule.weight(q), line.weight(q / 128) * line.weight(q % 128)) << "sample " << q;
    }
    expect_moment(rule, 0, 0);
    expect_moment(rule, 254, 0);
    expect_moment(rule, 0, 254);
    expect_moment(rule, 254, 254);
    expect_moment(rule, 255, 1);
}

/// @test Accept a rectangular rule with 16,384 points and reject one with a single extra point.
TEST(QuadrilateralQualification, AppliesThePointLimitToTheProduct)
{
    const auto midpoint_copies = [](std::size_t count) {
        return QuadratureRule(CellFamily::Line, 1,
            std::vector<QuadPoint>(count, QuadPoint::Zero()), std::vector<double>(count, 2.0 / count));
    };
    const auto small = midpoint_copies(64);
    const auto large = midpoint_copies(256);
    EXPECT_EQ(make_quadrilateral_rule(0, 0, small, large).num_points(), 16384u);
    EXPECT_EQ(make_quadrilateral_rule(0, 0, large, small).num_points(), 16384u);

    // 113 x 145 exceeds capacity by exactly one sample.
    EXPECT_THROW((void)make_quadrilateral_rule(0, 0, midpoint_copies(113), midpoint_copies(145)),
        InvalidArgumentException);
}

// Face samples from nn_elem_gip.h in solver order, with zero-based product indices.
struct SolverSample {
    std::size_t index;
    double x, y, weight;
};

void expect_solver_samples(const QuadratureRule& rule, std::initializer_list<SolverSample> samples)
{
    ASSERT_EQ(rule.num_points(), samples.size());
    for (const auto& [q, x, y, weight] : samples) {
        SCOPED_TRACE(q);
        EXPECT_DOUBLE_EQ(rule.point(q)[0], x);
        EXPECT_DOUBLE_EQ(rule.point(q)[1], y);
        EXPECT_DOUBLE_EQ(rule.weight(q), weight);
    }
}

/// @test Compare QUD4, QUD8 and QUD9 face points and weights in the solver's sample order.
TEST(QuadrilateralCompatibility, MatchesLinearAndQuadraticFaceSamples)
{
    const auto qud4 = make_quadrilateral_rule(2, make_gauss_legendre_rule(2));
    const double r = 1.0 / std::sqrt(3.0);
    expect_solver_samples(qud4, {{0, -r, -r, 1.0}, {2, r, -r, 1.0}, {3, r, r, 1.0}, {1, -r, r, 1.0}});

    const auto qud8_and_9 = make_quadrilateral_rule(4, make_gauss_legendre_rule(4));
    const double s = std::sqrt(3.0 / 5.0);
    constexpr double corner = 25.0 / 81.0, edge = 40.0 / 81.0, center = 64.0 / 81.0;
    expect_solver_samples(qud8_and_9, {
        {0, -s, -s, corner}, {6, s, -s, corner}, {8, s, s, corner}, {2, -s, s, corner},
        {3, 0, -s, edge}, {7, s, 0, edge}, {5, 0, s, edge}, {1, -s, 0, edge},
        {4, 0, 0, center}});
}

} // namespace
