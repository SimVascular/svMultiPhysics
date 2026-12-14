// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

/**
 * @file SymmetricTetrahedronQuadrature.cpp
 * @brief Symmetric tetrahedron tables and ordered barycentric permutations.
 * @ingroup FE_Quadrature
 */

#include "FE/Quadrature/SymmetricTetrahedronQuadrature.h"

#include "FE/Common/FEException.h"
#include "FE/Quadrature/TetrahedronQuadrature.h"

#include <cstddef>
#include <iterator>
#include <span>
#include <utility>
#include <vector>

namespace svmp::FE::quadrature {
namespace {

// Barycentric patterns by size: centroid, (a,b,b,b), (a,a,b,b), (a,a,b,c).
// Only the 12-point orbit needs an independent b. Coordinates sum to one.
struct Orbit {
    std::size_t size;
    double weight;  // Per point, already scaled to volume 1/6.
    double a = 0.0;
    double b = 0.0;
};

// Liu and Vinokur, NASA TM 112202, Table 5, rows 2g–4g.
// Use the solver's binary64 evaluation of (5 + 3 sqrt(5)) / 20 for TET4.
constexpr Orbit kDegree2[] = {{4, 1.0 / 24.0, 0.5854101966249685}};
constexpr Orbit kDegree3[] = {{1, -2.0 / 15.0}, {4, 3.0 / 40.0, 0.5}};
constexpr Orbit kDegree4[] = {
    {1, -74.0 / 5625.0},
    {4, 343.0 / 45000.0, 11.0 / 14.0},
    {6, 28.0 / 1125.0, 0.399403576166799205},
};

// Keast (1986), Table 1, p. 342, doi:10.1016/0045-7825(86)90059-9.
// The 15-point rule includes all four face centers.
constexpr Orbit kDegree5[] = {
    {1, 0.0302836780970891856},
    {4, 0.00602678571428571597, 0.0},
    {4, 0.0116452490860289742, 8.0 / 11.0},
    {6, 0.0109491415613864534, 0.0665501535736642813},
};

constexpr Orbit kDegree6[] = {
    {4, 0.00665379170969464506, 0.356191386222544953},
    {4, 0.00167953517588677620, 0.877978124396165982},
    {4, 0.00922619692394239843, 0.0329863295731730594},
    {12, 0.00803571428571428248, 0.0636610018750175299, 0.269672331458315867},
};

constexpr Orbit kDegree7[] = {
    {1, 0.0182642234661087939},
    {4, 0.0105999415244141609, 0.765360423009044044},
    {4, -0.0625177401143299494, 0.634470350008286765},
    {4, 0.00489142526307353653, 0.00238250666073834549},
    {6, 0.000970017636684296702, 0.5},
    {12, 0.0275573192239850917, 0.1, 0.2},
};

// The centroid weight is negative as required by the volume (see Keast, p. 343).
constexpr Orbit kDegree8[] = {
    {1, -0.0393270066412926145},
    {4, 0.00408131605934270525, 0.617587190300082967},
    {4, 0.000658086773304341943, 0.903763508822103123},
    {6, 0.00438425882512284693, 0.0497770956432810185},
    {6, 0.0138300638425098166, 0.183730447398549945},
    {12, 0.00424043742468372453, 0.231901089397150906, 0.0229177878448171174},
    {12, 0.00223873973961420164, 0.0379700484718286102, 0.730313427807538396},
};

constexpr std::span<const Orbit> kTables[] = {
    kDegree2, kDegree3, kDegree4, kDegree5, kDegree6, kDegree7, kDegree8,
};
static_assert(std::size(kTables) + 1 == max_symmetric_tetrahedron_exactness());

} // namespace

QuadratureRule make_symmetric_tetrahedron_rule(int requested_exactness)
{
    svmp::throw_if<InvalidArgumentException>(
        requested_exactness < 0 || requested_exactness > max_symmetric_tetrahedron_exactness(),
        "Symmetric tetrahedron generator: requested_exactness must be in [0, 8]");
    if (requested_exactness <= 1) {
        return make_tetrahedron_centroid_rule();
    }

    const auto orbits = kTables[requested_exactness - 2];
    std::size_t count = 0;
    for (const Orbit& orbit : orbits) {
        count += orbit.size;
    }
    std::vector<QuadPoint> points;
    std::vector<double> weights;
    points.reserve(count);
    weights.reserve(count);
    for (const Orbit& orbit : orbits) {
        const double a = orbit.a;
        if (orbit.size == 1) {
            points.push_back({0.25, 0.25, 0.25});
        } else if (orbit.size == 4) {
            const double b = (1.0 - a) / 3.0;
            points.insert(points.end(), {{b, b, b}, {a, b, b}, {b, a, b}, {b, b, a}});
        } else if (orbit.size == 6) {
            const double b = 0.5 - a;
            points.insert(points.end(), {{a, b, b}, {b, a, b}, {b, b, a}, {a, a, b}, {a, b, a}, {b, a, a}});
        } else {
            const double b = orbit.b;
            const double c = 1.0 - 2.0 * a - b;
            points.insert(points.end(), {
                {a, b, c}, {a, c, b}, {b, a, c}, {c, a, b}, {b, c, a}, {c, b, a},
                {a, a, c}, {a, c, a}, {c, a, a}, {a, a, b}, {a, b, a}, {b, a, a},
            });
        }
        weights.insert(weights.end(), orbit.size, orbit.weight);
    }
    return QuadratureRule(svmp::CellFamily::Tetra, requested_exactness, std::move(points), std::move(weights));
}

} // namespace svmp::FE::quadrature
