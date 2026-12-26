#include "molecula/connectivity/connectivity.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <gtest/gtest.h>
#include <limits>
#include <string>
#include <utility>
#include <vector>

using molecula::ErrorCode;
using molecula::connectivity::BuildConnectivity;
using molecula::connectivity::ConnectivityCsr;
using molecula::connectivity::kDefaultConnectivityToleranceBohr;
using molecula::connectivity::ValidateCsr;
using molecula::molecule::Atom;
using molecula::molecule::FindElement;
using molecula::molecule::kAngstromToBohr;
using molecula::molecule::Molecule;
using molecula::molecule::Vec3;

namespace molecula::connectivity {
namespace {

Vec3 Angstrom(double x, double y, double z) {
    return Vec3{x * kAngstromToBohr, y * kAngstromToBohr, z * kAngstromToBohr};
}

std::size_t Degree(const ConnectivityCsr& csr, std::size_t atom) {
    return csr.offsets[atom + 1] - csr.offsets[atom];
}

void ExpectValidCsrShape(const ConnectivityCsr& csr, std::size_t atomCount) {
    ASSERT_EQ(csr.offsets.size(), atomCount + 1);
    ASSERT_FALSE(csr.offsets.empty());
    EXPECT_EQ(csr.offsets.front(), 0u);
    EXPECT_EQ(csr.offsets.back(), csr.neighbors.size());
    for (std::size_t i = 0; i < atomCount; ++i)
    {
        EXPECT_LE(csr.offsets[i], csr.offsets[i + 1]);
        const auto first = csr.neighbors.begin() + static_cast<std::ptrdiff_t>(csr.offsets[i]);
        const auto last = csr.neighbors.begin() + static_cast<std::ptrdiff_t>(csr.offsets[i + 1]);
        EXPECT_TRUE(std::is_sorted(first, last));
        EXPECT_EQ(std::adjacent_find(first, last), last);
        for (auto it = first; it != last; ++it)
        {
            EXPECT_LT(*it, atomCount);
            EXPECT_NE(*it, i);
        }
    }
}

TEST(ConnectivityTest, StandardMoleculeEdgeCounts) {
    auto water = Molecule::Create(
        {Atom{"O", 8, 0.0}, Atom{"H", 1, 0.0}, Atom{"H", 1, 0.0}},
        {Angstrom(0.0, 0.0, 0.0), Angstrom(0.9572, 0.0, 0.0), Angstrom(-0.245, 0.925, 0.0)},
        0,
        1);
    ASSERT_TRUE(water);
    auto water_csr = BuildConnectivity(*water);
    ASSERT_TRUE(water_csr);
    ExpectValidCsrShape(*water_csr, 3);
    EXPECT_EQ(water_csr->neighbors.size(), 4u);
    EXPECT_EQ(Degree(*water_csr, 0), 2u);
    EXPECT_EQ(Degree(*water_csr, 1), 1u);
    EXPECT_EQ(Degree(*water_csr, 2), 1u);

    auto methane = Molecule::Create({Atom{"C", 6, 0.0},
                                     Atom{"H", 1, 0.0},
                                     Atom{"H", 1, 0.0},
                                     Atom{"H", 1, 0.0},
                                     Atom{"H", 1, 0.0}},
                                    {Angstrom(0.0, 0.0, 0.0),
                                     Angstrom(0.629, 0.629, 0.629),
                                     Angstrom(0.629, -0.629, -0.629),
                                     Angstrom(-0.629, 0.629, -0.629),
                                     Angstrom(-0.629, -0.629, 0.629)},
                                    0,
                                    1);
    ASSERT_TRUE(methane);
    auto methane_csr = BuildConnectivity(*methane);
    ASSERT_TRUE(methane_csr);
    ExpectValidCsrShape(*methane_csr, 5);
    EXPECT_EQ(methane_csr->neighbors.size(), 8u);

    auto ethene = Molecule::Create({Atom{"C", 6, 0.0},
                                    Atom{"C", 6, 0.0},
                                    Atom{"H", 1, 0.0},
                                    Atom{"H", 1, 0.0},
                                    Atom{"H", 1, 0.0},
                                    Atom{"H", 1, 0.0}},
                                   {Angstrom(-0.665, 0.0, 0.0),
                                    Angstrom(0.665, 0.0, 0.0),
                                    Angstrom(-1.205, 0.935, 0.0),
                                    Angstrom(-1.205, -0.935, 0.0),
                                    Angstrom(1.205, 0.935, 0.0),
                                    Angstrom(1.205, -0.935, 0.0)},
                                   0,
                                   1);
    ASSERT_TRUE(ethene);
    auto ethene_csr = BuildConnectivity(*ethene);
    ASSERT_TRUE(ethene_csr);
    ExpectValidCsrShape(*ethene_csr, 6);
    EXPECT_EQ(ethene_csr->neighbors.size(), 10u);

    auto fluorine = Molecule::Create({Atom{"F", 9, 0.0}, Atom{"F", 9, 0.0}},
                                     {Angstrom(-0.706, 0.0, 0.0), Angstrom(0.706, 0.0, 0.0)},
                                     0,
                                     1);
    ASSERT_TRUE(fluorine);
    auto fluorine_csr = BuildConnectivity(*fluorine);
    ASSERT_TRUE(fluorine_csr);
    ExpectValidCsrShape(*fluorine_csr, 2);
    EXPECT_EQ(fluorine_csr->neighbors.size(), 2u);
    EXPECT_EQ(Degree(*fluorine_csr, 0), 1u);
    EXPECT_EQ(Degree(*fluorine_csr, 1), 1u);
}

TEST(ConnectivityTest, ToleranceBoundaryAndZeroTolerance) {
    const auto* hydrogen = FindElement(1);
    ASSERT_NE(hydrogen, nullptr);
    const double cutoff = 2.0 * hydrogen->covalentRadiusBohr + 0.25;

    auto at_cutoff = Molecule::Create({Atom{"H", 1, 0.0}, Atom{"H", 1, 0.0}},
                                      {Vec3{0.0, 0.0, 0.0}, Vec3{cutoff, 0.0, 0.0}},
                                      0,
                                      1);
    ASSERT_TRUE(at_cutoff);
    auto bonded = BuildConnectivity(*at_cutoff, 0.25);
    ASSERT_TRUE(bonded);
    EXPECT_EQ(bonded->neighbors.size(), 2u);

    auto above_cutoff = Molecule::Create({Atom{"H", 1, 0.0}, Atom{"H", 1, 0.0}},
                                         {Vec3{0.0, 0.0, 0.0}, Vec3{cutoff + 1e-9, 0.0, 0.0}},
                                         0,
                                         1);
    ASSERT_TRUE(above_cutoff);
    auto unbonded = BuildConnectivity(*above_cutoff, 0.25);
    ASSERT_TRUE(unbonded);
    EXPECT_TRUE(unbonded->neighbors.empty());

    auto zero_tolerance = BuildConnectivity(*at_cutoff, 0.0);
    ASSERT_TRUE(zero_tolerance);
    EXPECT_TRUE(zero_tolerance->neighbors.empty());
}

TEST(ConnectivityTest, ZeroRadiusElementNeverBonds) {
    const auto* zero_radius = FindElement(97);
    ASSERT_NE(zero_radius, nullptr);
    ASSERT_DOUBLE_EQ(zero_radius->covalentRadiusBohr, 0.0);
    auto molecule =
        Molecule::Create({Atom{std::string(zero_radius->symbol), 97, 0.0}, Atom{"H", 1, 0.0}},
                         {Vec3{0.0, 0.0, 0.0}, Vec3{0.5, 0.0, 0.0}},
                         0,
                         1);
    ASSERT_TRUE(molecule);
    auto csr = BuildConnectivity(*molecule);
    ASSERT_TRUE(csr);
    ExpectValidCsrShape(*csr, 2);
    EXPECT_TRUE(csr->neighbors.empty());
}

TEST(ConnectivityTest, RejectsInvalidTolerance) {
    auto h2 = Molecule::Create(
        {Atom{"H", 1, 0.0}, Atom{"H", 1, 0.0}}, {Vec3{-0.4, 0.0, 0.0}, Vec3{0.4, 0.0, 0.0}}, 0, 1);
    ASSERT_TRUE(h2);
    for (double bad : {-1.0,
                       std::numeric_limits<double>::quiet_NaN(),
                       std::numeric_limits<double>::infinity(),
                       -std::numeric_limits<double>::infinity()})
    {
        auto csr = BuildConnectivity(*h2, bad);
        ASSERT_FALSE(csr);
        EXPECT_EQ(csr.error().code, ErrorCode::kInvalidArgument);
    }
    auto accepted = BuildConnectivity(*h2, 0.0);
    ASSERT_TRUE(accepted);
    ExpectValidCsrShape(*accepted, 2);
}

TEST(ConnectivityTest, ValidatesMalformedCsr) {
    ConnectivityCsr valid{{0, 1, 3, 4}, {1, 0, 2, 1}};
    auto ok = ValidateCsr(valid, 3);
    ASSERT_TRUE(ok);

    {
        ConnectivityCsr bad = valid;
        bad.offsets.pop_back();
        EXPECT_FALSE(ValidateCsr(bad, 3));
    }
    {
        ConnectivityCsr bad = valid;
        bad.offsets.front() = 1;
        EXPECT_FALSE(ValidateCsr(bad, 3));
    }
    {
        ConnectivityCsr bad = valid;
        bad.offsets.back() = 3;
        EXPECT_FALSE(ValidateCsr(bad, 3));
    }
    {
        ConnectivityCsr bad = valid;
        bad.offsets = {0, 3, 2, 4};
        EXPECT_FALSE(ValidateCsr(bad, 3));
    }
    {
        ConnectivityCsr bad = valid;
        bad.offsets = {0, 1, 3, 5};
        EXPECT_FALSE(ValidateCsr(bad, 3));
    }
    {
        ConnectivityCsr bad{{0, 1, 2}, {1, 3}};
        EXPECT_FALSE(ValidateCsr(bad, 2));
    }
    {
        ConnectivityCsr bad{{0, 1}, {0}};
        EXPECT_FALSE(ValidateCsr(bad, 1));
    }
    {
        ConnectivityCsr bad{{0, 2, 2, 3}, {2, 1, 0}};
        EXPECT_FALSE(ValidateCsr(bad, 3));
    }
    {
        ConnectivityCsr bad{{0, 2, 2, 3}, {1, 1, 0}};
        EXPECT_FALSE(ValidateCsr(bad, 3));
    }
    {
        ConnectivityCsr bad{{0, 1, 1, 2}, {1, 0}};
        EXPECT_FALSE(ValidateCsr(bad, 3));
    }
    {
        ConnectivityCsr bad = valid;
        EXPECT_FALSE(ValidateCsr(bad, 2));
    }
    EXPECT_EQ(ValidateCsr(ConnectivityCsr{{0}, {}}, 0).has_value(), true);
}

TEST(ConnectivityTest, DeterministicAndOrderInvariantEdgeCount) {
    auto input = Molecule::Create(
        {Atom{"O", 8, 0.0}, Atom{"H", 1, 0.0}, Atom{"H", 1, 0.0}},
        {Angstrom(0.0, 0.0, 0.0), Angstrom(0.9572, 0.0, 0.0), Angstrom(-0.245, 0.925, 0.0)},
        0,
        1);
    ASSERT_TRUE(input);
    auto canonical = Molecule::Create(
        input->Atoms(), input->CoordinatesBohr(), 0, 1, molecula::molecule::AtomOrder::kCanonical);
    ASSERT_TRUE(canonical);
    auto first = BuildConnectivity(*input, kDefaultConnectivityToleranceBohr);
    auto second = BuildConnectivity(*input, kDefaultConnectivityToleranceBohr);
    ASSERT_TRUE(first);
    ASSERT_TRUE(second);
    EXPECT_EQ(first->offsets, second->offsets);
    EXPECT_EQ(first->neighbors, second->neighbors);

    auto reordered = BuildConnectivity(*canonical);
    ASSERT_TRUE(reordered);
    EXPECT_EQ(reordered->neighbors.size(), first->neighbors.size());
    ExpectValidCsrShape(*reordered, canonical->AtomCount());
}

} // namespace
} // namespace molecula::connectivity
