#include "molecula/mass/mass_properties.hpp"

#include <cmath>
#include <gtest/gtest.h>
#include <limits>
#include <utility>
#include <vector>

using molecula::ErrorCode;
using molecula::molecule::Atom;
using molecula::molecule::Molecule;
using molecula::molecule::Vec3;

namespace molecula::mass {
namespace {

Result<Molecule> MakeWater() {
    return Molecule::Create({Atom{"O", 8, 16.0}, Atom{"H", 1, 1.0}, Atom{"H", 1, 1.0}},
                            {Vec3{0.0, 0.0, 0.0}, Vec3{1.4, 0.0, 0.0}, Vec3{-0.5, 1.3, 0.0}},
                            0,
                            1);
}

TEST(MassPropertiesTest, WaterCentreInertiaAndPrincipalFrame) {
    auto molecule = MakeWater();
    ASSERT_TRUE(molecule);
    auto properties = ComputeMassProperties(*molecule);
    ASSERT_TRUE(properties);

    EXPECT_DOUBLE_EQ(properties->totalMass, 18.0);
    EXPECT_NEAR(properties->centerOfMass[0], 0.9 / 18.0, 1e-14);
    EXPECT_NEAR(properties->centerOfMass[1], 1.3 / 18.0, 1e-14);
    EXPECT_DOUBLE_EQ(properties->centerOfMass[2], 0.0);

    const auto& inertia = properties->inertiaTensor;
    EXPECT_NEAR(inertia(2, 2), inertia(0, 0) + inertia(1, 1), 1e-12);
    EXPECT_DOUBLE_EQ(inertia(0, 2), 0.0);
    EXPECT_DOUBLE_EQ(inertia(1, 2), 0.0);
    EXPECT_FALSE(properties->isLinear);
    EXPECT_GT(properties->principalMoments[0], 0.0);
    EXPECT_GE(properties->principalMoments[0], properties->principalMoments[1]);
    EXPECT_GE(properties->principalMoments[1], properties->principalMoments[2]);
    EXPECT_GT(properties->principalMoments[2], 0.0);

    const Eigen::Matrix3d reconstructed = properties->principalAxes *
                                          properties->principalMoments.asDiagonal() *
                                          properties->principalAxes.transpose();
    EXPECT_TRUE(reconstructed.isApprox(inertia, 1e-12));
    EXPECT_TRUE((properties->principalAxes.transpose() * properties->principalAxes)
                    .isApprox(Eigen::Matrix3d::Identity(), 1e-12));
}

TEST(MassPropertiesTest, LinearCarbonDioxide) {
    auto molecule =
        Molecule::Create({Atom{"C", 6, 12.0}, Atom{"O", 8, 16.0}, Atom{"O", 8, 16.0}},
                         {Vec3{0.0, 0.0, 0.0}, Vec3{-1.16, 0.0, 0.0}, Vec3{1.16, 0.0, 0.0}},
                         0,
                         1);
    ASSERT_TRUE(molecule);
    auto properties = ComputeMassProperties(*molecule);
    ASSERT_TRUE(properties);

    EXPECT_DOUBLE_EQ(properties->totalMass, 44.0);
    EXPECT_DOUBLE_EQ(properties->centerOfMass[0], 0.0);
    EXPECT_DOUBLE_EQ(properties->centerOfMass[1], 0.0);
    EXPECT_DOUBLE_EQ(properties->centerOfMass[2], 0.0);
    EXPECT_TRUE(properties->isLinear);
    EXPECT_NEAR(properties->principalMoments[2], 0.0, 1e-12);
    EXPECT_NEAR(properties->principalMoments[0], 2.0 * 16.0 * 1.16 * 1.16, 1e-12);
    EXPECT_NEAR(properties->principalMoments[1], 2.0 * 16.0 * 1.16 * 1.16, 1e-12);
    EXPECT_GE(properties->principalMoments[0], properties->principalMoments[1]);
    EXPECT_GE(properties->principalMoments[1], properties->principalMoments[2]);
}

TEST(MassPropertiesTest, OneAtomHasZeroMomentsAndIsNotLinear) {
    auto molecule = Molecule::Create({Atom{"O", 8, 16.0}}, {Vec3{1.0, 2.0, 3.0}}, 0, 1);
    ASSERT_TRUE(molecule);
    auto properties = ComputeMassProperties(*molecule);
    ASSERT_TRUE(properties);

    EXPECT_DOUBLE_EQ(properties->totalMass, 16.0);
    EXPECT_NEAR(properties->centerOfMass[0], 1.0, 1e-14);
    EXPECT_NEAR(properties->centerOfMass[1], 2.0, 1e-14);
    EXPECT_NEAR(properties->centerOfMass[2], 3.0, 1e-14);
    EXPECT_TRUE(properties->inertiaTensor.isZero(0.0));
    EXPECT_TRUE(properties->principalMoments.isZero(0.0));
    EXPECT_FALSE(properties->isLinear);
    EXPECT_TRUE((properties->principalAxes.transpose() * properties->principalAxes)
                    .isApprox(Eigen::Matrix3d::Identity(), 1e-12));
}

TEST(MassPropertiesTest, NuclearRepulsionAnchors) {
    auto h2 = Molecule::Create(
        {Atom{"H", 1, 0.0}, Atom{"H", 1, 0.0}}, {Vec3{-0.7, 0.0, 0.0}, Vec3{0.7, 0.0, 0.0}}, 0, 1);
    ASSERT_TRUE(h2);
    auto repulsion = NuclearRepulsionEnergy(*h2);
    ASSERT_TRUE(repulsion);
    EXPECT_DOUBLE_EQ(*repulsion, 1.0 / 1.4);

    auto one_atom = Molecule::Create({Atom{"He", 2, 0.0}}, {Vec3{0.0, 0.0, 0.0}}, 0, 1);
    ASSERT_TRUE(one_atom);
    auto zero = NuclearRepulsionEnergy(*one_atom);
    ASSERT_TRUE(zero);
    EXPECT_DOUBLE_EQ(*zero, 0.0);

    auto water = MakeWater();
    ASSERT_TRUE(water);
    auto water_repulsion = NuclearRepulsionEnergy(*water);
    ASSERT_TRUE(water_repulsion);
    const double expected = 8.0 / 1.4 + 8.0 / std::hypot(-0.5, 1.3) + 1.0 / std::hypot(1.9, 1.3);
    EXPECT_NEAR(*water_repulsion, expected, 1e-12);
}

TEST(MassPropertiesTest, TranslationAndRotationInvariance) {
    auto molecule = MakeWater();
    ASSERT_TRUE(molecule);
    auto base = ComputeMassProperties(*molecule);
    ASSERT_TRUE(base);

    const Eigen::Vector3d shift(1.2, -0.7, 2.0);
    std::vector<Vec3> translated;
    for (const auto& p : molecule->CoordinatesBohr())
    {
        translated.push_back(Vec3{p[0] + shift[0], p[1] + shift[1], p[2] + shift[2]});
    }
    auto translated_molecule = Molecule::Create(molecule->Atoms(), translated, 0, 1);
    ASSERT_TRUE(translated_molecule);
    auto shifted = ComputeMassProperties(*translated_molecule);
    ASSERT_TRUE(shifted);
    EXPECT_TRUE((shifted->centerOfMass - base->centerOfMass - shift).isZero(1e-12));
    EXPECT_TRUE(shifted->inertiaTensor.isApprox(base->inertiaTensor, 1e-12));
    EXPECT_TRUE(shifted->principalMoments.isApprox(base->principalMoments, 1e-12));

    const double angle = 0.7;
    const double c = std::cos(angle);
    const double s = std::sin(angle);
    const Eigen::Matrix3d rotation =
        (Eigen::Matrix3d() << c, -s, 0.0, s, c, 0.0, 0.0, 0.0, 1.0).finished();
    std::vector<Vec3> rotated;
    for (const auto& p : molecule->CoordinatesBohr())
    {
        const Eigen::Vector3d q = rotation * Eigen::Vector3d(p[0], p[1], p[2]);
        rotated.push_back(Vec3{q[0], q[1], q[2]});
    }
    auto rotated_molecule = Molecule::Create(molecule->Atoms(), rotated, 0, 1);
    ASSERT_TRUE(rotated_molecule);
    auto rotated_properties = ComputeMassProperties(*rotated_molecule);
    ASSERT_TRUE(rotated_properties);
    EXPECT_TRUE((rotated_properties->centerOfMass - rotation * base->centerOfMass).isZero(1e-12));
    EXPECT_TRUE(rotated_properties->principalMoments.isApprox(base->principalMoments, 1e-12));
    EXPECT_TRUE(rotated_properties->inertiaTensor.isApprox(
        rotation * base->inertiaTensor * rotation.transpose(), 1e-12));
    EXPECT_FALSE(rotated_properties->isLinear);
}

TEST(MassPropertiesTest, AtomPermutationInvariance) {
    auto molecule = MakeWater();
    ASSERT_TRUE(molecule);
    auto base = ComputeMassProperties(*molecule);
    ASSERT_TRUE(base);

    std::vector<Atom> atoms = molecule->Atoms();
    std::vector<Vec3> coords = molecule->CoordinatesBohr();
    std::swap(atoms[0], atoms[2]);
    std::swap(coords[0], coords[2]);
    auto permuted = Molecule::Create(std::move(atoms), std::move(coords), 0, 1);
    ASSERT_TRUE(permuted);
    auto permuted_properties = ComputeMassProperties(*permuted);
    ASSERT_TRUE(permuted_properties);
    EXPECT_TRUE((permuted_properties->centerOfMass - base->centerOfMass).isZero(1e-12));
    EXPECT_TRUE(permuted_properties->principalMoments.isApprox(base->principalMoments, 1e-12));
    EXPECT_FALSE(permuted_properties->isLinear);

    auto base_repulsion = NuclearRepulsionEnergy(*molecule);
    auto permuted_repulsion = NuclearRepulsionEnergy(*permuted);
    ASSERT_TRUE(base_repulsion);
    ASSERT_TRUE(permuted_repulsion);
    EXPECT_DOUBLE_EQ(*base_repulsion, *permuted_repulsion);
}

TEST(MassPropertiesTest, RejectsInvalidLinearityThreshold) {
    auto molecule = MakeWater();
    ASSERT_TRUE(molecule);
    for (double bad : {-1.0,
                       std::numeric_limits<double>::quiet_NaN(),
                       std::numeric_limits<double>::infinity(),
                       -std::numeric_limits<double>::infinity(),
                       1.0,
                       1.5})
    {
        auto properties = ComputeMassProperties(*molecule, bad);
        ASSERT_FALSE(properties);
        EXPECT_EQ(properties.error().code, ErrorCode::kInvalidArgument);
    }

    auto zero_threshold = ComputeMassProperties(*molecule, 0.0);
    ASSERT_TRUE(zero_threshold);
    EXPECT_FALSE(zero_threshold->isLinear);
}

TEST(MassPropertiesTest, MassAndInertiaScaleWithLength) {
    auto small = Molecule::Create(
        {Atom{"H", 1, 0.0}, Atom{"H", 1, 0.0}}, {Vec3{-0.7, 0.0, 0.0}, Vec3{0.7, 0.0, 0.0}}, 0, 1);
    auto large = Molecule::Create(
        {Atom{"H", 1, 0.0}, Atom{"H", 1, 0.0}}, {Vec3{-1.4, 0.0, 0.0}, Vec3{1.4, 0.0, 0.0}}, 0, 1);
    ASSERT_TRUE(small);
    ASSERT_TRUE(large);
    auto small_properties = ComputeMassProperties(*small);
    auto large_properties = ComputeMassProperties(*large);
    ASSERT_TRUE(small_properties);
    ASSERT_TRUE(large_properties);

    const auto* hydrogen = molecula::molecule::FindElement(1);
    ASSERT_NE(hydrogen, nullptr);
    EXPECT_DOUBLE_EQ(small_properties->totalMass, 2.0 * hydrogen->mostAbundantIsotopeMass);
    EXPECT_DOUBLE_EQ(small_properties->totalMass, large_properties->totalMass);
    EXPECT_TRUE(large_properties->principalMoments.isApprox(
        4.0 * small_properties->principalMoments, 1e-12));
    auto small_repulsion = NuclearRepulsionEnergy(*small);
    auto large_repulsion = NuclearRepulsionEnergy(*large);
    ASSERT_TRUE(small_repulsion);
    ASSERT_TRUE(large_repulsion);
    EXPECT_DOUBLE_EQ(*large_repulsion, 0.5 * *small_repulsion);
}

TEST(MassPropertiesTest, RejectsOverflowingRepulsionDistance) {
    auto molecule = Molecule::Create({Atom{"H", 1, 0.0}, Atom{"H", 1, 0.0}},
                                     {Vec3{-1e200, 0.0, 0.0}, Vec3{1e200, 0.0, 0.0}},
                                     0,
                                     1);
    ASSERT_TRUE(molecule);
    auto repulsion = NuclearRepulsionEnergy(*molecule);
    ASSERT_FALSE(repulsion);
    EXPECT_EQ(repulsion.error().code, ErrorCode::kNumericalFailure);
}

TEST(MassPropertiesTest, RejectsOverflowingMassProperties) {
    auto molecule = Molecule::Create({Atom{"H", 1, 1e200}, Atom{"H", 1, 1e200}},
                                     {Vec3{-1e100, 0.0, 0.0}, Vec3{1e100, 0.0, 0.0}},
                                     0,
                                     1);
    ASSERT_TRUE(molecule);
    auto properties = ComputeMassProperties(*molecule);
    ASSERT_FALSE(properties);
    EXPECT_EQ(properties.error().code, ErrorCode::kNumericalFailure);
}

} // namespace
} // namespace molecula::mass
