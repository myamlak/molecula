#include "molecula/molecule/molecule.hpp"

#include <gtest/gtest.h>
#include <limits>
#include <vector>

using molecula::molecule::Atom;
using molecula::molecule::AtomOrder;
using molecula::molecule::Molecule;
using molecula::molecule::Vec3;

TEST(Molecule, PreservesInputOrderByDefault) {
    auto mol = Molecule::Create({Atom{"O", 8, 0.0}, Atom{"H", 1, 0.0}, Atom{"H", 1, 0.0}},
                                {Vec3{0.0, 0.0, 0.0}, Vec3{1.4, 0.0, 0.0}, Vec3{-1.4, 0.0, 0.0}},
                                0,
                                1);
    ASSERT_TRUE(mol);
    EXPECT_EQ(mol->Atoms()[0].symbol, "O");
    EXPECT_EQ(mol->Atoms()[1].symbol, "H");
    EXPECT_EQ(mol->InputToStorage(), (std::vector<std::size_t>{0, 1, 2}));
    EXPECT_EQ(mol->StorageToInput(), (std::vector<std::size_t>{0, 1, 2}));
    EXPECT_EQ(mol->ElectronCount(), 10);
}

TEST(Molecule, CanonicalModeReturnsBothIndexMaps) {
    auto mol = Molecule::Create({Atom{"O", 8, 0.0}, Atom{"H", 1, 0.0}, Atom{"H", 1, 0.0}},
                                {Vec3{1.0, 0.0, 0.0}, Vec3{2.0, 0.0, 0.0}, Vec3{0.0, 0.0, 0.0}},
                                0,
                                1,
                                AtomOrder::kCanonical);
    ASSERT_TRUE(mol);
    EXPECT_EQ(mol->Atoms()[0].atomicNumber, 1);
    EXPECT_EQ(mol->Atoms()[1].atomicNumber, 1);
    EXPECT_EQ(mol->Atoms()[2].atomicNumber, 8);
    EXPECT_EQ(mol->StorageToInput(), (std::vector<std::size_t>{2, 1, 0}));
    EXPECT_EQ(mol->InputToStorage(), (std::vector<std::size_t>{2, 1, 0}));
    EXPECT_DOUBLE_EQ(mol->CoordinatesBohr()[0][0], 0.0);
}

TEST(Molecule, RejectsNonFiniteCoordinatesBeforeOrdering) {
    for (double bad : {std::numeric_limits<double>::quiet_NaN(),
                       std::numeric_limits<double>::infinity(),
                       -std::numeric_limits<double>::infinity()})
    {
        auto mol = Molecule::Create(
            {Atom{"H", 1, 0.0}}, {Vec3{bad, 0.0, 0.0}}, 0, 1, AtomOrder::kCanonical);
        EXPECT_FALSE(mol);
        EXPECT_EQ(mol.error().code, molecula::ErrorCode::kInvalidArgument);
    }
}

TEST(Molecule, ZeroMassDefaultsButNegativeAndNonFiniteMassesRefuse) {
    auto defaultMass = Molecule::Create({Atom{"H", 1, 0.0}}, {Vec3{0.0, 0.0, 0.0}}, 0, 1);
    ASSERT_TRUE(defaultMass);
    EXPECT_DOUBLE_EQ(defaultMass->Atoms()[0].isotopicMass, 1.0078250321);

    for (double bad :
         {-1.0, std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()})
    {
        auto mol = Molecule::Create({Atom{"H", 1, bad}}, {Vec3{0.0, 0.0, 0.0}}, 0, 1);
        EXPECT_FALSE(mol);
    }
}

TEST(Molecule, RejectsCoincidentAtoms) {
    auto mol = Molecule::Create(
        {Atom{"H", 1, 0.0}, Atom{"H", 1, 0.0}}, {Vec3{0.0, 0.0, 0.0}, Vec3{0.0, 0.0, 0.0}}, 0, 1);
    EXPECT_FALSE(mol);
}
