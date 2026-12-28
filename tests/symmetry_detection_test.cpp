// Point-group detection against the exact-symmetry regression corpus.
#include "molecula/symmetry/detection.hpp"
#include "molecula/symmetry/point_group.hpp"
#include "molecula/symmetry/point_group_name.hpp"
#include "symmetry_corpus.hpp"
#include "symmetry_large_molecules.hpp"

#include <Eigen/Geometry>
#include <cmath>
#include <cstddef>
#include <gtest/gtest.h>
#include <limits>
#include <numbers>
#include <string>
#include <utility>
#include <vector>

namespace molecula::symmetry {
namespace {

using MakeFn = Result<molecula::molecule::Molecule> (*)();

struct CorpusCase {
    const char* name;
    MakeFn make;
    PointGroupName expectedGroup;
    PointGroup expectedComputational;
};

const CorpusCase kCorpus[] = {
    {"Water", testing::MakeWater, PointGroupName::kC2v, PointGroup::kC2v},
    {"Ethene", testing::MakeEthene, PointGroupName::kD2h, PointGroup::kD2h},
    {"Benzene", testing::MakeBenzene, PointGroupName::kD6h, PointGroup::kD2h},
    {"Ammonia", testing::MakeAmmonia, PointGroupName::kC3v, PointGroup::kCs},
    {"Methane", testing::MakeMethane, PointGroupName::kTd, PointGroup::kD2h},
    {"Sulfur hexafluoride", testing::MakeSulfurHexafluoride, PointGroupName::kOh, PointGroup::kD2h},
    {"Carbon dioxide", testing::MakeCarbonDioxide, PointGroupName::kDInfH, PointGroup::kD2h},
    {"Hydrogen fluoride", testing::MakeHydrogenFluoride, PointGroupName::kCInfV, PointGroup::kC2v},
    {"Twisted hydrogen peroxide",
     testing::MakeTwistedHydrogenPeroxide,
     PointGroupName::kC2,
     PointGroup::kC2},
    {"trans-diazene", testing::MakeTransDiazene, PointGroupName::kC2h, PointGroup::kC2h},
    {"Allene", testing::MakeAllene, PointGroupName::kD2d, PointGroup::kD2},
    {"meso-CHFCl-CHFCl", testing::MakeMesoDifluoroethane, PointGroupName::kCi, PointGroup::kCi},
    {"Hypofluorous acid", testing::MakeHypofluorousAcid, PointGroupName::kCs, PointGroup::kCs},
    {"Eclipsed ethane", testing::MakeEclipsedEthane, PointGroupName::kD3h, PointGroup::kC2v},
    {"Staggered ethane", testing::MakeStaggeredEthane, PointGroupName::kD3d, PointGroup::kC2h},
    {"S8 crown", testing::MakeS8Crown, PointGroupName::kD4d, PointGroup::kD2},
    {"Generic asymmetric", testing::MakeGenericC1, PointGroupName::kC1, PointGroup::kC1},
    {"D2 synthetic", testing::MakeD2Synthetic, PointGroupName::kD2, PointGroup::kD2},
    {"S4 synthetic", testing::MakeS4Synthetic, PointGroupName::kS4, PointGroup::kC2},
    {"S6 synthetic", testing::MakeS6Synthetic, PointGroupName::kS6, PointGroup::kCi},
    {"S8 synthetic", testing::MakeS8Synthetic, PointGroupName::kS8, PointGroup::kC2},
    {"D5d synthetic", testing::MakeD5dSynthetic, PointGroupName::kD5d, PointGroup::kC2h},
    {"T synthetic", testing::MakeTSynthetic, PointGroupName::kT, PointGroup::kD2},
    {"Th synthetic", testing::MakeThSynthetic, PointGroupName::kTh, PointGroup::kD2h},
};

// Rebuilds a molecule from its coordinates with a small deterministic
// perturbation applied (Molecule is immutable, so perturbation goes through
// Create).
Result<molecula::molecule::Molecule> Perturb(const molecula::molecule::Molecule& molecule,
                                             double magnitude) {
    const auto& source = molecule.CoordinatesBohr();
    std::vector<molecula::molecule::Vec3> coordinates(molecule.AtomCount());

    for (std::size_t i = 0; i < molecule.AtomCount(); ++i)
    {
        for (std::size_t d = 0; d < 3; ++d)
        {
            // Cast before subtracting: (i + d) % 3 is unsigned, so -1 would
            // underflow to SIZE_MAX and shift atoms by ~1e16 Bohr.
            const double shift = magnitude * static_cast<double>(static_cast<int>((i + d) % 3) - 1);
            coordinates[i][d] = source[i][d] + shift;
        }
    }

    return molecula::molecule::Molecule::Create(
        molecule.Atoms(), std::move(coordinates), molecule.Charge(), molecule.Multiplicity());
}

Result<molecula::molecule::Molecule> MakeS10Synthetic() {
    constexpr double kInnerRadius = 1.0;
    constexpr double kOuterRadius = 1.6;
    constexpr double kPhaseDegrees = 35.0;
    constexpr double kZ = 0.4;
    constexpr int kPointCount = 10;
    constexpr double kStepDegrees = 36.0;
    std::vector<molecula::molecule::Atom> atoms;
    std::vector<molecula::molecule::Vec3> coordinates;

    for (int orbit = 0; orbit < 2; ++orbit)
    {
        const double radius = orbit == 0 ? kInnerRadius : kOuterRadius;
        const double phase0 = kPhaseDegrees + (orbit == 0 ? 0.0 : 0.5 * kStepDegrees);

        for (int k = 0; k < kPointCount; ++k)
        {
            const double theta =
                (phase0 + static_cast<double>(k) * kStepDegrees) * std::numbers::pi / 180.0;
            const double z = (k % 2 == 0) ? kZ : -kZ;
            coordinates.push_back(
                molecula::molecule::Vec3{radius * std::cos(theta), radius * std::sin(theta), z});
            atoms.push_back(molecula::molecule::Atom{"H", 1, 0.0});
        }
    }

    return molecula::molecule::Molecule::Create(std::move(atoms), std::move(coordinates), 0, 1);
}

TEST(DetectionTest, CorpusGroupsAndReductions) {
    for (const auto& testCase : kCorpus)
    {
        SCOPED_TRACE(testCase.name);
        const auto molecule = testCase.make();
        ASSERT_TRUE(molecule.has_value()) << molecule.error().message;
        const auto detected = DetectPointGroup(*molecule);
        ASSERT_TRUE(detected.has_value()) << detected.error().message;
        EXPECT_EQ(detected->group, testCase.expectedGroup)
            << "detected " << ToString(detected->group) << ", expected "
            << ToString(testCase.expectedGroup);
        EXPECT_EQ(detected->computational, testCase.expectedComputational);
        EXPECT_EQ(detected->computational, LargestAbelianSubgroup(detected->group));
    }
}

TEST(DetectionTest, BuckminsterfullereneIsIh) {
    const auto molecule = molecula::molecule::testing::MakeBuckminsterfullerene();
    ASSERT_TRUE(molecule.has_value()) << molecule.error().message;
    const auto detected = DetectPointGroup(*molecule);
    ASSERT_TRUE(detected.has_value()) << detected.error().message;
    EXPECT_EQ(detected->group, PointGroupName::kIh);
    EXPECT_EQ(detected->computational, PointGroup::kD2h);
}

TEST(DetectionTest, ElementsIncludeGenerators) {
    // Benzene D6h: identity, inversion, a C6, mirrors, and the S6.
    const auto molecule = testing::MakeBenzene();
    ASSERT_TRUE(molecule.has_value());
    const auto detected = DetectPointGroup(*molecule);
    ASSERT_TRUE(detected.has_value()) << detected.error().message;
    const SymmetryAnalysis& analysis = *detected;
    bool hasIdentity = false;
    bool hasInversion = false;
    bool hasC6 = false;
    bool hasMirror = false;
    bool hasS6 = false;

    for (const auto& element : analysis.elements)
    {
        hasIdentity = hasIdentity || element.kind == OperationKind::kIdentity;
        hasInversion = hasInversion || element.kind == OperationKind::kInversion;
        hasC6 = hasC6 || (element.kind == OperationKind::kRotation && element.order == 6);
        hasMirror = hasMirror || element.kind == OperationKind::kSigma;
        hasS6 = hasS6 || (element.kind == OperationKind::kImproper && element.order == 6);
    }

    EXPECT_TRUE(hasIdentity);
    EXPECT_TRUE(hasInversion);
    EXPECT_TRUE(hasC6);
    EXPECT_TRUE(hasMirror);
    EXPECT_TRUE(hasS6);
    // Every recorded element must actually map the molecule onto itself.
    const auto& coords = molecule->CoordinatesBohr();
    const auto& atoms = molecule->Atoms();

    for (const auto& element : analysis.elements)
    {
        if (element.kind == OperationKind::kIdentity)
        {
            continue;
        }

        Eigen::Matrix3d transform;

        if (element.kind == OperationKind::kInversion)
        {
            transform = -Eigen::Matrix3d::Identity();
        } else
        {
            const Eigen::Matrix3d rotation =
                Eigen::AngleAxisd(2.0 * std::numbers::pi / static_cast<double>(element.order),
                                  element.axis)
                    .toRotationMatrix();
            transform =
                element.kind == OperationKind::kSigma
                    ? Eigen::Matrix3d::Identity() - 2.0 * element.axis * element.axis.transpose()
                    : rotation;

            if (element.kind == OperationKind::kImproper)
            {
                transform =
                    (Eigen::Matrix3d::Identity() - 2.0 * element.axis * element.axis.transpose()) *
                    rotation;
            }
        }

        for (std::size_t i = 0; i < molecule->AtomCount(); ++i)
        {
            const Eigen::Vector3d p(coords[i][0], coords[i][1], coords[i][2]);
            const Eigen::Vector3d q = transform * p;
            bool found = false;

            for (std::size_t j = 0; j < molecule->AtomCount(); ++j)
            {
                if (atoms[j].atomicNumber != atoms[i].atomicNumber)
                {
                    continue;
                }

                const Eigen::Vector3d c(coords[j][0], coords[j][1], coords[j][2]);

                if ((q - c).norm() <= 1e-4)
                {
                    found = true;
                    break;
                }
            }

            EXPECT_TRUE(found) << "element does not map the molecule onto itself";
        }
    }
}

TEST(DetectionTest, PerturbationWithinToleranceStillDetected) {
    // 1e-3 Bohr noise needs a tolerance that absorbs it; the strict default
    // deliberately falls back to C1 (documented misdetection hazard for
    // near-symmetric geometries).
    const auto molecule = testing::MakeBenzene();
    ASSERT_TRUE(molecule.has_value());
    const auto perturbed = Perturb(*molecule, 1e-3);
    ASSERT_TRUE(perturbed.has_value()) << perturbed.error().message;
    const auto strict = DetectPointGroup(*perturbed);
    ASSERT_TRUE(strict.has_value());
    EXPECT_EQ(strict->group, PointGroupName::kC1);
    DetectOptions loose;
    loose.positionToleranceBohr = 0.01;
    const auto detected = DetectPointGroup(*perturbed, loose);
    ASSERT_TRUE(detected.has_value());
    EXPECT_EQ(detected->group, PointGroupName::kD6h);
}

TEST(DetectionTest, LargePerturbationFallsBackToC1) {
    // Methane (4 atoms, non-planar) with a large perturbation: no symmetry
    // survives. A triatomic would stay at least Cs - any three points define
    // a plane, and the in-plane mirror always maps them onto themselves.
    const auto molecule = testing::MakeMethane();
    ASSERT_TRUE(molecule.has_value());
    const auto perturbed = Perturb(*molecule, 0.5);
    ASSERT_TRUE(perturbed.has_value()) << perturbed.error().message;
    const auto detected = DetectPointGroup(*perturbed);
    ASSERT_TRUE(detected.has_value());
    EXPECT_EQ(detected->group, PointGroupName::kC1);
}

TEST(DetectionTest, SingleAtomIsC1) {
    auto molecule = molecula::molecule::Molecule::Create(
        {molecula::molecule::Atom{"He", 2, 0.0}}, {molecula::molecule::Vec3{1.0, 2.0, 3.0}}, 0, 1);
    ASSERT_TRUE(molecule.has_value());
    const auto detected = DetectPointGroup(*molecule);
    ASSERT_TRUE(detected.has_value()) << detected.error().message;
    EXPECT_EQ(detected->group, PointGroupName::kC1);
    EXPECT_EQ(detected->elements.size(), 1u);
    EXPECT_EQ(detected->sourceGeometryOrder.size(), 1u);
    EXPECT_EQ(detected->sourceGeometryOrder[0].atomicNumber, 2);
    EXPECT_DOUBLE_EQ(detected->sourceGeometryOrder[0].coordinatesBohr[0], 1.0);
}

TEST(DetectionTest, NearAxisAtomsKeepTheGroupUnderNoise) {
    // Atoms close to a symmetry axis make the FITTED rotation angle
    // inherit the position noise amplified by 1/r - a fixed 1e-4 rad angle
    // tolerance then silently under-detects to a lower group even though
    // the position tolerance accepts the fits. The derived tolerance
    // (2 * positionTolerance / min atom-to-axis radius) must keep the
    // group. Synthetic D2h: two atoms on the z axis (1.0 Bohr out) and two
    // at radius 0.02 Bohr about it; the C2(z) / C2(y) / inversion fits
    // move the near-axis pair, whose 2.5e-5 Bohr noise gives an angle
    // error of ~1.25e-3 rad - far over the fixed 1e-4, well under the
    // derived 2 * 1e-4 / 0.02 = 1e-2.
    constexpr double kAxisRadius = 0.02;
    const std::vector<molecula::molecule::Vec3> coordinates = {
        {0.0, 0.0, 1.0}, {0.0, 0.0, -1.0}, {kAxisRadius, 0.0, 0.0}, {-kAxisRadius, 0.0, 0.0}};
    const std::vector<molecula::molecule::Atom> atoms = {
        molecula::molecule::Atom{"H", 1, 0.0},
        molecula::molecule::Atom{"H", 1, 0.0},
        molecula::molecule::Atom{"H", 1, 0.0},
        molecula::molecule::Atom{"H", 1, 0.0},
    };
    auto exact = molecula::molecule::Molecule::Create(atoms, coordinates, 0, 1);
    ASSERT_TRUE(exact.has_value());
    const auto exactDetected = DetectPointGroup(*exact);
    ASSERT_TRUE(exactDetected.has_value());
    EXPECT_EQ(exactDetected->group, PointGroupName::kD2h);

    // Perturbation within the default position tolerance (2.5e-5 of 1e-4
    // per coordinate): with the fixed angle tolerance the C2(z) / C2(y) /
    // inversion fits (angle error ~1.25e-3 rad) fail classification and
    // the molecule degrades to C2h; the derived tolerance keeps D2h.
    const auto noisy = Perturb(*exact, 2.5e-5);
    ASSERT_TRUE(noisy.has_value()) << noisy.error().message;
    const auto noisyDetected = DetectPointGroup(*noisy);
    ASSERT_TRUE(noisyDetected.has_value());
    EXPECT_EQ(noisyDetected->group, PointGroupName::kD2h);
}

TEST(DetectionTest, InvalidOptionsAndMalformedMoleculeAreRejected) {
    const auto water = testing::MakeWater();
    ASSERT_TRUE(water.has_value());

    for (const double bad : {0.0,
                             -1.0,
                             std::numeric_limits<double>::quiet_NaN(),
                             std::numeric_limits<double>::infinity(),
                             -std::numeric_limits<double>::infinity()})
    {
        DetectOptions options;
        options.positionToleranceBohr = bad;
        const auto rejected = DetectPointGroup(*water, options);
        ASSERT_FALSE(rejected.has_value()) << "accepted position tolerance " << bad;
        EXPECT_EQ(rejected.error().code, ErrorCode::kInvalidArgument);
    }

    for (const double bad : {-0.1,
                             -1.0,
                             std::numeric_limits<double>::quiet_NaN(),
                             std::numeric_limits<double>::infinity(),
                             -std::numeric_limits<double>::infinity(),
                             1.0,
                             1.5})
    {
        DetectOptions options;
        options.linearRatio = bad;
        const auto rejected = DetectPointGroup(*water, options);
        ASSERT_FALSE(rejected.has_value()) << "accepted linear ratio " << bad;
        EXPECT_EQ(rejected.error().code, ErrorCode::kInvalidArgument);
    }

    DetectOptions valid;
    valid.positionToleranceBohr = 1e-3;
    valid.linearRatio = 0.0;
    const auto accepted = DetectPointGroup(*water, valid);
    ASSERT_TRUE(accepted.has_value()) << accepted.error().message;
    EXPECT_DOUBLE_EQ(accepted->positionToleranceBohr, 1e-3);
}

TEST(DetectionTest, AnalysisCarriesTheExactSourceGeometryAndOrder) {
    const auto water = testing::MakeWater();
    ASSERT_TRUE(water.has_value());
    const auto detected = DetectPointGroup(*water);
    ASSERT_TRUE(detected.has_value());
    ASSERT_EQ(detected->sourceGeometryOrder.size(), water->AtomCount());

    for (std::size_t i = 0; i < water->AtomCount(); ++i)
    {
        EXPECT_EQ(detected->sourceGeometryOrder[i].atomicNumber, water->Atoms()[i].atomicNumber);
        for (std::size_t d = 0; d < 3; ++d)
        {
            EXPECT_DOUBLE_EQ(detected->sourceGeometryOrder[i].coordinatesBohr[d],
                             water->CoordinatesBohr()[i][d]);
        }
    }

    // Single-atom and linear early-return paths also carry the snapshot.
    auto single = molecula::molecule::Molecule::Create(
        {molecula::molecule::Atom{"H", 1, 0.0}}, {molecula::molecule::Vec3{0.0, 0.0, 0.0}}, 0, 1);
    ASSERT_TRUE(single.has_value());
    const auto singleAnalysis = DetectPointGroup(*single);
    ASSERT_TRUE(singleAnalysis.has_value());
    EXPECT_EQ(singleAnalysis->sourceGeometryOrder.size(), 1u);

    const auto hydrogenFluoride = testing::MakeHydrogenFluoride();
    ASSERT_TRUE(hydrogenFluoride.has_value());
    const auto linearAnalysis = DetectPointGroup(*hydrogenFluoride);
    ASSERT_TRUE(linearAnalysis.has_value());
    EXPECT_EQ(linearAnalysis->group, PointGroupName::kCInfV);
    EXPECT_EQ(linearAnalysis->sourceGeometryOrder.size(), hydrogenFluoride->AtomCount());
}

TEST(DetectionTest, HigherImproperRotationsAreNamedOrRefused) {
    const auto s8 = testing::MakeS8Synthetic();
    ASSERT_TRUE(s8.has_value());
    const auto s8Analysis = DetectPointGroup(*s8);
    ASSERT_TRUE(s8Analysis.has_value());
    EXPECT_EQ(s8Analysis->group, PointGroupName::kS8);
    bool hasS8 = false;

    for (const auto& element : s8Analysis->elements)
    {
        hasS8 = hasS8 || (element.kind == OperationKind::kImproper && element.order == 8);
    }

    EXPECT_TRUE(hasS8);

    // D5d needs S10; it is detected in full and records the S10 element.
    const auto d5d = testing::MakeD5dSynthetic();
    ASSERT_TRUE(d5d.has_value()) << d5d.error().message;
    const auto d5dAnalysis = DetectPointGroup(*d5d);
    ASSERT_TRUE(d5dAnalysis.has_value()) << d5dAnalysis.error().message;
    EXPECT_EQ(d5dAnalysis->group, PointGroupName::kD5d);
    EXPECT_EQ(d5dAnalysis->computational, PointGroup::kC2h);
    bool hasS10 = false;

    for (const auto& element : d5dAnalysis->elements)
    {
        hasS10 = hasS10 || (element.kind == OperationKind::kImproper && element.order == 10);
    }

    EXPECT_TRUE(hasS10);

    // A pure S10 orbit has no supported group name: it is refused with
    // kUnsupported instead of being silently named by a subgroup.
    const auto s10 = MakeS10Synthetic();
    ASSERT_TRUE(s10.has_value());
    const auto s10Analysis = DetectPointGroup(*s10);
    ASSERT_FALSE(s10Analysis.has_value());
    EXPECT_EQ(s10Analysis.error().code, ErrorCode::kUnsupported);
    EXPECT_NE(s10Analysis.error().message.find("S10"), std::string::npos);
}

TEST(DetectionTest, PermutationEnumerationCapIsNamedAndBounded) {
    EXPECT_EQ(kMaxPermutationCandidates, 256u);

    // A regular 300-gon has 600 automorphisms. The cap stops the search at
    // 256 candidates without refusing the detection; each candidate can
    // contribute at most a proper and an improper fit, so the recorded
    // element count stays below the full 600-element group.
    constexpr std::size_t kCount = 300;
    std::vector<molecula::molecule::Atom> atoms;
    std::vector<molecula::molecule::Vec3> coordinates;
    atoms.reserve(kCount);
    coordinates.reserve(kCount);

    for (std::size_t k = 0; k < kCount; ++k)
    {
        atoms.push_back(molecula::molecule::Atom{"H", 1, 0.0});
        const double theta =
            2.0 * std::numbers::pi * static_cast<double>(k) / static_cast<double>(kCount);
        coordinates.push_back(molecula::molecule::Vec3{std::cos(theta), std::sin(theta), 0.0});
    }

    auto polygon =
        molecula::molecule::Molecule::Create(std::move(atoms), std::move(coordinates), 0, 1);
    ASSERT_TRUE(polygon.has_value()) << polygon.error().message;
    const auto detected = DetectPointGroup(*polygon);
    ASSERT_TRUE(detected.has_value()) << detected.error().message;
    EXPECT_LE(detected->elements.size(), 2 * kMaxPermutationCandidates);
    EXPECT_LT(detected->elements.size(), 2 * kCount);
}

} // namespace
} // namespace molecula::symmetry
