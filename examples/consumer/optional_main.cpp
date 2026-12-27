#include <iostream>
#include <molecula/basisset/basis_set.hpp>
#include <molecula/connectivity/boost_adapter.hpp>
#include <molecula/connectivity/connectivity.hpp>
#include <molecula/mass/mass_properties.hpp>
#include <molecula/molecule/molecule.hpp>
#include <molecula/symmetry/detection.hpp>
#include <molecula/symmetry/salc.hpp>
#include <string_view>

int main() {
    using molecula::molecule::Atom;
    using molecula::molecule::Molecule;
    using molecula::molecule::Vec3;
    constexpr double bohr = molecula::molecule::kAngstromToBohr;
    auto molecule = Molecule::Create({Atom{"O", 8, 0.0}, Atom{"H", 1, 0.0}, Atom{"H", 1, 0.0}},
                                     {Vec3{0.0, 0.0, 0.1173 * bohr},
                                      Vec3{0.0, 0.7572 * bohr, -0.4692 * bohr},
                                      Vec3{0.0, -0.7572 * bohr, -0.4692 * bohr}},
                                     0,
                                     1);
    if (!molecule)
    {
        std::cerr << molecule.error().message << '\n';
        return 1;
    }
    auto mass = molecula::mass::ComputeMassProperties(*molecule);
    if (!mass)
    {
        std::cerr << mass.error().message << '\n';
        return 2;
    }
    auto connectivity = molecula::connectivity::BuildConnectivity(*molecule);
    if (!connectivity)
    {
        std::cerr << connectivity.error().message << '\n';
        return 3;
    }
    auto graph = molecula::connectivity::ToBoostGraph(*connectivity, molecule->AtomCount());
    if (!graph)
    {
        std::cerr << graph.error().message << '\n';
        return 4;
    }
    constexpr std::string_view basisText = "BASIS \"ao basis\" SPHERICAL PRINT\n"
                                           "H S\n"
                                           "  1.0 1.0\n"
                                           "END\n";
    auto basis = molecula::basisset::ParseNwchemText(basisText);
    if (!basis)
    {
        std::cerr << basis.error().message << '\n';
        return 5;
    }
    auto analysis = molecula::symmetry::DetectPointGroup(*molecule);
    if (!analysis)
    {
        std::cerr << analysis.error().message << '\n';
        return 6;
    }
    auto salcs = molecula::symmetry::GenerateSalcs(*molecule, *analysis);
    if (!salcs)
    {
        std::cerr << salcs.error().message << '\n';
        return 7;
    }
    std::cout << "mass=ok connectivity=" << connectivity->neighbors.size()
              << " boost=ok basis=" << basis->Elements().size()
              << " symmetry=" << molecula::symmetry::ToString(analysis->computational)
              << " salcs=" << salcs->coefficients.rows() << '\n';
    return 0;
}
