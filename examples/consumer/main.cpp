#include <iostream>
#include <molecula/molecule/molecule.hpp>

int main() {
    using molecula::molecule::Atom;
    using molecula::molecule::Molecule;
    using molecula::molecule::Vec3;
    auto molecule = Molecule::Create(
        {Atom{"H", 1, 0.0}, Atom{"H", 1, 0.0}}, {Vec3{-0.7, 0.0, 0.0}, Vec3{0.7, 0.0, 0.0}}, 0, 1);
    if (!molecule)
    {
        std::cerr << molecule.error().message << '\n';
        return 1;
    }
    std::cout << "atoms=" << molecule->AtomCount() << " electrons=" << molecule->ElectronCount()
              << '\n';
}
