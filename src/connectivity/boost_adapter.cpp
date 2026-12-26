#include "molecula/connectivity/boost_adapter.hpp"

#include <cstddef>

namespace molecula::connectivity {

Result<BoostGraph> ToBoostGraph(const ConnectivityCsr& csr, std::size_t atomCount) {
    auto valid = ValidateCsr(csr, atomCount);
    if (!valid)
    {
        return std::unexpected(valid.error());
    }
    BoostGraph graph(atomCount);
    for (std::size_t i = 0; i < atomCount; ++i)
    {
        for (std::size_t k = csr.offsets[i]; k < csr.offsets[i + 1]; ++k)
        {
            const std::size_t j = csr.neighbors[k];
            if (i < j)
            {
                boost::add_edge(i, j, graph);
            }
        }
    }
    return graph;
}

} // namespace molecula::connectivity
