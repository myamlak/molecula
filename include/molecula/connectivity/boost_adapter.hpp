#pragma once

#include "molecula/connectivity/connectivity.hpp"

#include <boost/graph/adjacency_list.hpp>

namespace molecula::connectivity {

/// Boost undirected graph converted from a validated CSR adjacency list.
using BoostGraph = boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS>;

/// Validate the CSR and convert it to an undirected Boost graph.
[[nodiscard]] Result<BoostGraph> ToBoostGraph(const ConnectivityCsr& csr, std::size_t atomCount);

} // namespace molecula::connectivity
