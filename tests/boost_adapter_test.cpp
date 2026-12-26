#include "molecula/connectivity/boost_adapter.hpp"

#include <algorithm>
#include <cstddef>
#include <gtest/gtest.h>
#include <set>
#include <utility>
#include <vector>

using molecula::ErrorCode;
using molecula::connectivity::BuildConnectivity;
using molecula::connectivity::ConnectivityCsr;
using molecula::connectivity::ToBoostGraph;
using molecula::molecule::Atom;
using molecula::molecule::kAngstromToBohr;
using molecula::molecule::Molecule;
using molecula::molecule::Vec3;

namespace molecula::connectivity {
namespace {

Vec3 Angstrom(double x, double y, double z) {
    return Vec3{x * kAngstromToBohr, y * kAngstromToBohr, z * kAngstromToBohr};
}

TEST(BoostAdapterTest, ConvertsValidatedCsrToGraph) {
    auto water = Molecule::Create(
        {Atom{"O", 8, 0.0}, Atom{"H", 1, 0.0}, Atom{"H", 1, 0.0}},
        {Angstrom(0.0, 0.0, 0.0), Angstrom(0.9572, 0.0, 0.0), Angstrom(-0.245, 0.925, 0.0)},
        0,
        1);
    ASSERT_TRUE(water);
    auto csr = BuildConnectivity(*water);
    ASSERT_TRUE(csr);
    auto graph = ToBoostGraph(*csr, water->AtomCount());
    ASSERT_TRUE(graph);

    EXPECT_EQ(boost::num_vertices(*graph), water->AtomCount());
    EXPECT_EQ(boost::num_edges(*graph), csr->neighbors.size() / 2);

    std::set<std::pair<std::size_t, std::size_t>> expected;
    for (std::size_t i = 0; i < water->AtomCount(); ++i)
    {
        for (std::size_t k = csr->offsets[i]; k < csr->offsets[i + 1]; ++k)
        {
            const std::size_t j = csr->neighbors[k];
            if (i < j)
            {
                expected.emplace(i, j);
            }
        }
    }
    std::set<std::pair<std::size_t, std::size_t>> actual;
    auto range = boost::edges(*graph);
    for (auto it = range.first; it != range.second; ++it)
    {
        const auto u = boost::source(*it, *graph);
        const auto v = boost::target(*it, *graph);
        actual.emplace(std::min(u, v), std::max(u, v));
    }
    EXPECT_EQ(actual, expected);
}

TEST(BoostAdapterTest, SingleAtomAndEmptyGraphs) {
    auto single = ToBoostGraph(ConnectivityCsr{{0, 0}, {}}, 1);
    ASSERT_TRUE(single);
    EXPECT_EQ(boost::num_vertices(*single), 1u);
    EXPECT_EQ(boost::num_edges(*single), 0u);

    auto empty = ToBoostGraph(ConnectivityCsr{{0}, {}}, 0);
    ASSERT_TRUE(empty);
    EXPECT_EQ(boost::num_vertices(*empty), 0u);
    EXPECT_EQ(boost::num_edges(*empty), 0u);
}

TEST(BoostAdapterTest, RefusesMalformedCsrBeforeGraphConstruction) {
    auto bad_extent = ToBoostGraph(ConnectivityCsr{{0, 2}, {1}}, 1);
    ASSERT_FALSE(bad_extent);
    EXPECT_EQ(bad_extent.error().code, ErrorCode::kInvalidArgument);

    auto bad_asymmetry = ToBoostGraph(ConnectivityCsr{{0, 1, 1, 2}, {1, 0}}, 3);
    ASSERT_FALSE(bad_asymmetry);
    EXPECT_EQ(bad_asymmetry.error().code, ErrorCode::kInvalidArgument);

    auto bad_self = ToBoostGraph(ConnectivityCsr{{0, 1}, {0}}, 1);
    ASSERT_FALSE(bad_self);
    EXPECT_EQ(bad_self.error().code, ErrorCode::kInvalidArgument);

    auto bad_count = ToBoostGraph(ConnectivityCsr{{0, 1, 2}, {1, 0}}, 3);
    ASSERT_FALSE(bad_count);
    EXPECT_EQ(bad_count.error().code, ErrorCode::kInvalidArgument);
}

} // namespace
} // namespace molecula::connectivity
