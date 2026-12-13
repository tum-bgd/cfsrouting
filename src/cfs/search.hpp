// Shortest path search on GridGraph: one-to-all Dijkstra and point-to-point A*.
#pragma once

#include <algorithm>
#include <functional>
#include <limits>
#include <queue>
#include <utility>
#include <vector>

#include "grid_graph.hpp"

namespace cfs {

constexpr index_t NO_PRED = -1;
const double INF = std::numeric_limits<double>::infinity();

struct SearchResult
{
    index_t source = -1;
    std::vector<double> dist;    // INF where unreachable
    std::vector<index_t> pred;   // NO_PRED for the source and unreachable cells

    bool valid() const { return source >= 0; }
    bool reached(index_t v) const { return v == source || pred[v] != NO_PRED; }
};

// Lower bound on the cost from v to t: octile (8-neighbourhood) or Manhattan
// (4-neighbourhood) step distance times the cheapest cell cost and the
// smallest edge multiplier (capped at 1). Every edge costs at least
// step_length * min_cost * min_multiplier, so the heuristic is consistent and
// A* returns optimal paths, also after penalties below 1.
inline double heuristic(const GridGraph &g, index_t v, index_t t)
{
    const double dr = std::abs(static_cast<double>(g.row(v) - g.row(t)));
    const double dc = std::abs(static_cast<double>(g.col(v) - g.col(t)));
    const double steps = g.neighbourhood() == 8
        ? (std::max(dr, dc) + (SQRT2 - 1.0) * std::min(dr, dc))
        : dr + dc;
    return steps * g.min_cost() * std::min(1.0, g.min_multiplier());
}

// Generic best-first search. With target < 0 it is a full one-to-all Dijkstra;
// with a target and use_heuristic it is A* and stops when the target is settled.
inline SearchResult search(const GridGraph &g, index_t source, index_t target, bool use_heuristic)
{
    SearchResult res;
    res.source = source;
    res.dist.assign(g.size(), INF);
    res.pred.assign(g.size(), NO_PRED);
    if (!g.passable(source)) return res;

    using Item = std::pair<double, index_t>;  // (priority, vertex)
    std::priority_queue<Item, std::vector<Item>, std::greater<Item>> open;
    std::vector<bool> closed(g.size(), false);
    auto h = [&](index_t v) { return (use_heuristic && target >= 0) ? heuristic(g, v, target) : 0.0; };

    res.dist[source] = 0;
    open.emplace(h(source), source);
    while (!open.empty()) {
        const index_t v = open.top().second;
        open.pop();
        if (closed[v]) continue;
        closed[v] = true;
        if (v == target) break;
        for (int d = 0; d < g.neighbourhood(); d++) {
            const index_t u = g.neighbour(v, d);
            if (u < 0 || closed[u]) continue;
            const double nd = res.dist[v] + g.weight(v, d, u);
            if (nd < res.dist[u]) {
                res.dist[u] = nd;
                res.pred[u] = v;
                open.emplace(nd + h(u), u);
            }
        }
    }
    return res;
}

// Path from the search source to t as vertex ids (empty if unreachable).
inline std::vector<index_t> extract_path(const SearchResult &res, index_t t)
{
    std::vector<index_t> path;
    if (!res.valid() || !res.reached(t)) return path;
    for (index_t v = t; v != NO_PRED; v = res.pred[v]) path.push_back(v);
    std::reverse(path.begin(), path.end());
    return path;
}

// Sum of edge weights along a path of adjacent cells (INF if a step is invalid).
inline double path_cost(const GridGraph &g, const std::vector<index_t> &path)
{
    double total = 0;
    for (size_t i = 1; i < path.size(); i++) {
        const index_t a = path[i - 1], b = path[i];
        const int d = direction_of(static_cast<int>(g.row(b) - g.row(a)),
                                   static_cast<int>(g.col(b) - g.col(a)));
        if (d < 0 || g.neighbour(a, d) != b) return INF;
        total += g.weight(a, d, b);
    }
    return total;
}

}  // namespace cfs
