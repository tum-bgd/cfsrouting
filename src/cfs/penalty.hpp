// Penalty method: make the edges of a path more expensive so that the next
// search prefers other routes (Werner & Feld style alternative routes).
#pragma once

#include <vector>

#include "grid_graph.hpp"

namespace cfs {

// Multiply the weight of every edge along `path` by `factor`. Edges are
// penalised in the direction of travel; with `symmetric` also in reverse.
// Steps that are not moves between neighbouring cells are ignored.
inline void penalise(GridGraph &g, const std::vector<index_t> &path, double factor, bool symmetric)
{
    if (factor == 1.0) return;
    for (size_t i = 1; i < path.size(); i++) {
        const index_t a = path[i - 1], b = path[i];
        const int d = direction_of(static_cast<int>(g.row(b) - g.row(a)),
                                   static_cast<int>(g.col(b) - g.col(a)));
        if (d < 0 || g.neighbour(a, d) != b) continue;
        g.scale_edge(a, d, factor);
        if (symmetric) g.scale_edge(b, OPPOSITE[d], factor);
    }
}

}  // namespace cfs
