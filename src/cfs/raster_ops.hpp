// Scanline polygon traversal on a raster, used by the homotopy test (empty)
// and by polygon rasterisation (fill).
#pragma once

#include <algorithm>
#include <cstdint>
#include <vector>

namespace cfs {

// Visits every cell (row, col) inside the polygon given as (row, col)
// vertices. Scanlines run along columns. The visitor returns false to stop
// early; scanline() then returns false.
// `point(k, axis)` returns coordinate `axis` (0 = row, 1 = col) of vertex k.
template <typename PointFn, typename Visit>
bool scanline(std::int64_t rows, std::int64_t cols, std::int64_t n_points, PointFn point, Visit visit)
{
    if (n_points < 3) return true;
    std::vector<double> nodes;
    nodes.reserve(n_points);
    const double low = 0, high = static_cast<double>(rows - 1);

    for (std::int64_t c = 0; c < cols; c++) {
        nodes.clear();
        const double cc = static_cast<double>(c);
        for (std::int64_t i = 0, j = n_points - 1; i < n_points; j = i++) {
            const double ci = point(i, 1), cj = point(j, 1);
            if ((ci < cc && cj >= cc) || (cj < cc && ci >= cc)) {
                const double ri = point(i, 0), rj = point(j, 0);
                nodes.push_back(ri + (cc - ci) / (cj - ci) * (rj - ri));
            }
        }
        std::sort(nodes.begin(), nodes.end());
        // Only complete pairs: an odd count must never read past the end.
        for (size_t i = 0; i + 1 < nodes.size(); i += 2) {
            double a = nodes[i], b = nodes[i + 1];
            if (a > high) break;
            if (b < low) continue;
            a = std::max(a, low);
            b = std::min(b + 0.5, high);
            for (auto r = static_cast<std::int64_t>(a); r <= static_cast<std::int64_t>(b); r++)
                if (!visit(r, c)) return false;
        }
    }
    return true;
}

}  // namespace cfs
