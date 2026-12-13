// Implicit 4- or 8-neighbour grid graph over a cost raster.
//
// Vertices are raster cells in row-major order (id = row * cols + col).
// Edges are never stored: the neighbours of a cell are computed on the fly.
// The only per-edge state is an optional multiplier per (cell, direction),
// allocated lazily on the first penalise() call, which the penalty method
// uses to make edges more expensive.
//
// Edge weight from u to v in direction d:
//     step_length(d) * (cost[u] + cost[v]) / 2 * multiplier[u][d]
// A cell is passable iff its cost is finite and > 0.
#pragma once

#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

namespace cfs {

using index_t = std::int64_t;

// Directions: 0..3 orthogonal, 4..7 diagonal.
constexpr int DR[8] = {-1, 1, 0, 0, -1, -1, 1, 1};
constexpr int DC[8] = {0, 0, -1, 1, -1, 1, -1, 1};
constexpr int OPPOSITE[8] = {1, 0, 3, 2, 7, 6, 5, 4};
const double SQRT2 = std::sqrt(2.0);

inline double step_length(int d) { return d < 4 ? 1.0 : SQRT2; }

inline int direction_of(int dr, int dc)
{
    for (int d = 0; d < 8; d++)
        if (DR[d] == dr && DC[d] == dc) return d;
    return -1;
}

class GridGraph
{
public:
    GridGraph(index_t rows, index_t cols, std::vector<double> cost,
              int neighbourhood = 8, bool corner_cutting = false)
        : rows_(rows), cols_(cols), cost_(std::move(cost)),
          ndirs_(neighbourhood), corner_cutting_(corner_cutting)
    {
        if (rows <= 0 || cols <= 0)
            throw std::invalid_argument("raster must not be empty");
        if (static_cast<index_t>(cost_.size()) != rows * cols)
            throw std::invalid_argument("cost size does not match raster shape");
        if (neighbourhood != 4 && neighbourhood != 8)
            throw std::invalid_argument("neighbourhood must be 4 or 8");
        min_cost_ = std::numeric_limits<double>::infinity();
        for (double c : cost_)
            if (passable_cost(c) && c < min_cost_) min_cost_ = c;
        if (!std::isfinite(min_cost_)) min_cost_ = 1.0;  // nothing passable
    }

    index_t rows() const { return rows_; }
    index_t cols() const { return cols_; }
    index_t size() const { return rows_ * cols_; }
    int neighbourhood() const { return ndirs_; }
    bool corner_cutting() const { return corner_cutting_; }
    double min_cost() const { return min_cost_; }
    double min_multiplier() const { return min_mult_; }

    index_t id(index_t r, index_t c) const { return r * cols_ + c; }
    index_t row(index_t v) const { return v / cols_; }
    index_t col(index_t v) const { return v % cols_; }
    bool inside(index_t r, index_t c) const { return r >= 0 && r < rows_ && c >= 0 && c < cols_; }
    bool passable(index_t v) const { return passable_cost(cost_[v]); }
    bool passable(index_t r, index_t c) const { return inside(r, c) && passable(id(r, c)); }
    double cost(index_t v) const { return cost_[v]; }

    // Neighbour of v in direction d, or -1 if the move is not allowed.
    index_t neighbour(index_t v, int d) const
    {
        if (d >= ndirs_) return -1;
        const index_t r = row(v), c = col(v);
        const index_t nr = r + DR[d], nc = c + DC[d];
        if (!passable(r, c) || !passable(nr, nc)) return -1;
        if (d >= 4 && !corner_cutting_ && (!passable(nr, c) || !passable(r, nc))) return -1;
        return id(nr, nc);
    }

    double multiplier(index_t v, int d) const
    {
        return mult_.empty() ? 1.0 : mult_[static_cast<size_t>(v) * 8 + d];
    }

    // Weight of the move v -> neighbour(v, d). Caller ensures the move exists.
    double weight(index_t v, int d, index_t u) const
    {
        return step_length(d) * 0.5 * (cost_[v] + cost_[u]) * multiplier(v, d);
    }

    void scale_edge(index_t v, int d, double factor)
    {
        if (mult_.empty()) mult_.assign(static_cast<size_t>(size()) * 8, 1.0f);
        float &m = mult_[static_cast<size_t>(v) * 8 + d];
        m = static_cast<float>(m * factor);
        if (m < min_mult_) min_mult_ = m;
    }

    void reset_weights()
    {
        mult_.clear();
        mult_.shrink_to_fit();
        min_mult_ = 1.0;
    }

    // Mean weight of all outgoing edges of v (0 if v has none).
    double mean_out_weight(index_t v) const
    {
        double sum = 0;
        int n = 0;
        for (int d = 0; d < ndirs_; d++) {
            index_t u = neighbour(v, d);
            if (u < 0) continue;
            sum += weight(v, d, u);
            n++;
        }
        return n == 0 ? 0.0 : sum / n;
    }

    static bool passable_cost(double c) { return std::isfinite(c) && c > 0; }

private:
    index_t rows_, cols_;
    std::vector<double> cost_;
    int ndirs_;
    bool corner_cutting_;
    double min_cost_ = 1.0;
    double min_mult_ = 1.0;
    std::vector<float> mult_;
};

}  // namespace cfs
