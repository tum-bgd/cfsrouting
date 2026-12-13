// Python bindings for the cfs core. All algorithms live in src/cfs/*.hpp;
// this file only converts between NumPy arrays and the C++ types.
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "cfs/grid_graph.hpp"
#include "cfs/penalty.hpp"
#include "cfs/raster_ops.hpp"
#include "cfs/search.hpp"

namespace py = pybind11;
using cfs::GridGraph;
using cfs::index_t;

namespace {

using Cell = std::pair<index_t, index_t>;

index_t cell_id(const GridGraph &g, const Cell &p, const char *what)
{
    if (!g.inside(p.first, p.second))
        throw py::index_error(std::string(what) + " (" + std::to_string(p.first) + ", " +
                              std::to_string(p.second) + ") lies outside the raster");
    return g.id(p.first, p.second);
}

Cell cell_from_array(py::array_t<std::int64_t, py::array::forcecast> a, const char *what)
{
    auto p = a.unchecked<1>();
    if (p.shape(0) < 2) throw py::value_error(std::string(what) + " must be a (row, col) pair");
    return {p(0), p(1)};
}

// (n, 2) int64 array of (row, col).
py::array_t<std::int64_t> path_to_array(const GridGraph &g, const std::vector<index_t> &path)
{
    py::array_t<std::int64_t> out({static_cast<py::ssize_t>(path.size()), py::ssize_t(2)});
    auto o = out.mutable_unchecked<2>();
    for (size_t i = 0; i < path.size(); i++) {
        o(i, 0) = g.row(path[i]);
        o(i, 1) = g.col(path[i]);
    }
    return out;
}

std::vector<index_t> array_to_path(const GridGraph &g, py::array_t<std::int64_t, py::array::forcecast> a)
{
    if (a.size() % 2 != 0) throw py::value_error("path must be an (n, 2) array of (row, col)");
    py::array_t<std::int64_t> p = a.reshape({a.size() / 2, py::ssize_t(2)});
    auto v = p.unchecked<2>();
    std::vector<index_t> path(v.shape(0));
    for (py::ssize_t i = 0; i < v.shape(0); i++) path[i] = cell_id(g, Cell(v(i, 0), v(i, 1)), "path cell");
    return path;
}

py::array_t<double> raster(const GridGraph &g, const std::vector<double> &values)
{
    py::array_t<double> out({static_cast<py::ssize_t>(g.rows()), static_cast<py::ssize_t>(g.cols())});
    std::copy(values.begin(), values.end(), out.mutable_data());
    return out;
}

std::vector<double> cost_from_mask(py::array_t<std::uint8_t, py::array::forcecast> mask, std::uint8_t walkable)
{
    auto m = mask.unchecked<2>();
    std::vector<double> cost(m.shape(0) * m.shape(1));
    for (py::ssize_t r = 0; r < m.shape(0); r++)
        for (py::ssize_t c = 0; c < m.shape(1); c++)
            cost[r * m.shape(1) + c] = m(r, c) == walkable ? 1.0 : cfs::INF;
    return cost;
}

// Grid plus the cached result of the last one-to-all search.
struct Grid
{
    GridGraph g;
    cfs::SearchResult tree;

    Grid(GridGraph graph) : g(std::move(graph)) {}

    void require_tree() const
    {
        if (!tree.valid()) throw std::runtime_error("call shortest_path_tree() / dijkstra() first");
    }
};

std::unique_ptr<Grid> grid_from_mask(py::array_t<std::uint8_t, py::array::forcecast> mask, std::uint8_t walkable,
                                     int neighbourhood, bool corner_cutting)
{
    if (mask.ndim() != 2) throw py::value_error("mask must be a 2D array");
    return std::make_unique<Grid>(GridGraph(mask.shape(0), mask.shape(1), cost_from_mask(mask, walkable),
                                            neighbourhood, corner_cutting));
}

std::unique_ptr<Grid> grid_from_cost(py::array_t<double, py::array::forcecast> cost, int neighbourhood,
                                     bool corner_cutting)
{
    if (cost.ndim() != 2) throw py::value_error("cost must be a 2D array");
    auto c = cost.unchecked<2>();
    std::vector<double> v(c.shape(0) * c.shape(1));
    for (py::ssize_t r = 0; r < c.shape(0); r++)
        for (py::ssize_t k = 0; k < c.shape(1); k++) v[r * c.shape(1) + k] = c(r, k);
    return std::make_unique<Grid>(GridGraph(c.shape(0), c.shape(1), std::move(v), neighbourhood, corner_cutting));
}

// ---- Legacy handle-based API (graphFromBitmap / dijkstra / getpath / getweights) ----

std::vector<std::unique_ptr<Grid>> g_handles;

Grid &handle_grid(int handle)
{
    if (handle < 0 || static_cast<size_t>(handle) >= g_handles.size() || !g_handles[handle])
        throw py::index_error("invalid graph handle " + std::to_string(handle));
    return *g_handles[handle];
}

int legacy_graph_from_bitmap(py::array_t<std::uint8_t> image, std::uint8_t walkable, bool corner_cutting)
{
    g_handles.push_back(grid_from_mask(image, walkable, 8, corner_cutting));
    return static_cast<int>(g_handles.size() - 1);
}

void legacy_dijkstra(int handle, py::array_t<std::int64_t, py::array::forcecast> start)
{
    Grid &G = handle_grid(handle);
    const index_t s = cell_id(G.g, cell_from_array(start, "start"), "start");
    py::gil_scoped_release release;
    G.tree = cfs::search(G.g, s, -1, false);
}

py::array_t<std::uint32_t> legacy_getpath(int handle, py::array_t<std::int64_t, py::array::forcecast> end,
                                          double penalty, bool symmetric)
{
    Grid &G = handle_grid(handle);
    G.require_tree();
    const index_t t = cell_id(G.g, cell_from_array(end, "end"), "end");
    auto path = cfs::extract_path(G.tree, t);
    cfs::penalise(G.g, path, penalty, symmetric);
    py::array_t<std::uint32_t> out(static_cast<py::ssize_t>(path.size() * 2));
    auto o = out.mutable_unchecked<1>();
    for (size_t i = 0; i < path.size(); i++) {
        o(2 * i) = static_cast<std::uint32_t>(G.g.row(path[i]));
        o(2 * i + 1) = static_cast<std::uint32_t>(G.g.col(path[i]));
    }
    return out;
}

void legacy_getweights(int handle, py::array_t<double> out)
{
    Grid &G = handle_grid(handle);
    auto w = out.mutable_unchecked<2>();
    if (w.shape(0) != G.g.rows() || w.shape(1) != G.g.cols())
        throw py::value_error("weights array must have the raster's shape");
    for (py::ssize_t r = 0; r < w.shape(0); r++)
        for (py::ssize_t c = 0; c < w.shape(1); c++) w(r, c) = G.g.mean_out_weight(G.g.id(r, c));
}

void legacy_free(int handle)
{
    handle_grid(handle);
    g_handles[handle].reset();
}

// ---- Raster operations ----

template <typename Visit>
bool scan(py::ssize_t rows, py::ssize_t cols, py::array_t<double, py::array::forcecast> points, Visit visit)
{
    if (points.ndim() != 2 || points.shape(1) < 2) throw py::value_error("points must be an (n, 2) array");
    auto p = points.unchecked<2>();
    return cfs::scanline(rows, cols, p.shape(0), [&](std::int64_t k, int axis) { return p(k, axis); }, visit);
}

bool py_empty(py::array_t<std::uint8_t> image, py::array_t<double, py::array::forcecast> points, std::uint8_t allowed)
{
    auto im = image.unchecked<2>();
    return scan(im.shape(0), im.shape(1), points, [&](std::int64_t r, std::int64_t c) { return im(r, c) == allowed; });
}

void py_fill(py::array_t<std::uint8_t> image, py::array_t<double, py::array::forcecast> points)
{
    auto im = image.mutable_unchecked<2>();
    scan(im.shape(0), im.shape(1), points, [&](std::int64_t r, std::int64_t c) { im(r, c) = 1; return true; });
}

}  // namespace

PYBIND11_MODULE(_core, m)
{
    m.doc() = "Cellular free space routing on raster maps (C++ core)";

    py::class_<Grid>(m, "Grid", R"doc(
Implicit grid graph over a raster.

Create with ``Grid.from_mask(mask, walkable=0)`` for a binary/label raster or
``Grid.from_cost(cost)`` for a float cost raster (inf, NaN or <= 0 = blocked).
The weight of a move is ``step_length * (cost_u + cost_v) / 2 * multiplier``,
where step_length is 1 or sqrt(2) and multiplier is changed by ``penalise``.
Cells are ``(row, col)``. A Grid is not thread-safe: searches release the GIL,
so do not call ``penalise`` or ``reset_weights`` on the same Grid from another
thread while a search runs. Use one Grid per thread.)doc")
        .def("__repr__", [](const Grid &G) {
            return "<cfsrouting.Grid shape=(" + std::to_string(G.g.rows()) + ", " + std::to_string(G.g.cols()) +
                   ") neighbourhood=" + std::to_string(G.g.neighbourhood()) +
                   " corner_cutting=" + (G.g.corner_cutting() ? "True" : "False") + ">";
        })
        .def_static("from_mask", &grid_from_mask, py::arg("mask"), py::arg("walkable") = 0,
                    py::arg("neighbourhood") = 8, py::arg("corner_cutting") = false,
                    "Grid from a 2D label raster: cells equal to `walkable` are free (cost 1), all others "
                    "blocked. neighbourhood is 4 or 8; corner_cutting allows diagonal moves between two "
                    "blocked cells that touch at a corner.")
        .def_static("from_cost", &grid_from_cost, py::arg("cost"), py::arg("neighbourhood") = 8,
                    py::arg("corner_cutting") = false,
                    "Grid from a 2D float cost raster. Cells with inf, NaN or cost <= 0 are blocked. A move "
                    "costs step_length * (cost_u + cost_v) / 2.")
        .def_property_readonly("shape", [](const Grid &G) { return py::make_tuple(G.g.rows(), G.g.cols()); },
                               "(rows, cols) of the raster.")
        .def_property_readonly("neighbourhood", [](const Grid &G) { return G.g.neighbourhood(); },
                               "4 or 8.")
        .def_property_readonly("corner_cutting", [](const Grid &G) { return G.g.corner_cutting(); },
                               "Whether diagonal moves may pass between corner-touching blocked cells.")
        .def("passable", [](const Grid &G, Cell p) { return G.g.passable(p.first, p.second); }, py::arg("cell"),
             "True if the (row, col) cell is inside the raster and not blocked.")
        .def(
            "shortest_path",
            [](Grid &G, Cell s, Cell t, bool astar) {
                const index_t si = cell_id(G.g, s, "start"), ti = cell_id(G.g, t, "end");
                std::vector<index_t> path;
                {
                    py::gil_scoped_release release;
                    path = cfs::extract_path(cfs::search(G.g, si, ti, astar), ti);
                }
                return path_to_array(G.g, path);
            },
            py::arg("start"), py::arg("end"), py::arg("astar") = true,
            "Shortest path as an (n, 2) array of (row, col); empty (0, 2) if unreachable.")
        .def(
            "shortest_path_tree",
            [](Grid &G, Cell s) {
                const index_t si = cell_id(G.g, s, "start");
                {
                    py::gil_scoped_release release;
                    G.tree = cfs::search(G.g, si, -1, false);
                }
                return raster(G.g, G.tree.dist);
            },
            py::arg("start"),
            "One-to-all Dijkstra from start. Returns the distance raster (inf = unreachable) "
            "and caches the tree for path_to().")
        .def(
            "path_to",
            [](Grid &G, Cell t) {
                G.require_tree();
                return path_to_array(G.g, cfs::extract_path(G.tree, cell_id(G.g, t, "end")));
            },
            py::arg("end"), "Path from the last shortest_path_tree() start to end.")
        .def(
            "path_cost", [](const Grid &G, py::array_t<std::int64_t, py::array::forcecast> path) {
                return cfs::path_cost(G.g, array_to_path(G.g, path));
            },
            py::arg("path"), "Sum of current edge weights along a path (inf if it is not a valid walk).")
        .def(
            "penalise",
            [](Grid &G, py::array_t<std::int64_t, py::array::forcecast> path, double factor, bool symmetric) {
                cfs::penalise(G.g, array_to_path(G.g, path), factor, symmetric);
            },
            py::arg("path"), py::arg("factor"), py::arg("symmetric") = false,
            "Multiply the weight of every edge along path by factor.")
        .def("reset_weights", [](Grid &G) { G.g.reset_weights(); }, "Undo all penalties.")
        .def(
            "mean_weights",
            [](const Grid &G) {
                std::vector<double> w(G.g.size());
                for (index_t v = 0; v < G.g.size(); v++) w[v] = G.g.mean_out_weight(v);
                return raster(G.g, w);
            },
            "Mean outgoing edge weight per cell (0 for blocked cells). After many penalty "
            "rounds this highlights bottlenecks.");

    // Raster operations
    m.def("fill", &py_fill, py::arg("image").noconvert(), py::arg("points"),
          "Set all cells inside the polygon (rows of (row, col)) to 1.");
    m.def("empty", &py_empty, py::arg("image"), py::arg("points"), py::arg("allowed") = 0,
          "True if every cell inside the polygon equals `allowed` (approximate homotopy test).");

    // Legacy handle-based API, kept for existing notebooks.
    // The handle registry is global and not thread-safe.
    m.def("graphFromBitmap", &legacy_graph_from_bitmap, py::arg("image"), py::arg("walkable") = 0,
          py::arg("corner_cutting") = false,
          "Legacy: build an 8-neighbour grid from a mask and return an integer handle. "
          "Prefer Grid.from_mask.");
    m.def("dijkstra", &legacy_dijkstra, py::arg("handle"), py::arg("start"),
          "Legacy: one-to-all Dijkstra from start = (row, col); the tree is kept for getpath. "
          "Prefer Grid.shortest_path_tree.");
    m.def("getpath", &legacy_getpath, py::arg("handle"), py::arg("end"), py::arg("penalty") = 1.0,
          py::arg("symmetric") = false,
          "Legacy: path from the last dijkstra start to end as a flat uint32 array "
          "(row, col, row, col, ...); empty if unreachable. If penalty != 1 the edges of the path are "
          "multiplied by penalty (with symmetric=True also the reverse edges). The tree is not "
          "recomputed, so call dijkstra again before the next getpath.");
    m.def("getweights", &legacy_getweights, py::arg("handle"), py::arg("weights").noconvert(),
          "Legacy: write the mean outgoing edge weight of every cell into `weights` (float64 array "
          "of the raster's shape). Prefer Grid.mean_weights.");
    m.def("freeGraph", &legacy_free, py::arg("handle"), "Release the memory of a handle's graph.");
}
