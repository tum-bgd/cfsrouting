#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/numpy.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <list>
#include <string>
#include <vector>

#include <boost/graph/graph_traits.hpp>
#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/dijkstra_shortest_paths.hpp>
#include <boost/property_map/property_map.hpp>
using namespace boost;
namespace py = pybind11;

// "Serializes" a map position, giving an index for every pixel (row-major).
// For example, for a map with 4 columns:
//      [0123]
//      [4567]
// The stride is the number of COLUMNS. (Earlier versions used rows+1, which
// made vertex ids collide on non-square rasters.)
#define LOC(y,x,Acols) ((y)*(Acols)+(x))
// Deserialising. Returns the row (y) or column (x) for a given index.
#define DELOCY(i,Acols) ((i)/(Acols))
#define DELOCX(i,Acols) ((i)%(Acols))


typedef adjacency_list < listS, vecS, directedS,
    no_property, property < edge_weight_t, double > > graph_t;
typedef graph_traits < graph_t >::vertex_descriptor vertex_descriptor;
typedef graph_traits < graph_t >::edge_descriptor edge_descriptor;
typedef graph_traits < graph_t >::out_edge_iterator out_edge_iterator;


/*
  Global state, needs mlock!
*/
struct tState
{
    graph_t g;                                              // the graph
    property_map<graph_t, edge_weight_t>::type weightmap;   // the weights
    std::vector<vertex_descriptor> p;                       // predecessor map
    std::vector<double> d;                                  // distance map
    vertex_descriptor global_s;                             // cache the start of dijkstra
    int Arows = 0;
    int Acols = 0;
};

std::vector<tState> gState;

static tState &get_state(int handle)
{
    if (handle < 0 || static_cast<size_t>(handle) >= gState.size())
        throw py::index_error("cfsrouting: invalid graph handle " + std::to_string(handle));
    return gState[handle];
}

// Reads a (row, col) pair and checks it lies inside the raster.
static vertex_descriptor checked_loc(const tState &state, py::array_t<uint32_t> pyo_p, const char *what)
{
    auto p = pyo_p.unchecked<1>();
    if (p.shape(0) < 2)
        throw py::value_error(std::string("cfsrouting: ") + what + " must be a (row, col) pair");
    if (p(0) >= static_cast<uint32_t>(state.Arows) || p(1) >= static_cast<uint32_t>(state.Acols))
        throw py::index_error(std::string("cfsrouting: ") + what + " lies outside the raster");
    return LOC(p(0), p(1), state.Acols);
}

int py_graphFromBitmap(py::array_t<uint8_t> pyo_image, uint8_t walkable=0, bool corner_cutting=false)
{
    auto A  = pyo_image.unchecked<2>();
    const int rows = A.shape(0);
    const int cols = A.shape(1);
    std::cout << "Rows:" << rows << ", Columns: " << cols << "\n";

    // Construct the state in place to avoid copying the graph.
    gState.emplace_back();
    tState &state = gState.back();
    state.Arows = rows;
    state.Acols = cols;

    // This is the full graph. All points are vertices, hence some vertices
    // are disconnected and make their own connected component (obstacles).
    state.g = graph_t(static_cast<size_t>(rows) * cols);

    auto free_at = [&](int i, int j) {
        return i >= 0 && i < rows && j >= 0 && j < cols && A(i,j) == walkable;
    };
    // An edge from (i,j) to (i+k, j+l) exists if both pixels are walkable.
    // Diagonal moves additionally require both orthogonal neighbours to be
    // walkable unless corner cutting is allowed; otherwise paths would slip
    // between two obstacle pixels touching only at a corner.
    auto CHECK_EDGE = [&](int i, int j, int k, int l) {
        if (!free_at(i,j) || !free_at(i+k, j+l)) return false;
        if (k != 0 && l != 0 && !corner_cutting)
            return free_at(i+k, j) && free_at(i, j+l);
        return true;
    };

    static const int dirs[8][2] = {{-1,0},{1,0},{0,-1},{0,1},{-1,-1},{-1,1},{1,-1},{1,1}};
    const double SQRT2 = std::sqrt(2.0);
    for (int i=0; i < rows; i++) {
        for (int j=0; j < cols; j++) {
            for (const auto &d : dirs) {
                if (CHECK_EDGE(i,j,d[0],d[1]))
                    add_edge(LOC(i,j,cols), LOC(i+d[0],j+d[1],cols),
                             (d[0] != 0 && d[1] != 0) ? SQRT2 : 1.0, state.g);
            }
        }
    }
    // Initialise the weight map here so getweights/getpath never see an
    // uninitialised property map.
    state.weightmap = get(edge_weight, state.g);

    std::cout << "Added " << num_vertices(state.g) << " vertices and "
              << num_edges(state.g) << " edges.\n";

    int index = gState.size()-1;
    std::cout << "State is " << index << std::endl;
    return index;
}


// Scanline polygon traversal shared by empty() and fill().
// Point rows are (row, col) pairs, matching getpath() output. The callback is
// invoked for every pixel (row, col) inside the polygon and returns false to
// stop early. Returns false if stopped early.
template<typename F>
static bool scanline(py::ssize_t rows, py::ssize_t cols, py::array_t<double> pyo_points, F visit)
{
    auto points = pyo_points.unchecked<2>();
    const int polyCorners = points.shape(0);
    if (polyCorners < 3) return true;
    auto polyR = [&](int k) {return points(k,0);};
    auto polyC = [&](int k) {return points(k,1);};

    std::vector<double> nodeR;
    nodeR.reserve(polyCorners);
    for (py::ssize_t c = 0; c < cols; c++)
    {
        nodeR.clear();
        int j = polyCorners-1;
        for (int i=0; i<polyCorners; i++)
        {
            if ((polyC(i) < (double) c && polyC(j) >= (double) c)
             || (polyC(j) < (double) c && polyC(i) >= (double) c))
                nodeR.push_back(polyR(i) + (c-polyC(i))/(polyC(j)-polyC(i))*(polyR(j)-polyR(i)));
            j = i;
        }
        std::sort(nodeR.begin(), nodeR.end());

        const double LOW = 0, HIGH = rows - 1;
        // Only use complete pairs; an odd count must never read past the end.
        for (size_t i=0; i+1 < nodeR.size(); i+=2) {
            double a = nodeR[i], b = nodeR[i+1];
            if (a > HIGH) break;
            if (b < LOW) continue;
            a = std::max(a, LOW);
            b = std::min(b + 0.5, HIGH);
            for (auto r = (py::ssize_t) a; r <= (py::ssize_t) b; r++)
                if (!visit(r, c)) return false;
        }
    }
    return true;
}

/* Approximate homotopy test: true if the polygon contains only `allowed` pixels. */
bool py_empty(py::array_t<uint8_t> pyo_image, py::array_t<double> pyo_points, uint8_t allowed=0)
{
    auto image = pyo_image.unchecked<2>();
    return scanline(image.shape(0), image.shape(1), pyo_points,
                    [&](py::ssize_t r, py::ssize_t c) { return image(r,c) == allowed; });
}

/* Rasterises a polygon into the image (sets pixels to 1). Mainly for debugging. */
void py_fill(py::array_t<uint8_t> pyo_image, py::array_t<double> pyo_points)
{
    auto image = pyo_image.mutable_unchecked<2>();
    scanline(image.shape(0), image.shape(1), pyo_points,
             [&](py::ssize_t r, py::ssize_t c) { image(r,c) = 1; return true; });
}


void py_dijkstra(int handle, py::array_t<uint32_t> pyo_p)
{
    tState *state = &get_state(handle);
    vertex_descriptor s = checked_loc(*state, pyo_p, "start");
    state->global_s = s;

    std::cout << "Search: " << s << "\n";
    std::cout << "Using " << num_vertices(state->g) << " vertices and "
              << num_edges(state->g) << " edges.\n";
    state->weightmap = get(edge_weight, state->g);
    state->p.resize(num_vertices(state->g));
    state->d.resize(num_vertices(state->g));

    dijkstra_shortest_paths(state->g, s,
        predecessor_map(boost::make_iterator_property_map(state->p.begin(), get(boost::vertex_index, state->g))).
        distance_map(boost::make_iterator_property_map(state->d.begin(), get(boost::vertex_index, state->g))));
    std::cout << "Did it " << std::endl;
}


// Returns the path to `end` as flat (row, col, row, col, ...) array. If
// penalty != 1, every edge on the path gets its weight multiplied by
// `penalty` (penalty method); with symmetric=True the reverse edge too.
py::array_t<uint32_t> py_getpath(int handle, py::array_t<uint32_t> pyo_p, double penalty=1.0, bool symmetric=false)
{
    tState *state = &get_state(handle);
    if (state->p.size() != num_vertices(state->g))
        throw std::runtime_error("cfsrouting: call dijkstra() before getpath()");
    vertex_descriptor e = checked_loc(*state, pyo_p, "end");

    if (state->p[e] == e && e != state->global_s) { // no path found
        return py::array_t<uint32_t>(0);
    }

    std::list<vertex_descriptor> shortest_path;
    for (vertex_descriptor v = e;; v = state->p[v]) {
        shortest_path.push_front(v);
        if (penalty != 1.0 && state->p[v] != v) {
            edge_descriptor e1; bool found;
            tie(e1, found) = edge(state->p[v], v, state->g);
            if (found)
                put(state->weightmap, e1, get(state->weightmap, e1) * penalty);
            if (symmetric) {
                tie(e1, found) = edge(v, state->p[v], state->g);
                if (found)
                    put(state->weightmap, e1, get(state->weightmap, e1) * penalty);
            }
        }
        if (state->p[v] == v)
            break;
    }

    py::array_t<uint32_t> result(shortest_path.size()*2);
    auto r = result.mutable_unchecked<1>();
    py::ssize_t k = 0;
    for (const auto pt : shortest_path) {
        r(k++) = DELOCY(pt, state->Acols);
        r(k++) = DELOCX(pt, state->Acols);
    }
    return result;
}


void py_getweights(int handle, py::array_t<double> pyo_image)
{
    auto weights = pyo_image.mutable_unchecked<2>();
    tState *state = &get_state(handle);
    if (weights.shape(0) != state->Arows || weights.shape(1) != state->Acols)
        throw py::value_error("cfsrouting: weights array must have the raster's shape");

    for (py::ssize_t r = 0; r < weights.shape(0); r++)
        for (py::ssize_t c = 0; c < weights.shape(1); c++)
        {
            vertex_descriptor v = LOC(r, c, state->Acols);
            out_edge_iterator out_i, out_end;
            double sum = 0;
            double N = 0;
            for (tie(out_i, out_end) = out_edges(v, state->g); out_i != out_end; ++out_i)
            {
                sum += get(state->weightmap, *out_i);
                N++;
            }
            weights(r,c) = (N==0) ? 0 : sum/N;
        }
}


PYBIND11_MODULE(cfsrouting, m)
{
    m.doc() = "Cellular free space routing on raster maps";

    m.def("fill", &py_fill, py::arg("image").noconvert(), py::arg("points"));
    m.def("empty", &py_empty, py::arg("image"), py::arg("points"), py::arg("allowed") = 0);
    m.def("graphFromBitmap", &py_graphFromBitmap,
          py::arg("image"), py::arg("walkable") = 0, py::arg("corner_cutting") = false);
    m.def("dijkstra", &py_dijkstra, py::arg("handle"), py::arg("start"));
    m.def("getpath", &py_getpath, py::arg("handle"), py::arg("end"),
          py::arg("penalty") = 1.0, py::arg("symmetric") = false);
    m.def("getweights", &py_getweights, py::arg("handle"), py::arg("weights").noconvert());
}
