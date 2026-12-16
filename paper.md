# Paper outline: Cellular Free Space Routing for AGILE

Working title: **"Raster-native alternative routes: homotopy-aware path enumeration and bottleneck mapping on arbitrary geospatial grids"**

Status: outline and planning notes, not draft text. Items marked **[verify]** need a check before submission.

---

## 0. Target venue and format

Based on the AGILE 2026 call (the 2027 call was not yet published when this was written, so re-check the dates and limits once it appears) [verify]:

| Track | Length | Published in AGILE: GIScience Series (Copernicus, open access)? |
|---|---|---|
| Full paper | 4,000 to 6,000 words | yes |
| Short paper | 2,000 to 3,000 words | yes |
| Poster | 500 to 1,000 words (extended abstract) | no |

Hard requirements that shape this paper:

- **Double-blind review.** Remove author names. Cite our own earlier work (Werner & Feld 2014; Feld et al. 2015; Werner, topology extraction) in the third person. The GitHub link must be anonymised for review, for example with anonymous.4open.science or a Zenodo draft.
- **AGILE Reproducible Paper Guidelines.** A *Data and Software Availability* section is mandatory, and papers without it are desk-rejected. A reproducibility review is done after acceptance, and there is a reproducibility award. This favours us, because the contribution is an open library and the experiments are cheap to run.
- **Submission type keyword** below the abstract. For us: *algorithm, software* (and possibly *analysis*).
- Word or LaTeX template from the AGILE site.

**Recommended track: full paper.** The library alone fits a short paper. The full paper has room for the novelty argument (Section 3) plus a benchmark on standard datasets and two geospatial case studies. If the evaluation in Section 5 is not ready in time, fall back to a short paper on the method plus one case study.

---

## 1. What CFS routing does today (code analysis)

The repository is a single pybind11 C++ extension (`src/module.cpp`, about 440 lines) wrapping the Boost Graph Library. It exposes six functions:

| Python function | C++ (`src/module.cpp`) | What it does |
|---|---|---|
| `graphFromBitmap(img, walkable=0)` | `py_graphFromBitmap`, l.53 | Builds an 8-neighbour directed grid graph (weights 1 and √2) over all pixels equal to `walkable`. Stores it in a global vector and returns an integer handle. |
| `dijkstra(handle, start)` | `py_dijkstra`, l.194 | Runs a one-to-all Dijkstra from `start` and caches the predecessor and distance maps in the global state. |
| `getpath(handle, end, penalty)` | `py_getpath`, l.217 | Backtracks the path to `end`. If `penalty != 1`, it multiplies the weight of every edge on the path (this is the *penalty method* for alternative routes). |
| `getweights(handle, out)` | `py_getweights`, l.267 | Writes the mean out-edge weight per pixel into a raster. After many penalty rounds this becomes a "how often was this cell used" map, which highlights bottlenecks and narrow passages. |
| `empty(img, poly, allowed)` | `py_empty`, l.141 | Scanline-fills the polygon spanned by two paths and returns `True` if it contains no obstacle pixel. Two paths whose enclosed region is empty are treated as **homotopic** (an approximation of homotopy). |
| `fill(img, poly)` | `py_fill`, l.291 | The same scanline fill, but it rasterises the polygon (for debugging). |

The research workflow is in the notebooks (`Demo_and_Testing.ipynb`, `Simplification.ipynb`, rendered in `docs/simplification.md`):

1. **Path library:** run Dijkstra and penalise the path, up to 2,000 times. Keep a new path only if `empty()` says it is not homotopic to any path already kept. This gives one representative per homotopy class.
2. **Shortest homotopic path:** randomised "triangle pruning" (string pulling). Repeatedly replace a sub-path with a Bresenham line if the region between them is empty, and accept the change if the path gets shorter.
3. **Bottleneck map:** `getweights()` after the penalty rounds, log-scaled and histogram-equalised.

`docs/docs.md` additionally promises A\*, ALT landmarks, and homotopy-constrained Douglas–Peucker. **None of these are implemented.** Either implement them or remove them from the docs before the repository becomes the paper's artefact.

### 1.1 Defects found (verified by building and probing the module)

> **Status:** all of these are fixed (PR #2), and the refactoring in Section 2 is implemented in PRs #3 to #6 (`cfsrouting.Grid`, `cfsrouting.homotopy`, `.alternatives`, `.simplify`, `.geo`).

I built the extension with GCC 13, Boost 1.83 and Python 3.13, and ran small probe maps. These defects should be fixed before any experiment numbers are produced:

1. **Does not compile on current toolchains.** `<iostream>` is missing (`std::cout` at l.60 and elsewhere). Adding `#include <iostream>` fixes it.
2. **Wrong vertex indexing for non-square rasters.** `LOC(y,x,Arows) = y*(Arows+1)+x` (l.18) uses the *row* count plus 1 as the row stride. The stride must be the *column* count. On a 5×20 map, a query from (0,0) to (0,19) returned a 4-pixel path ending at (3,1), because vertex ids collide. All published examples are square (20×20 and 100×100), which is why this went unnoticed. Real geodata is almost never square.
3. **The `penalty` argument is ignored.** l.237 always multiplies by 2. A probe with `penalty=1.1` and `penalty=5.0` produced identical weight maps. The notebooks pass 1.1 or 2, so the reported behaviour is always ×2.
4. **Penalty is applied in one direction only.** `edge(p[v], v)` penalises the forward edge, and the reverse edge stays cheap. The graph is `directedS` with both directions inserted separately. Decide whether this asymmetry is intended, and document it.
5. **Diagonal corner cutting.** An agent can move diagonally between two obstacle pixels that touch at a corner. A probe on a 3×3 map with obstacles at (0,1) and (1,0) returned the path (0,0)→(1,1). This leaks through 1-pixel diagonal walls, which is wrong for indoor plans and for homotopy.
6. **Axis convention mismatch.** `getpath` returns (row, col). `empty`/`fill` index `image(pixelX, pixelY)` with the polygon's first column used as the row and loop over `shape(1)` as y. The notebooks then plot `path[:,0]` as x. This only works on square maps. Pick (row, col) everywhere, or use world coordinates (see Section 2).
7. **Odd scanline intersections.** `py_empty`/`py_fill` read `nodeX[i+1]` when `nodeX.size()` is odd. That happens when a vertex lies exactly on a scanline, which is common because path vertices are integers. This reads out of bounds.
8. **Global state and lifetime.** `gState` is a global `std::vector<tState>` that only grows (l.51). There is no free and no bounds check on `handle` (the TODOs at l.196 and l.219). `getweights` before `dijkstra` reads an uninitialised `weightmap`. Each `graphFromBitmap` also copies the whole graph (`state.g = _g`, then `push_back`).
9. **Notebook `length()` is not path length.** `np.sqrt(np.sum(x*x))` is the norm of all displacement vectors stacked together, not the sum of segment lengths. On `uint32` input, `np.diff` also underflows. That is the `RuntimeWarning: overflow` in `docs/simplification.md`. The simplification therefore optimises the wrong objective.
10. **Dead code.** `multiply`, the commented `py_multiply`, the `spatialfacet` block (l.390–441), `picojson.h` (unused, 1,174 lines) and `polyfill.hpp` (only comments) should go.

---

## 2. Refactoring the code for reuse

The goal is a library that a GIScience reader can `pip install` and use on a GeoTIFF in five lines. That is also what the AGILE reproducibility reviewers will try.

### 2.1 Packaging and build (`setup.py`, `Makefile`, `src/Makefile`)

- Replace `setup.py` with a `pyproject.toml` using **scikit-build-core** or **pybind11's setuptools helpers**. Set real metadata (the current `description='Follows'`), a version, and a licence classifier.
- Remove the `sudo make` instruction from the README (it installs into system Python in develop mode). Use `pip install .`
- Build wheels with **cibuildwheel** in GitHub Actions for Linux, macOS and Windows, so users do not need Boost headers. Boost Graph is header-only, so the wheels can vendor the headers through the build system.
- Add CI that builds, runs the tests, and executes the notebooks (with `nbmake` or `pytest --nbmake`).
- Archive each release on **Zenodo** to get a DOI for the Data and Software Availability section.

### 2.2 C++ core: split by responsibility (`src/module.cpp`)

Split the 440-line file into a header-only core with no Python dependency, plus a thin binding layer:

```
src/
  cfs/grid_graph.hpp     // Grid class, neighbourhoods, cost model
  cfs/search.hpp         // Dijkstra, A*, (later) ALT
  cfs/penalty.hpp        // penalty method, alternative path generation
  cfs/raster_ops.hpp     // scanline fill, emptiness test (one implementation)
  bindings.cpp           // pybind11 only
```

Concrete changes:

- **Replace handles and `gState` with a class.** Expose `py::class_<GridGraph>` with RAII so Python's garbage collector frees graphs. Methods: `shortest_path(s, t)`, `shortest_path_tree(s)`, `penalise(path, factor)`, `reset_weights()`, `usage_map()`. This removes the global state (l.39–51), the missing bounds checks, and the uninitialised-weightmap bug.
- **Use an implicit grid graph instead of `adjacency_list`.** The neighbours of a pixel are computable. Storing them explicitly costs about 8 edges × (pointer + double) per pixel. An implicit graph plus a flat `std::vector<float>` of edge multipliers (8 per cell) lets the code handle 10⁸-pixel rasters. BGL's `grid_graph` or a hand-written Dijkstra with a binary heap and a `std::vector<uint32_t>` predecessor array are both options. Benchmark before and after for the paper.
- **One emptiness/fill kernel.** `py_empty` and `py_fill` duplicate the scanline code (l.141–191 vs. l.291–346). Make one templated `scanline(poly, visitor)` and derive both from it. Fix the odd-count case and the x/y convention there, once.
- **Configurable neighbourhood.** Use a template parameter or runtime option for 4, 8 or 16 neighbours, with a `no_corner_cutting` flag (fixes defect 5). 16-neighbour grids reduce the metric distortion of 8-neighbour paths, which is a known weakness of raster routing.
- **Cost rasters, not only binary masks.** Accept `walkable` as a boolean mask **or** a `float32` cost raster. The edge weight is then `length × (c(u)+c(v))/2`, and `inf` or `NaN` means blocked. This one change opens most of the outdoor use cases in Section 4 (slope, land cover, risk).
- **Make `penalty` a real parameter** (defect 3). Offer multiplicative and additive penalties and optional symmetric penalisation (defect 4).
- **A\* with an octile heuristic** for point-to-point queries. The penalty loop currently runs a full one-to-all Dijkstra per iteration, which is the main runtime cost of the 2,000-iteration loop.
- **Release the GIL** (`py::gil_scoped_release`) in search calls, so users can run batches in Python threads.
- **Replace `std::cout`** with an optional `verbose` flag or Python `logging`. The current output prints six lines per call inside a 2,000-iteration loop.
- **Return NumPy arrays of shape (n, 2)** instead of flat arrays that callers must `reshape(-1,2)`.

### 2.3 Python layer: move the notebook algorithms into the package

Create `cfsrouting/` as a Python package around the compiled `_core` module:

- `cfsrouting/homotopy.py`: `same_homotopy(path_a, path_b, mask)` (wraps `empty`) and `HomotopyLibrary`, the de-duplicating path collection from the notebooks.
- `cfsrouting/alternatives.py`: `penalty_alternatives(grid, s, t, max_iter, factor, max_classes, stretch_limit)`. This returns one representative per homotopy class, plus stretch and overlap statistics. It also defines a stopping rule, which the notebooks lack (they run a fixed 2,000 iterations).
- `cfsrouting/simplify.py`: string pulling (the randomised triangle pruning, plus a deterministic funnel-style version) and homotopy-constrained Douglas–Peucker (promised in `docs/docs.md`). Fix `length()` (defect 9) and cast to `float64` before `np.diff`.
- `cfsrouting/geo.py`: **georeferencing.** Read a GeoTIFF with `rasterio`, keep the affine transform and CRS, accept start and end points in world coordinates, and return paths as `shapely.LineString` or GeoJSON in the raster CRS. This is what turns a robotics-style tool into a GIS tool. Also add `rasterize(gdf)` to build masks from vector data such as OSM indoor and buildings.
- `cfsrouting/bottleneck.py`: the `getweights` usage map as a first-class product, returned as a georeferenced raster.
- Optional: a QGIS Processing plugin wrapper. It is cheap once `geo.py` exists, and it is attractive to the AGILE audience.

### 2.4 Tests and documentation (`tests/test.py`, `docs/`)

- Turn `tests/test.py` (currently a random script with no asserts) into pytest tests. Include regression tests for each defect in Section 1.1: a non-square raster, a penalty factor, corner cutting, odd scanline intersections, and a known-homotopy pair on a map with one obstacle.
- Add a property test: on random obstacle maps, `same_homotopy` must agree with an exact winding-number or h-signature test for simple polygonal obstacles. This doubles as the validation experiment in Section 5.
- Keep the notebooks, but make them import only the public API. Move images from `docs/` into a generated gallery.

---

## 3. Research gaps and novelty positioning

### 3.1 Prior own work (cite in the third person)

- Werner & Feld (2014), *Homotopy and alternative routes in indoor navigation scenarios* (IPIN) [verify venue]: homotopy-based definition of indoor alternative routes plus the penalty method on bitmaps.
- Feld, Werner, Schönfeld & Hasler (2015), *Archetypes of alternative routes in buildings* (IEEE): archetypal analysis on penalty-generated route sets over four bitmap floor plans.
- Werner, *Topology extraction from occupancy grids* [verify year and venue]: a contraction pyramid over 8-neighbour grid graphs, giving height-scaled shortest paths and component-sequence route equivalence.

The new paper must therefore **not** claim "penalty + homotopy on bitmaps" as new. Claim what has changed since then.

### 3.2 Neighbouring literature

- **Alternative routes on road networks:** penalty method (Kobitzsch et al.), plateaus / choice routing, via-node methods (Abraham et al.), Pareto routes (Delling & Wagner), surveys (Bast et al.). These all operate on sparse road graphs, with no notion of free space or homotopy.
- **Homotopy-aware planning in robotics:** h-signatures and homology classes (Bhattacharya, Kumar & Likhachev), randomised homotopy-class discovery for socially-aware navigation (arXiv:1510.08233), and topology-aware planners on occupancy maps. These are exact, but need obstacle representative points and complex-analysis integrals or a triangulation. They rarely come as GIS tools.
- **Shortest homotopic paths / string pulling:** funnel algorithm (Lee & Preparata; Hershberger & Snoeyink), any-angle grid search (Theta\*, Anya). Exact, but on triangulations or with line-of-sight checks.
- **Raster least-cost paths in GIS:** cost-distance (`r.walk`, ArcGIS Cost Path), least-cost corridors and circuit theory (Circuitscape) in landscape ecology. Mainstream in GIScience, but they give **one** optimal path or a diffuse corridor, not a set of *topologically distinct* alternatives.
- **Indoor navigation models:** IndoorGML navigation graphs, visibility graphs, navigation meshes, grid models. Raster indoor models are known to be simple but are criticised for metric distortion and a lack of topology.
- **Route diversity and redundancy** in transport resilience: network-based only.

### 3.3 Gaps to claim (pick two or three as the paper's contributions)

1. **Topologically distinct alternatives on raster cost surfaces in GIS.** GIS least-cost tools return one path or a continuous corridor. Circuit theory gives current density but no discrete alternatives. There is no raster-native, GIS-integrated method that returns *k homotopically distinct* routes with their costs. This is the main gap, and the bridge from indoor maps to landscapes.
   **Caveat and resolution.** Homotopy needs obstacles. A continuous cost surface (slope from a DEM, a resistance raster) has no blocked cells, so every route is homotopic to every other and the penalty method plus homotopy filter returns a single route (`tests/test_persistence.py::test_homotopy_alone_finds_one_class_on_a_dem`). The gap is only closed by **persistent alternatives** (Section 6.2): routes that are distinct over a long range of obstacle levels of the cost surface. This definition is the novelty that makes the landscape use cases (Section 4, items 3 and 5) work, and it reduces to plain homotopy on binary masks.
2. **The penalty usage map as a bottleneck indicator.** After n penalty rounds, the mean out-edge weight concentrates in cells that every homotopy class must pass through: doors, mountain passes, straits, wildlife pinch points. Compare it against betweenness centrality on the grid graph and against Circuitscape current density. A cheap, parameter-light *pinch-point map* is a GIScience contribution in its own right. Caveat found in the implementation: start and end cells lie on every route, so they dominate the raw map (visible in `docs/simplification.md`). The normalisation in Section 6.1 (sampled pairs, endpoint exclusion, per-pair fraction of k homotopy-distinct routes, shortest-path betweenness as null model) addresses this and is part of the contribution.
3. **An approximate homotopy test by scanline emptiness, with characterised error.** It is simple and fast, and needs no triangulation. The precise statement, established while implementing `tests/test_homotopy_validation.py`: the even-odd fill decides whether the loop formed by the two paths winds around every obstacle an *even* number of times. In other words, it is a **homology-mod-2 test**. It equals the exact winding-number test whenever the loop is simple (non-crossing paths). In a first run on 40 random maps, it agreed with exact winding numbers on all 12,000 path pairs from the penalty method, including 9,920 non-simple loops. Its counterexample is a loop winding twice around an obstacle. Contribution: state this result, prove it, and quantify how rarely penalty-generated paths hit the even-winding case.

4. **Homotopy class discovery rate of the penalty method.** How many iterations does it take to find the k cheapest classes, as a function of the penalty factor? The 2015 paper used fixed route counts. An empirical curve plus a stopping rule (for example, stop after m iterations without a new class or once stretch exceeds τ) is new and practically useful.
5. **Reproducible open implementation.** Georeferenced I/O, wheels, and a Zenodo DOI. This counts for AGILE (FAIR and reproducibility are explicit topics), but it is not a contribution on its own.

**Suggested one-sentence claim:** *We show that a raster-native combination of penalty-based route generation, scanline homotopy testing and string pulling yields k topologically distinct least-cost routes and a bottleneck map on arbitrary geospatial cost rasters, at interactive speed, and we release it as a reproducible open-source GIS tool.*

---

## 4. Use cases beyond the indoor hall example

Each use case needs only a mask or cost raster plus start and goal points. Ordered by how well they fit an AGILE audience:

1. **Indoor evacuation and accessibility.** Distinct escape routes from a room, and which doors are single points of failure (bottleneck map). Wheelchair variant: erode the free space by the wheelchair radius (morphological erosion), then route, which shows which classes disappear.
2. **Pedestrian routing in open urban space.** Plazas, parks and station concourses, where graph-based pedestrian networks have no edges. Rasterise OSM buildings and barriers, and get alternatives around building blocks.
3. **Wildlife corridors and landscape connectivity.** Resistance raster from land cover. Distinct corridors between habitat patches, with the bottleneck map compared to Circuitscape pinch points. This is a strong GIScience use case with an established comparison baseline.
4. **Maritime routing.** Land mask plus bathymetry or traffic density. Distinct passages around islands and straits (Danish straits, Aegean), with the bottleneck map flagging chokepoints.
5. **Hiking and off-road or emergency access.** Cost from slope (Tobler's hiking function) and land cover. Distinct valley routes and the passes they share.
6. **Flood and hazard-aware evacuation.** Mask from a Sentinel-1 flood extent. Which escape-route classes survive the flood, compared with the dry-day route set (a resilience indicator).
7. **Planetary rover traverse planning.** A traversability mask from slope and roughness. Distinct traverses around craters (a niche, but visually compelling).
8. **Robotics occupancy grids.** A direct reuse with standard benchmarks. Useful mainly for validation and comparison with the robotics homotopy literature.

For the paper, choose **one indoor case (1)** for continuity with prior work, **one landscape case (3 or 5)** to show generality, and use **(4)** if time permits.

---

## 5. Datasets and data types

### 5.1 Data types the library should accept

| Data type | Example | Code change needed |
|---|---|---|
| Binary occupancy mask (`uint8`) | floor plans, land/sea mask | none (current), after fixing defects |
| Multi-class label raster | land cover classes with "walkable" set | accept a set of walkable values or a lookup table |
| Continuous cost raster (`float32`) | slope cost, resistance surface, risk | cost-weighted edges (Section 2.2) |
| Georeferenced raster | GeoTIFF / COG | `geo.py` with rasterio (Section 2.3) |
| Vector to raster | OSM indoor, building footprints | `rasterize()` helper |
| Probabilistic occupancy | SLAM maps with p(occupied) | threshold or cost = −log(1−p) |
| Multi-level / 2.5D | floor stacks connected at stairs and lifts | extra inter-layer edges; homotopy test becomes per-layer (open question) |
| Time-varying rasters | flood progression, crowd density | re-weighting between runs (penalty infrastructure already does this) |

### 5.2 Candidate datasets

Synthetic and benchmark (validation and runtime):
- **Moving AI Lab grid benchmarks** (Sturtevant 2012): street maps (rasterised city maps), rooms, mazes, random-obstacle maps, with standard scenario files. Allows comparable runtime numbers [verify licence].
- **Synthetic random polygon maps** with known obstacle count, generated by the existing `fill()`. Gives ground truth for the number of homotopy classes, for the validation of gap 3.

Indoor:
- **CubiCasa5K** (5,000 annotated floor plans) or **Structured3D / Zillow Indoor**, rasterised [verify licences].
- **ISPRS Benchmark on Indoor Modelling** point clouds, sliced into occupancy grids.
- **OpenStreetMap indoor** (Simple Indoor Tagging) for public buildings, such as stations and universities.
- Robotics occupancy maps (Intel Research Lab, Freiburg building 079) from the public SLAM datasets.

Outdoor and landscape:
- **Copernicus DEM GLO-30** for slope and Tobler cost.
- **ESA WorldCover 10 m** or **CORINE Land Cover** for resistance surfaces.
- Published **Circuitscape example resistance rasters** for the direct comparison in gap 2.
- **OSM buildings and barriers**, rasterised at 0.5 to 1 m, for urban open spaces.
- **GEBCO / EMODnet bathymetry** with a coastline mask for maritime, plus **EMODnet vessel density** as a cost or validation layer.
- **Copernicus EMS rapid mapping flood extents** or Sentinel-1 derived flood masks for hazard scenarios.

---

## 6. Paper structure with word budget (full paper, ≈5,500 words)

| § | Section | Words | Content |
|---|---|---|---|
| — | Abstract + Submission type + Keywords | 200 | Problem, method, two case studies, open tool. *Submission type: algorithm, software.* |
| 1 | Introduction | 600 | One optimal route is not enough (resilience, choice, evacuation). Raster data is the native format for free space and cost surfaces. List the contributions (Section 3.3). |
| 2 | Related work | 800 | Alternative routes on networks; homotopy in robotics; raster least-cost paths and circuit theory in GIS; indoor navigation models; own prior work (third person). End with a gap table: rows are methods; columns are raster-native, distinct alternatives, cost surface, bottleneck output, GIS-ready. |
| 3 | Method | 1,500 | 3.1 Grid graph and cost model (neighbourhoods, no corner cutting). 3.2 Penalty iteration and stopping rule. 3.3 Scanline homotopy test, its conditions and counterexample (figure). 3.4 Persistent alternatives on continuous cost surfaces (see Section 6.2), with a persistence-diagram figure. 3.5 String pulling to shortest homotopic representative. 3.6 Homotopy bottleneck score (see Section 6.1). Pseudocode for the main loop. |
| 4 | Implementation | 400 | C++ core and Python API, georeferencing, complexity, memory. Short code listing (five lines from GeoTIFF to GeoJSON). |
| 5 | Evaluation | 1,200 | 5.1 Homotopy test agreement with exact h-signature on synthetic maps (confusion matrix by obstacle count and resolution). 5.2 Class discovery rate versus penalty factor (curves). 5.3 Runtime and memory versus raster size (Moving AI maps; Dijkstra vs. A\*; explicit vs. implicit graph). 5.4 Path quality: stretch of string-pulled paths versus exact shortest homotopic paths. 5.5 Persistent alternatives: stability of the kept set under DEM noise, resolution and cost function. |
| 6 | Case studies | 700 | Indoor evacuation (distinct exits plus door bottlenecks). Landscape corridor (distinct corridors plus pinch points versus Circuitscape). Maps as the main figures. |
| 7 | Discussion and limitations | 300 | Resolution dependence; approximate homotopy (crossing paths, 3D); penalty bias near the start (as noted in `docs/docs.md`); multi-level buildings; no guarantee of finding all classes. |
| 8 | Conclusion | 150 | |
| — | Data and Software Availability | 150 | **Mandatory.** Zenodo DOI for the code release, a Docker image or wheel, notebooks that regenerate every figure, dataset sources with licences and access dates, and a script that downloads them. |

### 6.1 Method detail: homotopy bottleneck score (implemented in `cfsrouting.bottleneck`)

The raw penalty usage map is dominated by the start and goal cells and mixes route convergence
with plain shortest-path centrality. The normalised score fixes both:

- **Sampling.** Draw N start-goal pairs p = (s_p, t_p) uniformly from connected free cells, with
  |s_p - t_p| > 2r + 1 (sampled betweenness).
- **Per-pair normalisation with endpoint exclusion.** For each pair, compute up to k
  homotopy-distinct routes R_p (k_p = |R_p|) with the penalty method. Ignore cells within
  distance r of s_p or t_p. Then

  b_k(c) = (1/N) Σ_p |{ρ ∈ R_p : c ∈ ρ}| / k_p ∈ [0, 1].

- **Null model.** b_1 is the same score with the shortest path only. This is sampled
  shortest-path betweenness on the grid.
- **Contrast.** ratio(c) = b_k(c) / b_1(c) is 1 at cells that every alternative must use (doors,
  passes, straits) and about 1/k at cells in open space that only shortest paths happen to cross.
  The excess b_k − b_1 marks corridors that only alternatives use.

Parameters N, k, r and the seed are exposed. Expected results: on a two-room map with a
one-cell door, the door gets ratio exactly 1 (`tests/test_bottleneck.py`). Open-space cells on
shortest paths get ratio < 1. For the evaluation, report the score's sensitivity to N, k and r,
and its rank correlation with Circuitscape pinch points on the landscape case. Multi-cell
bottlenecks spread their score over their width. On the open three-obstacle hall
(`docs/simplification.md`), which has no true bottleneck, both scores concentrate on obstacle
edges, because raster shortest paths hug walls. A clearance-aware cost (for example the height
from the contraction pyramid in the authors' topology-extraction work) should be evaluated
as a remedy. Aggregating over connected components of
high-ratio cells (or smoothing) is a natural extension.

### 6.2 Method detail: persistent alternatives on continuous cost surfaces (implemented in `cfsrouting.persistence`)

**Problem.** Homotopy classes are defined relative to obstacles. On a DEM-derived cost raster nothing is blocked, so all routes are equivalent. Picking an obstacle threshold (for example slope > 30°) works but is arbitrary, and the number of classes changes with it.

**Idea.** Use all thresholds at once. The sublevel filtration of the cost raster c is the nested family of free spaces F_τ = {x : c(x) ≤ τ}, with obstacles O_τ = {x : c(x) > τ}. Lowering τ grows the obstacles, so homotopy in F_τ becomes finer and routes become infeasible. An alternative is meaningful if it is distinct over a **long range** of τ, in the spirit of persistent homology (Edelsbrunner, Letscher & Zomorodian 2002; Edelsbrunner & Harer 2010). Persistent homology of the cost raster itself is well known in GIS for terrain (peaks, passes and their prominence). **Closest prior work, must be cited and distinguished:** Bhattacharya, Ghrist & Kumar (2015), *Persistent homology for path planning in uncertain environments*, IEEE Transactions on Robotics 31(3) (preprint: https://www2.math.upenn.edu/~ghrist/preprints/persistence_planning.pdf). They filter an occupancy-probability map by threshold and track the persistence of homology classes of paths, so the core idea (persistence of path classes over an obstacle filtration) is not ours. What we can claim: (a) a raster-native, closed-form **pair persistence** p = M − max(h) computed with the scanline fill, with no h-signatures or complex-analysis integrals; (b) its use on GIS cost surfaces (DEM, resistance) with costed routes and an elder rule by route cost; (c) a GIS-ready open implementation. Read their paper before writing Section 3.4 and check whether (a) is a special case of their construction [verify].

**Definitions.** For routes r, s from start to goal:

- **Height** h(r) = max_{x ∈ r} c(x). The route lies in F_τ for τ ≥ h(r). (For a hiking cost this is the steepest step the route takes.)
- **Separation** M(r, s) = max of c over the region enclosed by the loop r · s⁻¹ (including both routes). For τ < M(r, s) an obstacle cell lies between the routes, so they are not homotopic in F_τ. For τ ≥ M(r, s) the enclosed region is free, so they are.
- Both routes exist and are distinct exactly for τ ∈ [max(h(r), h(s)), M(r, s)). The **pair persistence** is p(r, s) = M(r, s) − max(h(r), h(s)) ≥ 0, with birth M and death max(h). A scale-free variant is the ratio M / max(h).
- **Elder rule.** Rank candidate routes by cost. A route's persistence is its smallest pair persistence against all cheaper kept routes, and the cheapest route has infinite persistence. Keep routes with persistence above a threshold, or read the threshold off the gap in the persistence diagram (birth against death of every candidate).

**Properties.**
- On a binary map (blocked = ∞, free = constant) M is ∞ if an obstacle lies between the routes and finite otherwise, so the persistent alternatives are exactly the homotopy classes of Section 3.3. The method generalises the indoor case and does not replace it.
- Parallel routes on a monotone slope have p = 0 (the enclosed terrain is lower than the upper route). A massif between two valleys gives p ≈ massif height minus the pass height of the higher route. DEM noise gives small p.
- It inherits the parity limitation of the scanline test (exact for non-crossing routes).
- It depends only on the order and differences of cost values. The ratio variant is invariant to rescaling the cost.

**First result (synthetic, `tests/test_persistence.py`).** A 120 × 160 DEM with a 300 m hill between two valleys and slope cost 1 + 2·slope². Without noise, 100 penalty candidates give exactly two routes with persistence > 0, one on each side of the hill (p = 223). With Gaussian noise (σ = 1.5 m) the diagram has one far point (p = 407, the other side of the hill) and noise up to p = 49, so any threshold in the gap gives the same two routes. Runtime is about 1 to 3 s in pure Python, dominated by O(m²) separation tests (each restricted to the routes' bounding box).

**Open points for the paper.**
- Candidate generation still uses the penalty method, so a persistent alternative the penalty method never finds is missed. The `levels` option adds penalty runs on F_τ for chosen τ, which steers routes below a given height. Evaluate how much it adds.
- Pair persistence against the elder is a simplification of class persistence in the full filtration (where a class can be represented by different routes at different levels). Compare with an explicit level sweep on synthetic maps.
- The cost function shapes the diagram (slope² amplifies noise). Report results for Tobler time and for a smoothed DEM.
- Relation to terrain prominence: for a single isolated peak between two valley routes, p should equal the peak's height above the higher route's pass, which gives a sanity check against a standard prominence computation.

Figures (at most 6 to 7): pipeline overview; counterexample for the homotopy test; persistence diagram with the kept routes on a DEM; class discovery curves; runtime plot; indoor case map; landscape case map with bottleneck overlay.

---

## 7. Work plan to submission

1. Fix the defects in Section 1.1, with regression tests (prerequisite for every number in the paper).
2. Refactor per Section 2. The minimum for the paper is the class API, cost rasters, A\*, georeferencing and the Python package.
3. Build the synthetic validation (5.1) and discovery-rate experiment (5.2).
4. Run the runtime benchmark (5.3) on Moving AI maps.
5. Run the two case studies (Section 6).
6. Write. Prepare the anonymised repository link and the Zenodo release.
7. Self-check against the AGILE reproducibility checklist before submitting.

## 8. Open questions for the authors

- Full paper or short paper, given the time to the 2027 deadline?
- Which landscape case: the wildlife corridor (strong baseline, Circuitscape) or hiking/slope (simpler data)?
- Is the one-directional penalty (defect 4) a deliberate design choice?
- Should multi-level indoor routing be in scope, or left as future work?
- Persistent alternatives (Section 6.2): report persistence in cost units, as a ratio, or both? And should the hiking case use real Copernicus GLO-30 tiles (needs a download script) or start from a synthetic DEM?

---

### Sources consulted

- AGILE 2026 call for papers: https://www.agile-online.org/conference-2026/call-for-papers-2026
- Feld, Werner, Schönfeld, Hasler, *Archetypes of Alternative Routes in Buildings*: https://martin.bgd.ed.tum.de/pdf/2015_ARCHETYPESAlternativeRoutes_Werner.pdf
- Werner, *Topology Extraction from Occupancy Grids*: https://martin.bgd.ed.tum.de/pdf/2018_werner2018topology_Werner.pdf
- *A Fast Randomized Method to Find Homotopy Classes for Socially-Aware Navigation*: https://arxiv.org/pdf/1510.08233
