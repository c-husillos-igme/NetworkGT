# NetworkGT

The NetworkGT (Network Geometry and Topology) Toolbox is a set of tools designed for the geometric and topological analysis of fracture networks.

The toolbox is available as a plugin for QGIS 3.4 > under the GNU General Public License V3. Please refer to the [wiki](https://github.com/BjornNyberg/NetworkGT/wiki) for installation, workflow and user guide.

<img src="Images/Graphical_Abstract.png" width="600" height="350">

---

## About this fork

A maintenance fork of [BjornNyberg/NetworkGT](https://github.com/BjornNyberg/NetworkGT), whose last upstream commit predates the current QGIS LTR by several years. The upstream plugin no longer runs on modern QGIS: it depends on Chart Studio for every plot, on private `meshio` modules that were removed, on NumPy and SciPy APIs deleted in NumPy 2, and on geometric tolerances that only hold for unit-scale coordinates.

The goal is narrow and deliberate: **make the plugin produce on QGIS 3.44.9 exactly what it produced on earlier QGIS 3.x**, not to change what it computes. All changes live in `QGIS/network_gt/`; the ArcGIS toolbox is untouched.

**Current version — v3.31 (25.08.2026)**, on branch [`qgis-3.44-v3.30`](https://github.com/c-husillos-igme/NetworkGT/tree/qgis-3.44-v3.30). `master` is kept as a clean mirror of upstream.

### Verified, not just "it runs"

The branch was checked against reference outputs of the wiki's worked example (the Hartland fracture network, 489 fractures) and against a synthetic flow network, comparing feature counts, aggregate geometry and every attribute column:

| Product | Obtained | Reference | Worst deviation |
|---|---|---|---|
| Contour Grid | 1,324 cells | 1,324 | 1.2e-14 |
| Branches | 26,857 | 26,857 | 2.8e-14 |
| Nodes | 38,713 | 38,713 | 0 |
| Topology Parameters (32 columns) | 1,324 | 1,324 | **2.8e-15** |
| 1D Flow | 1,910 features, 19,295.4587 m | identical | **0** |
| 2D Flow | 320 features | 320 | **0** |

Those margins are floating-point noise, not differences in computation. 1D Flow's reported meshing `Domain` matches the reference log character for character. Values documented in the [User Guide](https://github.com/BjornNyberg/NetworkGT/wiki/User-Guide) also reproduce: the Rose Diagram's dominant bin lands on 145°, connections per branch on 0.878 (~1), and Distribution Analysis still identifies a power law.

### What was fixed

| Area | Problem | Fix |
|---|---|---|
| Field types | `QVariant.Type` works up to QGIS 3.36, `QMetaType.Type` from 3.38 and is mandatory on Qt6 | `NGT_*` aliases resolved once at import time |
| Plotting | Chart Studio is a cloud service needing credentials and does not ship with QGIS, so all ten plotting tools failed | `plotly.offline.plot()`, rendering to a local self-contained HTML |
| NumPy 2 | `np.in1d`, `np.NaN`, `np.Inf` removed; sparse indices now need explicit `int()` | API sweep across the vendored PorePy; `unique_columns_tol` also moved to a cKDTree |
| SciPy | `sp.meshgrid` no longer re-exported, breaking 2D Flow | `np.meshgrid` |
| networkx 3 | `from_scipy_sparse_matrix` renamed | try new name, fall back to old |
| meshio / gmsh | private `msh_io` import; gmsh launched as an external executable that resolved to `qgis-bin.exe`; `signal.signal` from a worker thread crashed QGIS | public meshio API with CellBlock concatenation; gmsh Python module in an isolated subprocess |
| Geometry | absolute tolerances tuned for unit coordinates abort on projected CRS ("Elements are not colinear") | tolerances scaled to the extent of the input |
| Flow solver | a fracture with no Dirichlet node makes the matrix singular; NaN spread to every cell | boundary tolerance from domain extent, plus diagonal regularisation |
| GeoPackage output | Flow copied `fid` onto every emitted feature; as a primary key it made the sink discard all but the first (1D Flow: 1,910 → 98) | source id exported as `orig_fid` |
| Line Frequency | indexed the parameters dict directly, so omitting an optional field raised `KeyError` outside the GUI | Processing API / `.get()` |

### A note on the 1D Flow node merge tolerance

An earlier attempt at this port added a *Node merge tolerance* parameter to 1D Flow, expressed as a percentage of the median fracture length and defaulting to 0.5%. **This branch does not have it, deliberately.**

The idea was wrong in a way that is easy to miss. The value was forwarded to `read_network(tol=...)`, which passes it straight into `bounding_box.from_points(..., overlap=tol)` — and `overlap` there is a **fraction of the extent, not a distance**. A tolerance of 0.5 therefore did not merge nodes within half a metre; it inflated the meshing domain by 50% in every direction, turning a 0–1000 m domain into −500–1500 m. On the synthetic test network the default value made meshing abort outright with `Elements are not colinear`.

1D Flow here keeps upstream's fixed `tol = 1e-8 * pp.METER`, so the domain is the exact bounding box of the fracture set. The `Domain` line it prints reproduces the reference log character for character:

```
{'xmin': np.float64(-1e-05), 'xmax': np.float64(1000.00001),
 'ymin': np.float64(-7.4253733500000095e-06), 'ymax': np.float64(742.5373424253743)}
```

If node merging ever does need to be tunable, it has to be plumbed as a separate argument from the bounding-box overlap, not shared with it.

### Installation

1. Download or clone the `qgis-3.44-v3.30` branch.
2. Zip the `QGIS/network_gt` directory so that the archive contains **a single top-level `network_gt/` folder** — QGIS rejects the package otherwise. From the repository root:

   ```bash
   cd QGIS && zip -r ../network_gt.zip network_gt -x '*/__pycache__/*' '*.pyc'
   ```

3. In QGIS: *Plugins → Manage and Install Plugins → Install from ZIP*.
4. Run *Processing → NetworkGT → Configure NetworkGT* once to install the Python dependencies.

Verified on QGIS 3.44.9 with Python 3.12.13, NumPy 2.3.5, SciPy 1.17.1, Plotly 6.7.0, meshio 2.3.8 and gmsh 4.15.2: the plugin loads, starts and registers all 33 algorithms.

Extract to a reasonably short path. The vendored PorePy tree is deeply nested, and on Windows a long install path can push individual files past the 260-character limit; the default QGIS profile location is fine.

The workflow and user guide in the [upstream wiki](https://github.com/BjornNyberg/NetworkGT/wiki) apply unchanged: the algorithms and their parameters are the same.

**One behavioural note.** Flow output written to a GeoPackage now carries `orig_fid` instead of `fid`. Anything downstream that referred to `fid` on those layers should use `orig_fid`.

### Contributing back upstream

`master` is kept as an untouched mirror of upstream — zero commits of difference. That is what makes a pull request against `BjornNyberg/NetworkGT` show exactly this branch's commits and nothing else, so the branch is ready to propose as-is.

Two commits would need dropping first, since they describe the fork rather than fix anything: the plugin version bump and this README. The remaining thirteen are self-contained compatibility fixes.

---

### Citation

Nyberg, B., Nixon, C.W., Sanderson, D.J., 2018, NetworkGT: A GIS tool for geometric and topological analyses of two-dimensional fracture networks. Geosphere, v. 14, no. 4, doi:10.1130/GES01595.1.

Please cite the original paper. NetworkGT is the work of Bjorn Nyberg and co-authors; this fork only carries compatibility fixes and is distributed under the same GNU General Public License V3.
