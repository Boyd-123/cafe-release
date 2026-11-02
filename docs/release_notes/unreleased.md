## Unreleased <span class="cafe-release-date">In development</span>

**Added**

- Notebook cellxgene launch with `wait=False`, bounded HTTP readiness, safe temporary snapshots, and process-based shutdown.
- Phlower conda adapter with native branch projections, optional native-result export, annotation-guided terminal selection, and a Pancreas STREAM notebook.
- Time wrapper plotting via `plot_wrapper(mode="sankey" | "time_graph")`, with raw-weight ribbons or count-scaled nodes and matching-fraction edges; TOME preserves backward ancestor support.
- Python TOME core: backward kNN ancestor-support medians, a stage-specific Time graph strategy, and a dyngen example. No cell-level transports or Seurat integration are implied.
- Waddington-OT and moscot adapters with separate conda environments, cell-aligned transport maps, and a dyngen comparison notebook.
- The `timezone` strategy: Waterfall-style per-source-cell aggregation, cross-time cell-type milestones, and time-based cell progressions.
- `plot_sankey()` for visualizing raw temporal transport mass.
- Expanded visualization tutorial with categorized examples and trajectory preparation guidance.
- Add cafe-cellxgene plugin code and tutorial docs.

**Changed**

- Added concise processing-step comments to Time plotting; the legacy `cafe.plot.plot_sankey` entry uses `typing_extensions.deprecated` with `FutureWarning`, pointing to `plot_wrapper(mode="sankey")` and respecting existing warning filters.
- Moved Sankey implementation to `_wrapper_plots/time.py`; the previous `cafe.plot.plot_sankey` import remains compatible.
- TOME milestone nodes now use cell clusters: merge time-specific states, deduplicate cluster links, and hide same-cluster persistence while preserving original temporal support tables.
- Moved time-trajectory construction into `_time_trajectory` strategies; the default `base` preserves existing behavior.
- Marked saved time-trajectory results with the `time` wrapper type.

**Fixed**

- Forwarded time-strategy selection and parameters through `add_trajectory_by_type()`.
- Fixed point-only progression conversion, including entirely unmatched time trajectories.
- Fixed misplaced milestone labels, repeated titles, and inherited node colors in multi-model comparisons.
- Isolated STREAM cell and density views and their temporary annotations/layouts from the input object.
- Preserved user/model pseudotime columns and categorical colors/order during STREAM plotting.
