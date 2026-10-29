::: cafe.data.FateAnnData

### Notebook visualization

Install `cafe-cellxgene` in the notebook kernel environment, then launch a snapshot:

```python
server = fadata.launch_cellxgene(use_cellxgene_cafe=True, port=5020, wait=False)
# After browsing:
server.terminate()
server.wait()
```

`wait=False` returns a Popen-compatible process after HTTP readiness (bounded by
`startup_timeout=120`). The default `wait=True` remains blocking. Temporary snapshots
are unique and removed after server exit unless `keep_file=True`; an explicit
`tmp_filename` must not exist. Browser changes are not written back to `fadata`.
Use `conda_env` for an installed launcher in another environment.

For trajectories without a saved embedding projection, prepare it explicitly before
launching, for example `cafe.plot.plot_trajectory(fadata, basis="X_umap", color="clusters")`.
