from copy import deepcopy
from typing import Optional

import anndata as ad
import numpy as np

try:
    # for docker and standalone execution
    from method_decorator import method_info
    from preprocess_pipeline import preprocess_pipeline
except ImportError:
    # for the CAFE package
    from cafe.method.function.method_decorator import method_info
    from cafe.method.function.preprocess_pipeline import preprocess_pipeline


@method_info(
    name="Cell2fate",
    version="0.0.1",
    description="Cell2fate infers RNA velocity modules to improve cell fate prediction",
    wrapper_type="velocity",
    doi="10.1038/s41592-025-02608-3",
    github_url="https://github.com/BayraktarLab/cell2fate",
    use_gpu=False,
    cpu_parallelization=True,
    available=True,
)
def cell2fate(
    adata: ad.AnnData,
    repreprocess: bool = True,
    repreprocess_kwargs: Optional[dict] = None,
    n_modules: Optional[int] = None,#模块数目
    use_gpu: bool = False,
    train_kwargs: Optional[dict] = None,
    posterior_kwargs: Optional[dict] = None,
):
    """Infer RNA velocity with Cell2Fate while retaining every input cell.

    Args:
        adata: AnnData with raw counts in the ``spliced`` and ``unspliced`` layers.
        repreprocess: Filter genes and normalize ``X`` for feature selection.
        repreprocess_kwargs: Gene filtering options ``min_shared_counts`` (20) and
            ``n_top_genes`` (2000). Set ``n_top_genes=None`` to disable variable gene selection.
        n_modules: Number of dynamical modules. By default, estimate it with Leiden clustering.
        use_gpu: Default device setting for training and posterior sampling.
        train_kwargs: Options for model training, such as ``max_epochs`` and ``batch_size``.
            The default batch size is 128.
        posterior_kwargs: Sampling options such as ``num_samples`` (30) and
            ``batch_size`` (128). Samples are reduced to means in groups of three.

    Returns:
        A CAFE velocity trajectory dict with the trained gene indices and latent time in hours.
    """
    import cell2fate as c2f
    import scvelo as scv

    # 1. preprocess
    missing_layers = {"spliced", "unspliced"}.difference(adata.layers)
    if missing_layers:
        raise ValueError(f"Cell2Fate requires raw count layers: {', '.join(sorted(missing_layers))}")

    if repreprocess:
        gene_options = {"min_shared_counts": 20, "n_top_genes": 2000, **(repreprocess_kwargs or {})}#共享计数小于 20 的基因
        n_top_genes = gene_options.pop("n_top_genes")
        scv.pp.filter_genes(adata, **gene_options)
        if adata.n_vars == 0:
            raise ValueError("No genes passed Cell2Fate filtering. Lower min_shared_counts or supply prefiltered counts.")
        # Normalize X for gene selection while keeping the raw count layers.
        preprocess_pipeline(adata, style="scanpy", if_log=False)#保留原始计数
        if n_top_genes is not None and adata.n_vars > n_top_genes:
            scv.pp.filter_genes_dispersion(adata, n_top_genes=n_top_genes)

    # 2. execute method
    model_class = c2f.Cell2fate_DynamicalModel
    model_class.setup_anndata(adata, spliced_label="spliced", unspliced_label="unspliced")
    if n_modules is None:
        n_modules = c2f.utils.get_max_modules(adata)
    model = model_class(adata, n_modules=n_modules)
    train_options = {"batch_size": 128, "use_gpu": use_gpu, **(train_kwargs or {})}
    model.train(**train_options)

    posterior_means = _sample_posterior_means(model, use_gpu, posterior_kwargs)
    model.samples = {"post_sample_means": posterior_means}
    latent_time = posterior_means["T_c"].ravel()
    adata.obs["Time (hours)"] = latent_time - latent_time.min()
    model.compute_and_plot_total_velocity_scvelo(adata, plot=False, delete=False)
    adata.layers["velocity"] = np.asarray(adata.layers["velocity"])

    # 3. extract results
    return trajectory_dict(adata)


def trajectory_dict(adata):
    return {
        "wrapper_type": "velocity",
        "velocity": adata.layers["velocity"],
        "velocity_graph": adata.uns["velocity_graph"],
        "velocity_graph_neg": adata.uns["velocity_graph_neg"],
        "neighbors": {
            "distances": adata.obsp["distances"],
            "connectivities": adata.obsp["connectivities"],
            "params": deepcopy(adata.uns.get("neighbors", {}).get("params", {})),
        },
        "obs_index": adata.obs.index,
        "var_index": adata.var.index,
        "latent_time": adata.obs["Time (hours)"].to_numpy(),
    }


def _sample_posterior_means(model, use_gpu, posterior_kwargs):
    sample_options = {
        "num_samples": 30,
        "batch_size": 128,
        "use_gpu": use_gpu,
        **(posterior_kwargs or {}),
        "return_samples": False,
        # The upstream minibatch sampler also needs the t_c site to join batches.
        "return_sites": ["t_c", "T_c", "beta_g", "gamma_g", "mu_expression"],
        "summary_fun": {"means": np.mean},
    }
    num_samples = sample_options.pop("num_samples")
    if num_samples < 1:
        raise ValueError("Cell2Fate num_samples must be positive.")

    # Restrict the number of dense cell-by-gene samples held by scvi at once.
    means = {}#里面装了几种变量各自的后验均值。
    samples_per_pass = 3#抽10次然后每次3个样本
    for start in range(0, num_samples, samples_per_pass):
        count = min(samples_per_pass, num_samples - start)
        batch_means = model.sample_posterior(num_samples=count, **sample_options)["post_sample_means"]#这一趟 3 个后验样本的均值。
        for site, value in batch_means.items():#上一步得到的是每组的均值，这里要把它们合成全部样本的均值。
            weighted_mean = value * (count / num_samples)
            if site in means:
                means[site] += weighted_mean
            else:
                means[site] = weighted_mean
    return means
