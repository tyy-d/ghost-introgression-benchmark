"""Simulation plausibility diagnostics and ancestry-tract localization summaries."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
import tskit

from .analysis import collect
from .biology import backbone
from .evaluation import overlap_length
from .io import write_json
from .registry import validate_complete


def dataset_statistics(ts, samples, seed=17):
    """Diversity/SFS and deterministic sampled LD pairs; no fitted detector labels."""
    nodes = samples.node.astype(int).tolist()
    tables = ts.dump_tables()
    tables.migrations.clear()
    sub = tables.tree_sequence().simplify(nodes, filter_populations=False)
    matrix = sub.genotype_matrix().astype(float)
    positions = sub.tables.sites.position
    counts = matrix.sum(axis=1)
    segregating = (counts > 0) & (counts < len(nodes))
    matrix, positions, counts = matrix[segregating], positions[segregating], counts[segregating]
    sfs = np.bincount(counts.astype(int), minlength=len(nodes)+1)[1:-1]
    ld = []
    if len(matrix) >= 2:
        random = np.random.default_rng(seed)
        pairs = random.integers(0, len(matrix), size=(20000, 2))
        pairs = pairs[pairs[:, 0] != pairs[:, 1]]
        x, y = matrix[pairs[:, 0]], matrix[pairs[:, 1]]
        px, py = x.mean(axis=1), y.mean(axis=1)
        r2 = ((x*y).mean(axis=1)-px*py)**2/(px*(1-px)*py*(1-py))
        distances = np.abs(positions[pairs[:, 0]]-positions[pairs[:, 1]])
        for left, right in zip([0, 100, 500, 1000, 5000, 10000, 50000], [100, 500, 1000, 5000, 10000, 50000, 100000], strict=True):
            keep = (distances >= left) & (distances < right)
            ld.append({"distance_start_bp": left, "distance_end_bp": right,
                       "mean_r_squared": float(r2[keep].mean()) if keep.any() else None, "pairs": int(keep.sum())})
    return {"pi_per_base": sub.diversity(), "segregating_sites": int(segregating.sum()),
            "sites_exported": sub.num_sites, "trees": sub.num_trees, "sample_haplotypes": len(nodes)}, sfs, ld


def tract_scores(data, method, metrics, config):
    truth = pd.read_csv(data / "truth/ancestry.tsv", sep="\t")
    segments = pd.read_csv(data / method / "segments.tsv", sep="\t")
    rows = []
    threshold = metrics["threshold"]
    for tract in truth.itertuples():
        group = segments[segments.haplotype == tract.haplotype]
        called = group[group.probability >= threshold] if threshold is not None else group.iloc[:0]
        length = tract.end-tract.start
        censored = tract.start == 0 or tract.end == config["sequence_length"]
        category = "boundary-censored" if censored else "<10 kb" if length < 10000 else "10-50 kb" if length < 50000 else ">=50 kb"
        rows.append({"haplotype": tract.haplotype, "start": tract.start, "end": tract.end,
            "observed_length_bp": length, "boundary_censored": censored, "length_category": category,
            "true_callable_bases": overlap_length(tract.start, tract.end, list(zip(group.start, group.end))),
            "called_true_bases": overlap_length(tract.start, tract.end, list(zip(called.start, called.end)))})
    return rows


def export_qc(root, destination):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    destination = Path(destination)
    destination.mkdir(parents=True, exist_ok=True)
    _, frame = collect(root)
    frame = frame[frame.eligible_test.eq(True) & (frame.comparison_panel == "oracle-genealogy")]
    datasets, sfss, ldrows, tracts = [], [], [], []
    for run in frame.drop_duplicates("path").itertuples():
        data, _ = validate_complete(run.path)
        ts = tskit.load(data / "truth/ancestry.trees")
        metadata = pd.read_csv(data / "inputs/samples.tsv", sep="\t")
        config = json.loads((data / "config.json").read_text())
        identity = {"scenario": run.scenario, "replicate": run.replicate}
        for population in ["target", "reference"]:
            values, sfs, ld = dataset_statistics(ts, metadata[metadata.population == population])
            datasets.append(identity | {"population": population} | values)
            sfss += [identity | {"population": population, "derived_count": index+1, "sites": int(value)} for index, value in enumerate(sfs)]
            ldrows += [identity | {"population": population} | row for row in ld]
        for metric in json.loads((data / "base_metrics.json").read_text()):
            tracts += [identity | {"method": metric["method"]} | row for row in tract_scores(data, metric["method"], metric, config)]
    for name, records in [("simulation_qc", datasets), ("site_frequency_spectrum", sfss), ("ld_decay", ldrows), ("tract_recall", tracts)]:
        pd.DataFrame(records).to_csv(destination / f"{name}.tsv", sep="\t", index=False)
    tract_summary(pd.DataFrame(tracts), frame).to_csv(destination / "tract_recall_summary.tsv", sep="\t", index=False)
    published = backbone()
    write_json(destination / "published_backbone.json", published)
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), constrained_layout=True)
    epochs = pd.DataFrame(published["epochs"])
    axes[0, 0].step(epochs.time_generations+1, epochs.effective_size, where="post")
    axes[0, 0].set(xscale="log", yscale="log", xlabel="Generations ago + 1", ylabel="Published effective size", title="Gabon empirical backbone")
    stats = pd.DataFrame(datasets)
    if len(stats):
        for population, group in stats.groupby("population"):
            means = group.groupby("scenario").pi_per_base.mean()
            axes[0, 1].plot(means.index, means.values, "o-", label=population)
        axes[0, 1].legend()
    axes[0, 1].set(ylabel="Nucleotide diversity / base", title="Filtered simulation diversity")
    spectra = pd.DataFrame(sfss)
    if len(spectra):
        for population, group in spectra.groupby("population"):
            means = group.groupby("derived_count").sites.mean()
            axes[1, 0].plot(means.index, means.values, label=population)
    axes[1, 0].set(xlabel="Derived allele count", ylabel="Mean sites / 100 kb", title="Sample-size-matched SFS")
    ld = pd.DataFrame(ldrows)
    if len(ld):
        for population, group in ld.groupby("population"):
            means = group.groupby("distance_end_bp").mean_r_squared.mean()
            axes[1, 1].plot(means.index, means.values, "o-", label=population)
    axes[1, 1].set(xscale="log", xlabel="Pair-distance bin end (bp)", ylabel="Mean r-squared", title="Sampled LD decay")
    fig.savefig(destination / "simulation_qc.png", dpi=180)
    fig.savefig(destination / "simulation_qc.svg")
    plt.close(fig)
    return stats


def tract_summary(tracts, frame, draws=2000):
    """Resample whole regions, including regions with zero tracts in a bin."""
    results = []
    if not len(tracts):
        return pd.DataFrame()
    for (scenario, method, category), group in tracts.groupby(['scenario', 'method', 'length_category'], sort=True):
        ids = sorted(frame[(frame.scenario == scenario) & (frame.method == method)].replicate.unique())
        totals = group.groupby('replicate')[['called_true_bases', 'true_callable_bases']].sum().reindex(ids, fill_value=0)
        called, truth = totals.to_numpy().T
        estimate = called.sum()/truth.sum() if truth.sum() else None
        values = np.array([])
        if len(ids) >= 5:
            choices = np.random.default_rng(20261101).integers(0, len(ids), (draws, len(ids)))
            numerator, denominator = called[choices].sum(axis=1), truth[choices].sum(axis=1)
            values = np.divide(numerator, denominator, out=np.full(draws, np.nan), where=denominator != 0)
            values = values[np.isfinite(values)]
        low, high = np.quantile(values, [0.025, 0.975]) if len(values) else [None, None]
        results.append({'scenario': scenario, 'method': method, 'length_category': category,
            'recall': estimate, 'ci_low': low, 'ci_high': high, 'regions': len(ids),
            'tracts': len(group), 'true_callable_bases': int(truth.sum()),
            'bootstrap_defined_draws': len(values)})
    return pd.DataFrame(results)
