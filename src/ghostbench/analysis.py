"""One analysis layer for CLI summaries, the explorer, and figure exports."""

import json
from pathlib import Path

import numpy as np
import pandas as pd

from .evaluation import base_curve, base_metrics
from .io import write_json
from .registry import validate_complete

COUNT_KEYS = ["tp_bases", "fp_bases", "fn_bases", "tn_bases"]
PERFORMANCE = ["recall", "precision", "fdr", "false_called_fraction", "false_called_kb_per_mb", "call_rate"]


def resampled_values(frame, indices):
    counts = frame[COUNT_KEYS].to_numpy(dtype=float)[indices].sum(axis=1)
    tp, fp, fn, tn = counts.T
    total = counts.sum(axis=1)

    def ratio(a, b):
        return np.divide(a, b, out=np.full_like(a, np.nan), where=b != 0)

    return {"recall": ratio(tp, tp+fn), "precision": ratio(tp, tp+fp), "fdr": ratio(fp, tp+fp),
            "false_called_fraction": ratio(fp, total), "false_called_kb_per_mb": ratio(1000*fp, total),
            "call_rate": ratio(tp+fp, total)}


def pooled(frame):
    tp, fp, fn, tn = frame[COUNT_KEYS].sum().to_numpy(dtype=float)
    total = tp+fp+fn+tn
    return {"tp_bases": tp, "fp_bases": fp, "fn_bases": fn, "tn_bases": tn,
            "recall": tp/(tp+fn) if tp+fn else None,
            "precision": tp/(tp+fp) if tp+fp else None, "fdr": fp/(tp+fp) if tp+fp else None,
            "false_called_fraction": fp/total if total else None,
            "false_called_kb_per_mb": 1000*fp/total if total else None,
            "call_rate": (tp+fp)/total if total else None,
            "callable_bases": total, "called_bases": tp+fp, "true_bases": tp+fn}


def collect(root):
    """Corruption and incomplete runs become visible status rows, never zero calls."""
    root = Path(root)
    runs, metrics = [], []
    for path in sorted(root.rglob("manifest.json")):
        manifest = json.loads(path.read_text())
        row = {"run_id": str(path.parent.relative_to(root)), "path": str(path.parent.resolve()),
               "status": manifest["status"], "role": manifest.get("role"),
               "scenario": manifest.get("scenario"), "replicate": manifest.get("replicate"),
               "error": manifest.get("error", ""), "fingerprint": manifest["fingerprint"]}
        configuration = manifest.get("identity", {}).get("config", {})
        row["context_label"] = configuration.get("context_label", "original")
        row["numeric_backend"] = configuration.get("trace_numeric_backend", "pinned-float32-bounded")
        row["context_length"] = configuration.get("context_length", configuration.get("sequence_length"))
        row["parent_region_id"] = configuration.get("parent_region_id", row["run_id"])
        oracle = configuration.get("arg_source") == "true"
        row["comparison_panel"] = "oracle-genealogy" if oracle else "inferred-genealogy"
        input_ready = oracle or configuration.get("convergence_status") == "screened"
        row["eligible_test"] = (row["role"] == "test" and row["status"] == "complete"
                                and input_ready and manifest.get("identity", {}).get("thresholds") is not None)
        if manifest["status"] in {"complete", "diagnostic-only"}:
            try:
                data, checked = validate_complete(path.parent)
                if configuration.get("context_label"):
                    control_path = path.parent.parent / "pair.json"
                    if not control_path.exists():
                        raise ValueError("Context pair not yet verified")
                    control = json.loads(control_path.read_text())
                    expected = manifest.get("source_fingerprint", manifest["fingerprint"])
                    if control.get("status") != "complete" or control["context_fingerprints"].get(row["context_label"]) != expected:
                        raise ValueError("Context pair control/provenance does not match")
                row["artifact_dir"] = str(data)
                runtime = json.loads((data / "runtime.json").read_text())
                for result in json.loads((data / "base_metrics.json").read_text()):
                    metrics.append(row | result | runtime)
            except (ValueError, OSError, KeyError) as error:
                row.update(status="invalid", eligible_test=False, error=str(error))
        runs.append(row)
    planned = root / "planned_jobs.json"
    if planned.exists():
        existing = {row["path"] for row in runs}
        for job in json.loads(planned.read_text()).values():
            context_present = job.get("kind") == "context" and any(value.startswith(job["output"]+"/") for value in existing)
            if job["output"] not in existing and not context_present:
                runs.append({"run_id": str(Path(job["output"]).relative_to(root.resolve())),
                             "path": job["output"], "status": "not-run", "role": job["config"]["role"],
                             "scenario": job["config"]["scenario"], "replicate": job["config"]["replicate"], "error": ""})
    return pd.DataFrame(runs), pd.DataFrame(metrics)


def bootstrap_summary(frame, draws=2000, seed=20261101):
    if not frame.empty and "context_label" in frame:
        return pd.concat([bootstrap_summary(group.drop(columns=["context_label", "numeric_backend"]), draws, seed).assign(context_label=context, numeric_backend=backend)
            for (context, backend), group in frame.groupby(["context_label", "numeric_backend"], sort=True)], ignore_index=True)
    rows = []
    if frame.empty:
        return pd.DataFrame()
    if "comparison_panel" in frame:
        return pd.concat([bootstrap_summary(group.drop(columns="comparison_panel"), draws, seed).assign(comparison_panel=panel)
                          for panel, group in frame.groupby("comparison_panel", sort=True)], ignore_index=True)
    for (scenario, method), group in frame.groupby(["scenario", "method"], sort=True):
        if group.replicate.duplicated().any():
            raise ValueError("Duplicate replicate IDs in a scenario/method")
        group = group.sort_values("replicate").reset_index(drop=True)
        estimate = pooled(group)
        alternative = (group.interpretation == "alternative-history call rate").any()
        n = len(group)
        random = np.random.default_rng(seed)
        distributions = {key: [] for key in PERFORMANCE}
        if n >= 5:
            distributions = resampled_values(group, random.integers(0, n, size=(draws, n)))
        for metric in PERFORMANCE:
            meaningful = not alternative or metric == "call_rate"
            values = np.asarray(distributions[metric] if meaningful else [])
            values = values[np.isfinite(values)]
            interval = np.quantile(values, [0.025, 0.975]) if len(values) else [None, None]
            rows.append({"scenario": scenario, "method": method, "metric": metric,
                         "estimate": estimate[metric] if meaningful else None,
                         "ci_low": interval[0], "ci_high": interval[1],
                         "bootstrap_defined_draws": len(values), "bootstrap_draws": draws if n >= 5 else 0,
                         "replicates": n, "qualification": "replicate-bootstrap" if n >= 5 else "descriptive: fewer than five replicates",
                         "interpretation": "alternative-history call rate" if alternative else "simulation accuracy",
                         **{key: estimate[key] for key in ["callable_bases", "called_bases", "true_bases"]}})
    return pd.DataFrame(rows)


def paired_differences(frame, draws=2000, seed=20261101):
    if not frame.empty and "context_label" in frame:
        return pd.concat([paired_differences(group.drop(columns=["context_label", "numeric_backend"]), draws, seed).assign(context_label=context, numeric_backend=backend)
            for (context, backend), group in frame.groupby(["context_label", "numeric_backend"], sort=True)], ignore_index=True)
    rows = []
    if frame.empty:
        return pd.DataFrame()
    if "comparison_panel" in frame:
        return pd.concat([paired_differences(group.drop(columns="comparison_panel"), draws, seed).assign(comparison_panel=panel)
                          for panel, group in frame.groupby("comparison_panel", sort=True)], ignore_index=True)
    for scenario, group in frame.groupby("scenario", sort=True):
        first = group[group.method == "archie"].set_index("replicate")
        comparator = "trace" if "trace" in set(group.method) else "trace_true_arg"
        second = group[group.method == comparator].set_index("replicate")
        ids = sorted(set(first.index) & set(second.index))
        if not ids:
            continue
        first, second = first.loc[ids], second.loc[ids]
        alternative = (group.interpretation == "alternative-history call rate").any()
        keys = ["call_rate"] if alternative else ["recall", "fdr", "precision"]
        estimates = [pooled(first), pooled(second)]
        random = np.random.default_rng(seed)
        samples = {key: [] for key in keys}
        if len(ids) >= 5:
            indices = random.integers(0, len(ids), (draws, len(ids)))
            a, b = resampled_values(first, indices), resampled_values(second, indices)
            samples = {key: (b[key]-a[key])[np.isfinite(b[key]-a[key])] for key in keys}
        for key in keys:
            a, b = estimates[0][key], estimates[1][key]
            interval = np.quantile(samples[key], [0.025, 0.975]) if len(samples[key]) else [None, None]
            rows.append({"scenario": scenario, "metric": key, "first_method": "archie", "second_method": comparator, "difference_trace_minus_archie": b-a if a is not None and b is not None else None,
                         "ci_low": interval[0], "ci_high": interval[1], "paired_replicates": len(ids),
                         "paired_ids": ",".join(map(str, ids)), "bootstrap_defined_draws": len(samples[key]),
                         "qualification": "paired replicate bootstrap" if len(ids) >= 5 else "descriptive: fewer than five paired replicates"})
    return pd.DataFrame(rows)


def error_regions(segments, threshold):
    """Merge contiguous FP/FN pieces without crossing masks, haplotypes or chromosomes."""
    frame = segments.copy()
    called = frame.probability.ge(threshold) if threshold is not None else pd.Series(False, index=frame.index)
    frame["error"] = np.where(called & ~frame.truth.astype(bool), "FP",
                              np.where(~called & frame.truth.astype(bool), "FN", ""))
    rows = []
    for (hap, chrom), group in frame.groupby(["haplotype", "chromosome"], sort=True):
        current = None
        for piece in group.sort_values("start").itertuples():
            if not piece.error:
                if current:
                    rows.append(current)
                    current = None
                continue
            if current and current["end"] == piece.start and current["error"] == piece.error:
                current["end"] = piece.end
                current["bases"] += piece.bases
            else:
                if current:
                    rows.append(current)
                current = {"haplotype": hap, "chromosome": str(chrom), "start": piece.start,
                           "end": piece.end, "bases": piece.bases, "error": piece.error}
        if current:
            rows.append(current)
    return pd.DataFrame(rows, columns=["haplotype", "chromosome", "start", "end", "bases", "error"])


def select_errors(frame):
    candidates = []
    for result in frame.itertuples():
        if result.interpretation != "simulation accuracy":
            continue
        data, _ = validate_complete(result.path)
        segments = pd.read_csv(data / result.method / "segments.tsv", sep="\t")
        threshold = None if pd.isna(result.threshold) else float(result.threshold)
        regions = error_regions(segments, threshold)
        for row in regions.to_dict("records"):
            candidates.append(row | {"run_id": result.run_id, "path": result.path, "scenario": result.scenario,
                                      "replicate": result.replicate, "method": result.method})
    if not candidates:
        return []
    table = pd.DataFrame(candidates).sort_values(
        ["bases", "scenario", "replicate", "method", "haplotype", "chromosome", "start"],
        ascending=[False, True, True, True, True, True, True], kind="stable")
    return table.groupby("error", sort=True).head(1).to_dict("records")


def summarize(root, draws=2000):
    root = Path(root)
    destination = root / "summary"
    destination.mkdir(parents=True, exist_ok=True)
    runs, frame = collect(root)
    runs.to_csv(destination / "runs.tsv", sep="\t", index=False)
    frame.to_csv(destination / "replicate_metrics.tsv", sep="\t", index=False)
    # Validation and diagnostic-only runs are never scientific test evidence.
    if not frame.empty:
        frame = frame[frame.eligible_test.eq(True)].copy()
        # Paired comparison uses complete pairs for all group summaries as well.
        groups = ["context_label", "numeric_backend", "comparison_panel", "scenario", "replicate"]
        paired = frame.groupby(groups).method.transform(lambda x: "archie" in set(x) and bool({"trace", "trace_true_arg"} & set(x)))
        frame = frame[paired]
    summary = bootstrap_summary(frame, draws)
    differences = paired_differences(frame, draws)
    summary.to_csv(destination / "performance.tsv", sep="\t", index=False)
    differences.to_csv(destination / "paired_differences.tsv", sep="\t", index=False)
    write_json(destination / "selected_errors.json", select_errors(frame) if not frame.empty else [])
    write_json(destination / "analysis.json", {"version": 2, "bootstrap_unit": "independent simulation replicate",
                                               "bootstrap_seed": 20261101, "bootstrap_draws": draws,
                                               "test_rows": len(frame), "status_counts": runs.status.value_counts().to_dict() if len(runs) else {},
                                               "note": "No ranking is inferred from smoke or preview results"})
    return runs, frame, summary, differences


def preview(segments, threshold):
    return base_metrics(segments, threshold) | {"operating_point": "preview", "threshold_status": "EXPLORATORY PREVIEW - not a frozen research result"}


def pooled_curves(frame):
    """Test-label PR curves are descriptive; they never select frozen thresholds."""
    curves = []
    if frame.empty:
        return pd.DataFrame()
    if not frame.empty and "context_label" in frame:
        return pd.concat([pooled_curves(group.drop(columns=["context_label", "numeric_backend"])).assign(context_label=context, numeric_backend=backend)
            for (context, backend), group in frame.groupby(["context_label", "numeric_backend"], sort=True)], ignore_index=True)
    for keys, group in frame.groupby(["comparison_panel", "scenario", "method"], sort=True):
        segments = []
        for run in group.itertuples():
            data, _ = validate_complete(run.path)
            segments.append(pd.read_csv(data / run.method / "segments.tsv", sep="\t"))
        curve = base_curve(pd.concat(segments, ignore_index=True))
        for key, value in zip(["comparison_panel", "scenario", "method"], keys, strict=True):
            curve[key] = value
        curve["replicates"] = len(group)
        curves.append(curve)
    return pd.concat(curves, ignore_index=True)


def ranking_summary(frame, draws=2000, seed=20261101):
    """Weighted average precision; bootstrap entire regions with paired draw IDs."""
    from threadpoolctl import threadpool_limits

    if not frame.empty and "context_label" in frame:
        summaries, contrasts = [], []
        for (context, backend), group in frame.groupby(["context_label", "numeric_backend"], sort=True):
            summary, contrast = ranking_summary(group.drop(columns=["context_label", "numeric_backend"]), draws, seed)
            summaries.append(summary.assign(context_label=context, numeric_backend=backend))
            contrasts.append(contrast.assign(context_label=context, numeric_backend=backend))
        return pd.concat(summaries, ignore_index=True), pd.concat(contrasts, ignore_index=True)
    records, differences = [], []
    for (panel, scenario), group in frame.groupby(['comparison_panel', 'scenario'], sort=True):
        ids = sorted(group.replicate.unique())
        rng = np.random.default_rng(seed)
        choices = rng.integers(0, len(ids), (draws, len(ids))) if len(ids) >= 5 else []
        weights = np.array([np.bincount(choice, minlength=len(ids)) for choice in choices])
        method_draws, estimates = {}, {}
        for method, data_group in group.groupby('method', sort=True):
            tables = []
            for run in data_group.itertuples():
                data, _ = validate_complete(run.path)
                segments = pd.read_csv(data / method / 'segments.tsv', sep='\t')
                tables.append(segments.assign(replicate=run.replicate))
            all_segments = pd.concat(tables, ignore_index=True)
            scores = sorted(all_segments.probability.unique(), reverse=True)
            binned = all_segments.assign(tp=all_segments.bases*all_segments.truth.astype(int),
                fp=all_segments.bases*(~all_segments.truth.astype(bool)).astype(int)).groupby(['replicate', 'probability'])[['tp', 'fp']].sum()
            tp = binned.tp.unstack(fill_value=0).reindex(index=ids, columns=scores, fill_value=0).to_numpy(dtype=float)
            fp = binned.fp.unstack(fill_value=0).reindex(index=ids, columns=scores, fill_value=0).to_numpy(dtype=float)

            def ap(t, f):
                total = t.sum()
                if total == 0:
                    return np.nan
                cumulative_t = t.cumsum()
                denominator = cumulative_t+f.cumsum()
                precision = np.divide(cumulative_t, denominator, out=np.zeros_like(cumulative_t, dtype=float), where=denominator > 0)
                return float(np.sum((t/total)*precision))

            estimate = ap(tp.sum(axis=0), fp.sum(axis=0))
            values = []
            with threadpool_limits(limits=1):
                for counts in weights:
                    values.append(ap(counts @ tp, counts @ fp))
            values = np.asarray(values)
            finite = values[np.isfinite(values)]
            low, high = np.quantile(finite, [0.025, 0.975]) if len(finite) else [None, None]
            prevalence = tp.sum()/(tp.sum()+fp.sum())
            records.append({'comparison_panel': panel, 'scenario': scenario, 'method': method,
                'average_precision': estimate if np.isfinite(estimate) else None, 'ci_low': low, 'ci_high': high,
                'donor_prevalence': float(prevalence), 'regions': len(ids),
                'bootstrap_defined_draws': len(finite), 'qualification': 'secondary PR-curve summary; frozen FDR endpoint unchanged'})
            method_draws[method], estimates[method] = values, estimate
        comparator = 'trace_true_arg' if panel == 'oracle-genealogy' else 'trace'
        if 'archie' in method_draws and comparator in method_draws:
            delta = method_draws[comparator]-method_draws['archie']
            finite = delta[np.isfinite(delta)]
            low, high = np.quantile(finite, [0.025, 0.975]) if len(finite) else [None, None]
            difference = estimates[comparator]-estimates['archie']
            differences.append({'comparison_panel': panel, 'scenario': scenario, 'second_method': comparator,
                'difference_ap_minus_archie': difference if np.isfinite(difference) else None,
                'ci_low': low, 'ci_high': high, 'paired_regions': len(ids), 'bootstrap_defined_draws': len(finite)})
    return pd.DataFrame(records), pd.DataFrame(differences)
