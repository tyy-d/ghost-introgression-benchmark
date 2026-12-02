"""Paired context effects; parent regions, not crops, are bootstrap units."""

from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from .analysis import bootstrap_summary, collect, pooled_curves, ranking_summary
from .io import write_json
from .registry import validate_complete


def ap_arrays(group, ids):
    pieces = []
    for row in group.itertuples():
        data, _ = validate_complete(row.path)
        frame = pd.read_csv(data / row.method / 'segments.tsv', sep='\t')
        pieces.append(frame.assign(replicate=row.replicate))
    frame = pd.concat(pieces, ignore_index=True)
    scores = sorted(frame.probability.unique(), reverse=True)
    totals = frame.assign(tp=frame.bases*frame.truth.astype(int), fp=frame.bases*(~frame.truth.astype(bool)).astype(int))
    totals = totals.groupby(['replicate', 'probability'])[['tp', 'fp']].sum()
    return tuple(totals[key].unstack(fill_value=0).reindex(index=ids, columns=scores, fill_value=0).to_numpy(dtype=float) for key in ['tp', 'fp'])


def weighted_ap(tp, fp):
    total = tp.sum()
    if not total:
        return np.nan
    cumulative = tp.cumsum()
    denominator = cumulative+fp.cumsum()
    precision = np.divide(cumulative, denominator, out=np.zeros_like(cumulative), where=denominator > 0)
    return float(np.sum(tp/total*precision))


def context_effects(frame, draws=2000, seed=20261202):
    rows = []
    if frame.empty:
        return pd.DataFrame()
    for (scenario, method, backend), group in frame.groupby(['scenario', 'method', 'numeric_backend'], sort=True):
        short = group[group.context_label == 'short']
        long = group[group.context_label == 'long']
        ids = sorted(set(short.replicate) & set(long.replicate))
        if not ids:
            continue
        arrays = {label: ap_arrays(data[data.replicate.isin(ids)], ids) for label, data in [('short', short), ('long', long)]}
        estimates = {label: weighted_ap(tp.sum(axis=0), fp.sum(axis=0)) for label, (tp, fp) in arrays.items()}
        differences = []
        if len(ids) >= 5:
            choices = np.random.default_rng(seed).integers(0, len(ids), (draws, len(ids)))
            with threadpool_limits(limits=1):
                for chosen in choices:
                    counts = np.bincount(chosen, minlength=len(ids))
                    sampled = {label: weighted_ap(counts @ tp, counts @ fp) for label, (tp, fp) in arrays.items()}
                    differences.append(sampled['long']-sampled['short'])
        values = np.asarray(differences)
        values = values[np.isfinite(values)]
        low, high = np.quantile(values, [0.025, 0.975]) if len(values) else [None, None]
        effect = estimates['long']-estimates['short']
        rows.append({'scenario': scenario, 'method': method, 'numeric_backend': backend,
            'short_ap': estimates['short'] if np.isfinite(estimates['short']) else None,
            'long_ap': estimates['long'] if np.isfinite(estimates['long']) else None,
            'difference_long_minus_short': effect if np.isfinite(effect) else None,
            'ci_low': low, 'ci_high': high, 'paired_parent_regions': len(ids),
            'paired_ids': ','.join(map(str, ids)), 'bootstrap_defined_draws': len(values),
            'qualification': 'paired parent-region bootstrap' if len(ids) >= 5 else 'descriptive: fewer than five parents'})
    return pd.DataFrame(rows)


def summarize_context(root, destination=None):
    root = Path(root)
    destination = Path(destination) if destination else root / 'summary'
    destination.mkdir(parents=True, exist_ok=True)
    runs, frame = collect(root)
    # Require both context runs for a test parent; failed/missing results remain status rows.
    frame = frame[frame.eligible_test.eq(True) & frame.context_label.isin(['short', 'long'])]
    if len(frame):
        complete = frame.groupby(['scenario','replicate','numeric_backend']).context_label.transform(lambda x: set(x) == {'short','long'})
        frame = frame[complete]
    frame.to_csv(destination / 'replicate_metrics.tsv', sep='\t', index=False)
    runs.to_csv(destination / 'run_status.tsv', sep='\t', index=False)
    summary = bootstrap_summary(frame)
    ranking, method_differences = ranking_summary(frame)
    effects = context_effects(frame)
    curves = pooled_curves(frame)
    for name, table in [('performance',summary),('average_precision',ranking),('method_differences',method_differences),('context_effects',effects),('pr_curves',curves)]:
        table.to_csv(destination / f'{name}.tsv', sep='\t', index=False)
    write_json(destination / 'analysis.json', {'bootstrap_unit':'independent 1-Mb parent region',
        'draws':2000,'context_bootstrap_seed':20261202,'marginal_bootstrap_seed':20261101,'test_method_context_rows':len(frame),
        'independent_test_parents':int(frame.parent_region_id.nunique()) if len(frame) else 0,
        'note':'Context crops are paired observations, not independent replicates; previous study is unchanged'})
    return frame, summary, ranking, effects, curves
