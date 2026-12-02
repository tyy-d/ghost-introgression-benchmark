"""Paired input contexts, independent validation and a six-hour cumulative ledger."""

import json
import resource
import shutil
import time
from pathlib import Path

import pandas as pd
import tskit

from . import archie, trace_runner
from .context_data import clip_intervals, prepare_parent
from .io import write_json
from .pipeline import evaluate, provenance
from .registry import Run, digest, validate_complete
from .simulation import export_vcf
from .study import Budget, batch

ROOT = Path(__file__).resolve().parents[2]


def initialize(config, root):
    root = Path(root).resolve()
    root.mkdir(parents=True, exist_ok=True)
    if not (root / 'budget.json').exists():
        old_path = ROOT / 'results/anopheles-local-v3/budget.json'
        old = json.loads(old_path.read_text())
        if old.get('running'):
            raise ValueError('Reconcile prior computation before carrying the budget forward')
        write_json(root / 'budget.json', {'running': False, 'elapsed_seconds': old['elapsed_seconds'], 'limit_seconds': 21600})
        write_json(root / 'budget_carryover.json', {'source': str(old_path), 'record': old})
    protocol_path = root / 'protocol.json'
    protocol = {'study': 'paired-context-v4', 'config': config,
        'primary_followup': 'pooled average precision long minus short on identical focal bases',
        'bootstrap_unit': 'independent parent region, paired across methods and contexts',
        'historical_fdr_endpoint': 'preserved unchanged', 'role': 'prospectively specified follow-up',
        'numeric_acceptance': 'independent HMM reference, never ancestry scores'}
    if protocol_path.exists() and json.loads(protocol_path.read_text()) != protocol:
        raise ValueError('Frozen context protocol changed; use a new output directory')
    write_json(protocol_path, protocol)
    return root


def execute_pair(spec):
    config, pair = spec['config'], Path(spec['output'])
    pair.mkdir(parents=True, exist_ok=True)
    started = time.monotonic()
    source = pair / 'source'
    parent = prepare_parent(config, source)
    simulation_seconds = time.monotonic()-started
    left, right = config['focal_start'], config['focal_end']
    parent_id = f"{config['role']}/{config['scenario']}/{config['replicate']}"
    paths = {}
    for context in ['short', 'long']:
        length = right-left if context == 'short' else config['sequence_length']
        offset = 0 if context == 'short' else left
        canonical = config | {'sequence_length': right-left, 'context_label': context,
            'context_length': length, 'context_origin': offset, 'parent_region_id': parent_id,
            'input_sequence_length': length, 'evaluation_sequence_length': right-left,
            'focal_start_in_input': offset, 'focal_end_in_input': offset+right-left,
            'evaluation_origin_in_parent': left,
            'source_hashes': parent['hashes'], 'calibration_status': 'independent-validation',
            'convergence_status': 'not-applicable'}
        thresholds = spec.get('thresholds', {}).get(context) if spec.get('thresholds') is not None else None
        with Run(pair / context, canonical, spec['model'], thresholds) as run:
            paths[context] = run.data
            if run.cached:
                continue
            data = run.data
            (data / 'inputs').mkdir()
            (data / 'truth').mkdir()
            for name in ['inputs/samples.tsv', 'biology.json']:
                shutil.copy2(source / name, data / name)
            truth = clip_intervals(pd.read_csv(source / 'truth/ancestry.tsv', sep='\t'), left, right)
            truth.to_csv(data / 'truth/ancestry.tsv', sep='\t', index=False)
            mask = pd.read_csv(source / 'inputs/callable.tsv', sep='\t')
            clip_intervals(mask, left, right).to_csv(data / 'inputs/callable.tsv', sep='\t', index=False)
            if context == 'short':
                shutil.copy2(source / 'truth/focal.trees', data / 'truth/ancestry.trees')
                export_vcf(tskit.load(data / 'truth/ancestry.trees'), data / 'inputs/sequences.vcf')
                mask = clip_intervals(mask, left, right)
            else:
                shutil.copy2(source / 'truth/ancestry.trees', data / 'truth/ancestry.trees')
                shutil.copy2(source / 'inputs/sequences.vcf', data / 'inputs/sequences.vcf')
            mask.to_csv(data / 'inputs/context_callable.tsv', sep='\t', index=False)
            site_filter = json.loads((source / 'site_filter.json').read_text())
            write_json(data / 'site_filter.json', {'source_excluded_bases': site_filter['excluded_bases'],
                'focal_excluded_positions': [position-left for position in site_filter['excluded_positions'] if left <= position < right],
                'coordinate_system': 'zero-based focal coordinates; source context filter retained in parent dataset'})
            write_json(data / 'config.json', canonical)
            provenance(data, canonical)
            metadata = pd.read_csv(data / 'inputs/samples.tsv', sep='\t')
            inference_config = canonical | {'sequence_length': length}
            runtime = {'parent_simulation_seconds': simulation_seconds,
                'numeric_backend': config['trace_numeric_backend'], 'input_context_bp': length,
                'evaluated_bp_per_haplotype': right-left}
            before = resource.getrusage(resource.RUSAGE_SELF)
            now = time.monotonic()
            archie.predict(data / 'inputs/sequences.vcf', metadata, inference_config, spec['model'],
                           data / 'context_predictions/archie', replicate=str(config['seed']))
            runtime['archie_inference_seconds'] = time.monotonic()-now
            runtime['trace_true_arg_seconds'] = trace_runner.predict(
                [data / 'truth/ancestry.trees'], metadata, inference_config, data / 'context_predictions/trace_true_arg',
                replicate=str(config['seed']), method='trace_true_arg', callable_intervals=list(zip(mask.start, mask.end)))
            for method in ['archie', 'trace_true_arg']:
                (data / method).mkdir()
                predictions = pd.read_csv(data / 'context_predictions' / method / 'predictions.tsv', sep='\t')
                focal = clip_intervals(predictions, offset, offset+right-left)
                focal.to_csv(data / method / 'predictions.tsv', sep='\t', index=False)
            after = resource.getrusage(resource.RUSAGE_SELF)
            runtime.update(worker_cpu_seconds=after.ru_utime+after.ru_stime-before.ru_utime-before.ru_stime,
                worker_peak_rss_bytes=after.ru_maxrss*(1 if __import__('platform').system() == 'Darwin' else 1024),
                resource_note='RSS is a worker-lifetime high-water mark; contexts execute sequentially')
            write_json(data / 'runtime.json', runtime)
            evaluate(data, canonical, thresholds)
    short = pd.read_csv(paths['short'] / 'archie/predictions.tsv', sep='\t')
    long = pd.read_csv(paths['long'] / 'archie/predictions.tsv', sep='\t')
    pd.testing.assert_frame_equal(short, long, check_exact=True)
    for name in ['truth/ancestry.tsv', 'inputs/callable.tsv', 'inputs/samples.tsv']:
        if digest(paths['short'] / name) != digest(paths['long'] / name):
            raise ValueError(f'Paired focal data differ: {name}')
    write_json(pair / 'pair.json', {'status': 'complete', 'parent_region_id': parent_id,
        'archie_focal_predictions': 'byte-equivalent values', 'truth_masks_samples': 'identical',
        'seconds': time.monotonic()-started,
        'context_fingerprints': {label: validate_complete(pair / label)[1]['fingerprint'] for label in paths}})


def jobs(config, root, model, role, replicates, thresholds=None):
    scenarios = [{'name': 'intermediate', 'admixture_fraction': 0.05, 'admixture_time': 2000}] if role == 'validation' else config['scenarios']
    result = []
    for replicate in replicates:
        for index, scenario in enumerate(scenarios):
            seed = (config['validation_seed'] if role == 'validation' else config['seed']+1000*index)+2*replicate
            parameters = config | {key: value for key, value in scenario.items() if key != 'name'}
            parameters.update(seed=seed, role=role, scenario=scenario['name'], replicate=replicate)
            result.append({'kind': 'context', 'config': parameters,
                'output': str(root / 'pairs' / role / scenario['name'] / str(replicate)),
                'model': str(Path(model).resolve()), 'thresholds': thresholds})
    return result


def calibration(config, root, model, budget):
    from .evaluation import fdr_threshold

    path = root / 'frozen_thresholds.json'
    validation_jobs = jobs(config, root, model, 'validation', range(6))
    if not path.exists():
        batch(validation_jobs, config, root, budget)
        for job in validation_jobs:
            control = json.loads((Path(job['output']) / 'pair.json').read_text())
            if control['status'] != 'complete':
                raise ValueError('Calibration requires complete, verified context pairs')
            for context in ['short', 'long']:
                if validate_complete(Path(job['output']) / context)[1]['fingerprint'] != control['context_fingerprints'][context]:
                    raise ValueError('Calibration pair provenance changed')
        selected, runs = {}, []
        for context in ['short', 'long']:
            selected[context] = {}
            pool = {'archie': [], 'trace_true_arg': []}
            for job in validation_jobs:
                data, manifest = validate_complete(Path(job['output']) / context)
                runs.append({'path': str(Path(job['output']) / context), 'fingerprint': manifest['fingerprint']})
                for method in pool:
                    pool[method].append(pd.read_csv(data / method / 'segments.tsv', sep='\t'))
            for method, frames in pool.items():
                selected[context][method] = fdr_threshold(pd.concat(frames, ignore_index=True), config['target_fdr'])
        if selected['short']['archie'] != selected['long']['archie']:
            raise ValueError('ArchIE control produced different calibration operating points')
        write_json(path, {'status': 'frozen', 'source_role': 'validation', 'operating_points': selected,
            'thresholds': {context: {method: point['threshold'] for method, point in values.items()} for context, values in selected.items()},
            'validation_runs': runs, 'protocol_sha256': digest(root / 'protocol.json')})
    frozen = json.loads(path.read_text())
    if frozen['protocol_sha256'] != digest(root / 'protocol.json'):
        raise ValueError('Frozen threshold protocol changed')
    for record in frozen['validation_runs']:
        if validate_complete(record['path'])[1]['fingerprint'] != record['fingerprint']:
            raise ValueError('Frozen validation provenance changed')
    return frozen


def run_context(config, root, model, stage='core'):
    from .trace_numeric import backend_record

    backend = backend_record()
    config = config | {'trace_binary_sha256': backend['binary_sha256']}
    root = initialize(config, root)
    audit = json.loads((root / 'audit/audit.json').read_text())
    if audit['status'] != 'passed' or audit['backend']['binary_sha256'] != backend['binary_sha256']:
        raise ValueError('A matching independent numerical audit must pass before scientific runs')
    usage_path = root / 'scientific_budget.json'
    spent = json.loads(usage_path.read_text())['elapsed_seconds'] if usage_path.exists() else 0
    with Budget(root,21600) as budget:
        started = time.monotonic()
        budget.deadline = min(budget.deadline-1800, started+max(0,10800-spent))
        try:
            frozen = calibration(config, root, model, budget)
            indices = range(5) if stage == 'core' else range(5, 10)
            batch(jobs(config, root, model, 'test', indices, frozen['thresholds']), config, root, budget)
        finally:
            write_json(usage_path, {'elapsed_seconds': spent+time.monotonic()-started, 'limit_seconds':10800})
