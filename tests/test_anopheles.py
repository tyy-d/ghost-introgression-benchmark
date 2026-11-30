"""Biological provenance and oracle-panel tests; synthetic fixtures are not results."""

import json

import numpy as np
import pandas as pd
import pytest
import stdpopsim
import tskit

from ghostbench.analysis import bootstrap_summary, collect, paired_differences
from ghostbench.biology import backbone, demography, methods, model_signature
from ghostbench.campaign import initialize
from ghostbench.io import read_config, write_json
from ghostbench.registry import digest
from ghostbench.simulation import callable_intervals, export_vcf, inference_sites, simulate
from ghostbench.study import configured, experiment_config
from ghostbench.vcf import read_vcf


@pytest.fixture
def biology():
    return read_config('configs/anopheles-local.yaml')


def test_imported_epochs_and_extension_match_published_catalog(biology):
    published = backbone()
    original = stdpopsim.get_species('AnoGam').get_demographic_model('GabonAg1000G_1A17')
    assert len(published['epochs']) == len(original.model.events)+1 == 68
    assert published['epochs'][0]['effective_size'] == 4069863
    demo = demography(biology)
    epochs = demo.debug().epochs
    assert len(epochs) == 71
    for event, imported in zip(original.model.events, published['epochs'][1:], strict=True):
        assert imported['time_generations'] == event.time
        assert imported['effective_size'] == event.initial_size
    with pytest.raises(ValueError, match='mutation rate'):
        demography(biology | {'mutation_rate': 1e-9})
    with pytest.raises(ValueError, match='pulse'):
        demography(biology | {'admixture_time': 60000})


def test_oracle_gate_does_not_require_singer_and_training_identity_is_stable(biology, tmp_path):
    ready = configured(biology, tmp_path)
    assert ready['convergence_status'] == 'not-applicable'
    assert methods(ready) == ['archie', 'trace_true_arg']
    assert model_signature(ready) == model_signature(experiment_config(ready, 'test', 3000000, changes={'admixture_time': 8000}))
    assert model_signature(ready) != model_signature(ready | {'mutation_model': 'binary'})
    with pytest.raises(ValueError):
        methods({'arg_source': 'unsupported'})


def test_finite_sites_filter_preserves_genealogies_and_known_ancestral_ref(biology, tmp_path):
    ts = simulate(biology, 6200000, length=3000)
    filtered, excluded = inference_sites(ts)
    assert filtered.tables.edges == ts.tables.edges
    assert filtered.tables.migrations == ts.tables.migrations
    assert filtered.num_sites+len(excluded) == ts.num_sites
    vcf = tmp_path / 'sequences.vcf'
    export_vcf(filtered, vcf)
    positions, genotype, names = read_vcf(vcf)
    assert len(names) == 20 and genotype.shape[1] == 40
    assert set(np.unique(genotype)) <= {0, 1}
    assert all(position not in excluded for position in positions)
    ref = [line.split('\t')[3] for line in vcf.read_text().splitlines() if not line.startswith('#')]
    assert ref == [site.ancestral_state for site in filtered.sites()]
    mask = callable_intervals(excluded, 3000)
    assert (mask.end-mask.start).sum() == 3000-len(excluded)


def test_multiallelic_and_unobserved_ancestral_sites_are_excluded():
    tables = tskit.TableCollection(100)
    tips = [tables.nodes.add_row(flags=tskit.NODE_IS_SAMPLE, time=0) for _ in range(3)]
    root = tables.nodes.add_row(time=10)
    for tip in tips:
        tables.edges.add_row(0, 100, root, tip)
    site = tables.sites.add_row(10, ancestral_state='A')
    tables.mutations.add_row(site=site, node=tips[0], derived_state='C')
    tables.mutations.add_row(site=site, node=tips[1], derived_state='G')
    site = tables.sites.add_row(20, ancestral_state='A')
    tables.mutations.add_row(site=site, node=root, derived_state='C')
    site = tables.sites.add_row(30, ancestral_state='A')
    tables.mutations.add_row(site=site, node=root, derived_state='T')
    tables.mutations.add_row(site=site, node=tips[0], derived_state='G')
    tables.mutations.add_row(site=site, node=tips[1], derived_state='A')
    tables.mutations.add_row(site=site, node=tips[2], derived_state='A')
    tables.sort()
    tables.build_index()
    tables.compute_mutation_parents()
    clean, excluded = inference_sites(tables.tree_sequence())
    assert clean.num_sites == 0 and excluded == [10, 20, 30]
    mask = callable_intervals(excluded, 100)
    assert list(zip(mask.start, mask.end)) == [(0, 10), (11, 20), (21, 30), (31, 100)]


def test_panels_are_never_bootstrapped_together():
    rows = []
    for panel, method in [('oracle-genealogy', 'trace_true_arg'), ('inferred-genealogy', 'trace')]:
        for replicate in range(5):
            for name in ['archie', method]:
                rows.append({'comparison_panel': panel, 'method': name, 'scenario': 'recent',
                    'replicate': replicate, 'interpretation': 'simulation accuracy',
                    'tp_bases': 10, 'fp_bases': 1, 'fn_bases': 10, 'tn_bases': 100})
    frame = pd.DataFrame(rows)
    summary = bootstrap_summary(frame, draws=20)
    assert len(summary) == 24
    differences = paired_differences(frame, draws=20)
    assert set(differences.second_method) == {'trace', 'trace_true_arg'}
    assert set(differences.comparison_panel) == {'oracle-genealogy', 'inferred-genealogy'}
    assert differences.difference_trace_minus_archie.eq(0).all()


def test_budget_carries_over_prior_elapsed_time(tmp_path):
    prior = tmp_path / 'old.json'
    write_json(prior, {'running': False, 'elapsed_seconds': 1405})
    root = initialize({'budget_carryover': str(prior)}, tmp_path / 'new')
    assert json.loads((root / 'budget.json').read_text())['elapsed_seconds'] == 1405
    initialize({'budget_carryover': str(prior)}, root)
    assert json.loads((root / 'budget.json').read_text())['elapsed_seconds'] == 1405


def test_oracle_result_is_eligible_without_mcmc_flag(tmp_path):
    root = tmp_path / 'run'
    data = root / 'data'
    data.mkdir(parents=True)
    write_json(data / 'runtime.json', {'archie_inference_seconds': 1})
    write_json(data / 'base_metrics.json', [{'method': 'archie'}])
    files = list(data.iterdir())
    write_json(root / 'manifest.json', {'fingerprint': 'fixture', 'status': 'complete',
        'artifact_dir': 'data', 'role': 'test', 'scenario': 'recent', 'replicate': 0,
        'identity': {'config': {'arg_source': 'true'}, 'thresholds': {'archie': 0.9}},
        'artifact_hashes': {file.name: digest(file) for file in files}})
    _, frame = collect(tmp_path)
    assert frame.eligible_test.all() and frame.comparison_panel.eq('oracle-genealogy').all()


def test_actual_trace_handles_short_mosquito_genealogies(biology, tmp_path):
    from ghostbench.simulation import sample_metadata
    from ghostbench.trace_runner import predict

    # Replay the first independent validation seed that exposed an EM boundary failure.
    ts, _ = inference_sites(simulate(biology, 2000000))
    path = tmp_path / 'truth.trees'
    ts.dump(path)
    metadata = sample_metadata(ts, biology['target_diploids'])
    predict([path], metadata, biology, tmp_path / 'trace', method='trace_true_arg')
    predictions = pd.read_csv(tmp_path / 'trace/predictions.tsv', sep='\t')
    assert predictions.probability.between(0, 1).all()
    assert set(predictions.haplotype) == {f'h{i}' for i in range(20)}
    assert (predictions.end-predictions.start).sum() == 20*100000


def test_tract_length_intervals_resample_regions_with_zero_tracts():
    from ghostbench.simulation_qc import tract_summary

    frame = pd.DataFrame({'scenario': ['recent']*5, 'method': ['archie']*5, 'replicate': range(5)})
    tracts = pd.DataFrame([{'scenario': 'recent', 'method': 'archie', 'length_category': '<10 kb',
        'replicate': 0, 'called_true_bases': 5, 'true_callable_bases': 10}])
    result = tract_summary(tracts, frame, draws=100).iloc[0]
    assert result.regions == 5 and result.tracts == 1
    assert result.recall == 0.5
    assert 0 < result.bootstrap_defined_draws < 100


def test_average_precision_is_weighted_and_region_paired(tmp_path):
    from ghostbench.analysis import ranking_summary

    rows = []
    for replicate in range(5):
        root = tmp_path / str(replicate)
        data = root / 'data'
        hashes = {}
        for method in ['archie', 'trace_true_arg']:
            folder = data / method
            folder.mkdir(parents=True)
            segments = pd.DataFrame({'probability': [0.9, 0.8, 0.7],
                'truth': [True, False, True], 'bases': [30, 20, 10]})
            path = folder / 'segments.tsv'
            segments.to_csv(path, sep='\t', index=False)
            hashes[f'{method}/segments.tsv'] = digest(path)
            rows.append({'comparison_panel': 'oracle-genealogy', 'scenario': 'recent',
                'method': method, 'replicate': replicate, 'path': str(root)})
        write_json(root / 'manifest.json', {'status': 'complete', 'artifact_dir': 'data', 'artifact_hashes': hashes})
    summary, differences = ranking_summary(pd.DataFrame(rows), draws=100)
    assert np.allclose(summary.average_precision, 0.75+0.25*(40/60))
    assert np.allclose(summary.ci_low, summary.average_precision)
    assert np.allclose(differences.difference_ap_minus_archie, 0)
