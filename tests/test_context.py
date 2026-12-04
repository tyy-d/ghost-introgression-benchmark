"""Paired-context invariants and independent numerical checks."""

import numpy as np
import pandas as pd
import pytest

from ghostbench.context_audit import reference
from ghostbench.context_data import clip_intervals, crop_tree_sequence
from ghostbench.io import read_config
from ghostbench.simulation import donor_intervals, inference_sites, simulate


def test_cropping_preserves_genotypes_genealogies_and_pulse_truth():
    config = read_config('configs/anopheles-local.yaml')
    ts, _ = inference_sites(simulate(config, 6100000, length=10000, fraction=0.5))
    left, right = 2000, 8000
    crop = crop_tree_sequence(ts, left, right)
    assert np.array_equal(crop.samples(), ts.samples())
    sites = (ts.tables.sites.position >= left) & (ts.tables.sites.position < right)
    np.testing.assert_array_equal(crop.genotype_matrix(), ts.genotype_matrix()[sites])
    np.testing.assert_array_equal(crop.tables.sites.position, ts.tables.sites.position[sites]-left)
    for position in [0, 1000, 3000, right-left-1]:
        full_tree, focal_tree = ts.at(position+left), crop.at(position)
        for a, b in [(0, 1), (0, 20), (10, 30)]:
            assert full_tree.tmrca(a, b) == focal_tree.tmrca(a, b)
    truth = donor_intervals(ts, config['admixture_time'], range(20))
    expected = {node: [(max(a,left)-left,min(b,right)-left) for a,b in pieces if b>left and a<right] for node,pieces in truth.items()}
    assert expected == donor_intervals(crop, config['admixture_time'], range(20))


def test_clip_intervals_counts_exact_focal_bases():
    frame = pd.DataFrame({'start':[0,40,90], 'end':[40,90,120], 'probability':[.1,.8,.3]})
    clipped = clip_intervals(frame, 30, 100)
    assert list(zip(clipped.start,clipped.end)) == [(0,10),(10,60),(60,70)]
    assert (clipped.end-clipped.start).sum() == 70


def test_independent_hmm_reference_matches_direct_enumeration():
    from itertools import product
    emissions=np.log(np.array([[.2,.6,.1],[.8,.4,.9]]))
    p,q,pi0=.1,.3,.8
    transition=np.array([[1-p,p],[q,1-q]])
    weights=[]
    paths=list(product([0,1],repeat=3))
    for path in paths:
        weight=[pi0,1-pi0][path[0]]
        for index,state in enumerate(path):
            weight *= np.exp(emissions[state,index])
            if index:
                weight *= transition[path[index-1],state]
        weights.append(weight)
    total=sum(weights)
    expected=np.array([[sum(w for path,w in zip(paths,weights) if path[index]==state)/total for index in range(3)] for state in [0,1]])
    posterior,likelihood=reference(emissions,p,q,pi0)
    np.testing.assert_allclose(posterior,expected,rtol=1e-12)
    assert likelihood==pytest.approx(np.log(total))


def test_float64_kernel_matches_independent_reference():
    from ghostbench.trace_numeric import BUILD, kernel
    if not (BUILD/'build.json').exists():
        pytest.skip('Optional isolated extension must be built by the numerical audit command')
    from scipy.special import logsumexp
    emissions=np.ascontiguousarray(np.random.default_rng(17).normal(-3,5,(2,100)))
    expected,likelihood=reference(emissions,1e-12,1-1e-12,.99)
    alphas,_,actual=kernel().forward_algo_product(emissions,1e-12,1-1e-12,.99)
    betas,_,_=kernel().backward_algo_product(emissions,1e-12,1-1e-12)
    posterior=np.exp(alphas+betas-logsumexp(alphas+betas,axis=0))
    np.testing.assert_allclose(posterior,expected,atol=1e-8)
    assert actual==pytest.approx(likelihood,abs=1e-7)


def test_context_resampling_counts_parents_not_crops(tmp_path):
    from ghostbench.context_analysis import context_effects
    from ghostbench.io import write_json
    from ghostbench.registry import digest
    rows=[]
    for replicate in range(5):
        pair=tmp_path/str(replicate)
        for context in ['short','long']:
            folder=pair/context/'data'/'trace_true_arg'
            folder.mkdir(parents=True)
            # Long context ranks the true block first; short ranks the false block first.
            scores=[.9,.1] if context=='long' else [.1,.9]
            frame=pd.DataFrame({'probability':scores,'truth':[True,False],'bases':[10,10]})
            path=folder/'segments.tsv'
            frame.to_csv(path,sep='\t',index=False)
            write_json(pair/context/'manifest.json',{'status':'complete','artifact_dir':'data','artifact_hashes':{'trace_true_arg/segments.tsv':digest(path)}})
            rows.append({'scenario':'recent','method':'trace_true_arg','numeric_backend':'float64-audited',
                'replicate':replicate,'context_label':context,'path':str(pair/context)})
    result=context_effects(pd.DataFrame(rows),draws=100).iloc[0]
    assert result.paired_parent_regions==5
    assert result.short_ap==pytest.approx(.5) and result.long_ap==pytest.approx(1)
    assert result.difference_long_minus_short==pytest.approx(.5)
    assert result.ci_low==pytest.approx(.5) and result.ci_high==pytest.approx(.5)


def test_unverified_context_pair_is_excluded(tmp_path):
    from ghostbench.analysis import collect
    from ghostbench.io import write_json
    from ghostbench.registry import digest
    root=tmp_path/'pair'/'short'
    data=root/'data'
    data.mkdir(parents=True)
    write_json(data/'runtime.json',{})
    write_json(data/'base_metrics.json',[{'method':'archie'}])
    write_json(root/'manifest.json',{'status':'complete','artifact_dir':'data','role':'test','scenario':'recent',
        'replicate':0,'fingerprint':'fixture','identity':{'config':{'arg_source':'true','context_label':'short'},'thresholds':{'archie':.9}},
        'artifact_hashes':{p.name:digest(p) for p in data.iterdir()}})
    runs,metrics=collect(tmp_path)
    assert runs.status.tolist()==['invalid'] and not runs.eligible_test.any()
    assert metrics.empty


def test_native_failures_are_bounded_without_scoring_missing_output(tmp_path):
    import json
    import time

    from ghostbench.singer_diagnostic import native_chain
    executable=tmp_path/'fake-native'
    executable.write_text('#!/bin/sh\nexit 1\n')
    executable.chmod(0o755)
    config={'effective_size':100,'mutation_rate':1e-8,'recombination_rate':1e-8}
    with pytest.raises(RuntimeError,match='exhausted 5'):
        native_chain(executable,tmp_path/'not-a-real-input.vcf',tmp_path/'attempt',config,42,4,1,time.monotonic()+10)
    attempts=json.loads((tmp_path/'attempt/attempts.json').read_text())
    assert len(attempts)==5 and all(row['status']=='native-failure' for row in attempts)
    assert not (tmp_path/'attempt/predictions.tsv').exists()


def test_sanitizer_evidence_stops_retries_immediately(tmp_path):
    import json
    import time

    from ghostbench.singer_diagnostic import native_chain
    executable=tmp_path/'fake-sanitizer'
    executable.write_text('#!/bin/sh\necho "ERROR: AddressSanitizer: fixture only"\nexit 1\n')
    executable.chmod(0o755)
    config={'effective_size':100,'mutation_rate':1e-8,'recombination_rate':1e-8}
    with pytest.raises(RuntimeError,match='Sanitizer identified'):
        native_chain(executable,tmp_path/'unit-fixture.vcf',tmp_path/'attempt',config,42,4,1,time.monotonic()+10)
    attempts=json.loads((tmp_path/'attempt/attempts.json').read_text())
    assert len(attempts)==1 and attempts[0]['status']=='sanitizer-failure'


def test_frozen_calibration_rejects_changed_model_weights(tmp_path):
    from ghostbench.context_launch import validate_frozen_execution
    from ghostbench.io import write_json
    from ghostbench.registry import CORE_FILES, ROOT, digest
    model=tmp_path/'model.rds'
    model.write_bytes(b'unit fixture, not an R model')
    metadata=tmp_path/'training_summary.json'
    write_json(metadata,{'fixture':True})
    run=tmp_path/'validation'
    (run/'data').mkdir(parents=True)
    source={name:digest(ROOT/'src/ghostbench'/name) for name in CORE_FILES}
    source['archie_glm.R']=digest(ROOT/'scripts/archie_glm.R')
    write_json(run/'manifest.json',{'status':'complete','artifact_dir':'data','artifact_hashes':{},
        'identity':{'source':source,'model_sha256':digest(model),'model_metadata_sha256':digest(metadata)}})
    write_json(tmp_path/'frozen_thresholds.json',{'validation_runs':[{'path':str(run)}]})
    validate_frozen_execution(tmp_path,model)
    model.write_bytes(b'changed weights')
    with pytest.raises(ValueError,match='source/model changed'):
        validate_frozen_execution(tmp_path,model)


def test_trace_focal_features_match_before_context_fitting():
    from tracehmm.extract_cli import get_data
    config=read_config('configs/anopheles-local.yaml')
    ts,_=inference_sites(simulate(config,6100000,length=10000,fraction=.5))
    crop=crop_tree_sequence(ts,2000,8000)
    full=get_data(ts,list(range(20)),1000000,1000)[0]
    short=get_data(crop,list(range(20)),1000000,1000)[0]
    np.testing.assert_allclose(full[:,2:8],short,rtol=1e-12,atol=1e-6)


def test_demographic_size_mismatch_scales_all_epochs_without_changing_inference():
    from ghostbench.biology import demography, model_signature
    config=read_config('configs/anopheles-local.yaml')
    base=demography(config)
    changed=config | {'simulation_size_multiplier':2.0}
    doubled=demography(changed)
    assert model_signature(config)==model_signature(changed)
    for first,second in zip(base.populations,doubled.populations,strict=True):
        assert second.initial_size==pytest.approx(2*first.initial_size)
    for first,second in zip(base.events,doubled.events,strict=True):
        assert first.time==second.time
        if getattr(first,'initial_size',None) is not None:
            assert second.initial_size==pytest.approx(2*first.initial_size)
