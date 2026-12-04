"""CLI setup and analysis stages outside the frozen prediction implementation."""

import json
import sys
from pathlib import Path

from .biology import model_signature
from .context_study import initialize, run_context
from .io import run_command, write_json
from .study import Budget
from .trace_numeric import backend_record


def launch(config,root,model,stage):
    if stage not in {'train','core','expansion','reproduce'}:
        raise ValueError('Context study stages are audit, train, core, expansion and reproduce')
    config=config|{'trace_binary_sha256':backend_record()['binary_sha256']}
    root=initialize(config,root)
    model=Path(model).resolve()
    frozen_path=root/'frozen_thresholds.json'
    if frozen_path.exists() and not model.exists():
        raise ValueError('Restore the frozen campaign model rather than silently retraining it')
    if not model.exists():
        with Budget(root,21600) as budget:
            write_json(root/'training_config.json',config)
            run_command([sys.executable,'-m','ghostbench.campaign',str(root/'training_config.json'),str(model.parent)],
                        root/'training.stdout.log',timeout=budget.remaining())
    training=json.loads((model.parent/'training_summary.json').read_text())
    if training.get('biology_signature')!=model_signature(config):
        raise ValueError('The fixed ArchIE model is incompatible with this biology')
    validate_seed_roles(config,training)
    if frozen_path.exists():
        validate_frozen_execution(root,model)
    if stage=='train':
        return
    if stage=='reproduce':
        return reproduce_context(root,model)
    if stage not in {'core','expansion'}:
        raise ValueError('Context study stages are audit, train, core and expansion')
    return run_context(config,root,model,stage)


def validate_seed_roles(config, training):
    roles = {
        'training': set(range(training['seed'],training['seed']+2*training['windows'])),
        'validation': {config['validation_seed']+2*replicate+mutation for replicate in range(6) for mutation in [0,1]},
        'test': {config['seed']+1000*condition+2*replicate+mutation for condition in range(len(config['scenarios'])) for replicate in range(10) for mutation in [0,1]},
        'pilot': {config['pilot_simulation_seed']+1000*condition+mutation for condition in range(4) for mutation in [0,1]},
        'chains': {config['pilot_chain_seed']+1000*condition+chain for condition in range(4) for chain in range(2)}}
    for first,a in roles.items():
        for second,b in roles.items():
            if first < second and a & b:
                raise ValueError(f'Overlapping RNG roles: {first} / {second}')


def validate_frozen_execution(root,model):
    from .registry import CORE_FILES, ROOT, digest, validate_complete
    frozen=json.loads((Path(root)/'frozen_thresholds.json').read_text())
    expected={name:digest(ROOT/'src/ghostbench'/name) for name in CORE_FILES}
    expected['archie_glm.R']=digest(ROOT/'scripts/archie_glm.R')
    for record in frozen['validation_runs']:
        _,manifest=validate_complete(record['path'])
        identity=manifest['identity']
        if identity['source']!=expected or identity['model_sha256']!=digest(model) or identity['model_metadata_sha256']!=digest(Path(model).parent/'training_summary.json'):
            raise ValueError('Frozen calibration source/model changed; use a new campaign directory')


def reproduce_context(root,model,budget_seconds=21600):
    import tskit

    from .registry import digest, validate_complete
    root=Path(root).resolve()
    original=root/'pairs/test/recent/0'
    config=json.loads((original/'source/dataset.json').read_text())['config'] | {'role':'reproduction'}
    output=root/'reproduction/recent/0'
    frozen=json.loads((root/'frozen_thresholds.json').read_text())
    with Budget(root,budget_seconds) as budget:
        spec=root/'reproduction.spec.json'
        write_json(spec,{'kind':'context','config':config,'output':str(output),'model':str(model),
            'thresholds':frozen['thresholds'],'timeout':min(600,budget.remaining())})
        run_command([sys.executable,'-m','ghostbench.worker',str(spec)],root/'reproduction.stdout.log',timeout=min(600,budget.remaining()))
        comparisons={}
        for context in ['short','long']:
            first,_=validate_complete(original/context)
            second,_=validate_complete(output/context)
            names=['inputs/sequences.vcf','inputs/samples.tsv','inputs/callable.tsv','inputs/context_callable.tsv',
                   'truth/ancestry.tsv','archie/predictions.tsv','trace_true_arg/predictions.tsv']
            checks={name:digest(first/name)==digest(second/name) for name in names}
            a,b=tskit.load(first/'truth/ancestry.trees').dump_tables(),tskit.load(second/'truth/ancestry.trees').dump_tables()
            a.provenances.clear()
            b.provenances.clear()
            checks['genealogy_equal_ignoring_provenance_timestamps']=a.equals(b)
            if not all(checks.values()):
                raise ValueError(f'Independent reproduction differs: {context}: {checks}')
            comparisons[context]=checks
        write_json(root/'reproduction.json',{'status':'passed','parent':'recent/0','independently_resimulated':True,
            'comparisons':comparisons,'excluded_from_test_replication':True})
