"""Prospectively frozen eight-condition campaign under a cumulative 12-hour cap."""
import json
import time
from pathlib import Path

from .biology import model_signature
from .context_launch import validate_frozen_execution, validate_seed_roles
from .context_study import calibration, jobs
from .io import read_config, write_json
from .registry import digest
from .study import Budget, batch
from .trace_numeric import backend_record


def run():
    root = Path('results/full-local-v5').resolve()
    root.mkdir(parents=True, exist_ok=True)
    model = Path('work/archie-anopheles/model.rds').resolve()
    config = read_config('configs/full-local.yaml') | {'trace_binary_sha256': backend_record()['binary_sha256']}
    training = json.loads((model.parent/'training_summary.json').read_text())
    if training['biology_signature'] != model_signature(config):
        raise ValueError('Fixed model incompatible with baseline biology')
    validate_seed_roles(config, training)
    prior_path = Path('results/context-v4/budget.json')
    prior = json.loads(prior_path.read_text())
    if prior['running']:
        raise ValueError('Reconcile prior experiment before continuing')
    if not (root/'budget.json').exists():
        write_json(root/'budget.json', prior | {'limit_seconds':43200})
        write_json(root/'budget_carryover.json', {'source':str(prior_path), 'record':prior})
    protocol = {'study':'full-local-v5', 'config':config, 'independent_test_parents_per_condition':10,
        'validation_parents':6, 'thresholds':'new baseline validation only; fixed across all test histories',
        'training':'existing independently trained ArchIE model fixed', 'model_sha256':digest(model),
        'primary':'callable-base recall and achieved FDR; paired context AP differences secondary',
        'bootstrap':'2000 independent-parent resamples, paired across methods and contexts',
        'structure':'alternative-history call rates, not false-positive accuracy',
        'size_mismatch':'all simulated population sizes and size epochs multiplied by two; inference unchanged',
        'allocation_seconds':{'science_maximum':25200,'native_repair_and_pilot_maximum':7200,'analysis_reserve':1800},
        'previous_results':'immutable; new calibration required after explicit size-scaling implementation'}
    path=root/'protocol.json'
    if path.exists() and json.loads(path.read_text()) != protocol:
        raise ValueError('Protocol changed; refusing to resume')
    write_json(path,protocol)
    if (root/'frozen_thresholds.json').exists():
        validate_frozen_execution(root,model)
    started=time.monotonic()
    with Budget(root,43200) as budget:
        budget.deadline=min(budget.deadline-9000, started+25200)
        frozen=calibration(config,root,str(model),budget)
        batch(jobs(config,root,str(model),'test',range(10),frozen['thresholds']),config,root,budget)
    controls=list((root/'pairs/test').glob('*/*/pair.json'))
    complete=sum(json.loads(path.read_text()).get('status')=='complete' for path in controls)
    write_json(root/'completion.json',{'complete_parents':complete,'planned_parents':80,
        'status':'complete' if complete==80 else 'incomplete', 'science_elapsed_seconds':time.monotonic()-started})


if __name__=='__main__':
    run()
