"""Isolated, time-limited repair acceptance and independent-chain screen."""
import json
import shutil
import subprocess
import time
from pathlib import Path

import pandas as pd

from ghostbench.convergence import diagnose_tables, posterior_statistics
from ghostbench.io import run_command, write_json
from ghostbench.registry import digest, validate_complete
from ghostbench.singer_diagnostic import convert, native_chain
from ghostbench.study import Budget

ROOT=Path.cwd()
root=ROOT/'results/full-local-v5'
folder=root/'singer'
folder.mkdir(parents=True,exist_ok=True)
if (folder/'summary.json').exists():
    raise ValueError('Native investigation already recorded; inspect it instead of overwriting attempts')
record={'status':'unresolved','inferred_performance_claimed':False,
        'patch':'patches/singer-node-iterator.patch','patch_sha256':digest(ROOT/'patches/singer-node-iterator.patch')}
with Budget(root,43200) as budget:
    deadline=min(budget.deadline-1800,time.monotonic()+7200)
    upstream=next(p for p in [ROOT/'vendor/SINGER-final/SINGER/SINGER',ROOT/'vendor/SINGER-source/SINGER/SINGER'] if p.exists())
    commit=subprocess.check_output(['git','-C',str(upstream.parents[1]),'rev-parse','HEAD'],text=True).strip()
    if commit!='eb8e39b1a15be4a9a4df4fdaab61847bf73515d7':
        raise ValueError('Native repair requires the pinned upstream source')
    record['upstream_commit']=commit
    source=ROOT/'.tools/singer-repaired/source'
    shutil.copytree(upstream,source,dirs_exist_ok=True)
    path=source/'Node.cpp'
    original=path.read_text()
    old='        mutation_sites.erase(pos);\n        if (it->first == pos) {\n            it = mutation_sites.begin();\n        }\n'
    new='        // Reset the cached iterator before erasing its map node.\n        if (it->first == pos) {\n            it = mutation_sites.begin();\n        }\n        mutation_sites.erase(pos);\n'
    if original.count(old)!=1:
        raise ValueError('Unexpected Node.cpp source; refusing fuzzy patch')
    path.write_text(original.replace(old,new))
    build=source.parent
    flags=['-std=c++17','-O1','-g','-fsanitize=address,undefined','-fno-omit-frame-pointer']
    def command(args,log):
        return run_command(args,folder/log,timeout=max(0,deadline-time.monotonic()))
    try:
        command(['c++',*flags,'-I',str(upstream),str(ROOT/'tests/singer_node_regression.cpp'),str(upstream/'Node.cpp'),'-o',str(build/'node-regression-upstream')],'upstream-regression-build.log')
        try:
            command([str(build/'node-regression-upstream')],'upstream-regression.log')
        except RuntimeError:
            if 'heap-use-after-free' not in (folder/'upstream-regression.log').read_text():
                raise
            record['upstream_regression']='confirmed heap-use-after-free'
        else:
            raise RuntimeError('Upstream regression unexpectedly passed; inspect the test')
        command(['c++',*flags,'-I',str(source),str(ROOT/'tests/singer_node_regression.cpp'),str(source/'Node.cpp'),'-o',str(build/'node-regression')],'regression-build.log')
        command([str(build/'node-regression')],'regression.log')
        record['node_regression']='passed'
        files=sorted(source.glob('*.cpp'))
        sanitized=build/'singer-sanitized'
        command(['c++',*flags,*map(str,files),'-o',str(sanitized)],'sanitizer-build.log')
        record['sanitized_sha256']=digest(sanitized)
        # Replay the exact previous failing input and seed, not a selected easy input.
        previous,_=validate_complete(ROOT/'results/context-v4/pairs/pilot/null/0/short')
        config=json.loads((previous/'config.json').read_text())
        native_chain(sanitized,previous/'inputs/sequences.vcf',folder/'sanitizer-replay',config,
                     10000000,100,5,min(deadline,time.monotonic()+1200),max_failures=1)
        record['sanitizer_replay']='passed'
        binary=build/'singer'
        command(['c++','-std=c++17','-O3',*map(str,files),'-o',str(binary)],'production-build.log')
        record['production_sha256']=digest(binary)
        record['source_hashes']={p.name:digest(p) for p in source.glob('*') if p.suffix in {'.cpp','.hpp'}}
        screens=[]
        for retained in [50,100,200]:
            settings=config|{'sequence_length':100000,'singer_samples':retained,'singer_burnin':retained,'singer_thin':5}
            conditions=[]
            for index,scenario in enumerate(['null','intermediate']):
                data,_=validate_complete(root/'pairs/test'/scenario/'0/short')
                tables=[]
                for chain in range(2):
                    output=folder/'pilot'/str(retained)/scenario/f'chain-{chain}'
                    prefix=native_chain(binary,data/'inputs/sequences.vcf',output,settings,
                        15000000+index*1000+chain,retained*2,5,deadline,max_failures=5)
                    trees=convert(prefix,retained,retained*2,deadline)
                    stats=posterior_statistics(trees,settings,output,deadline)
                    stats.to_csv(output/'statistics.tsv',sep='\t',index=False)
                    tables.append(stats)
                result=diagnose_tables(tables)|{'scenario':scenario,'retained':retained}
                conditions.append(result)
            screens.append({'retained':retained,'conditions':conditions})
            record['screens']=screens
            write_json(folder/'summary.json',record)
            if all(item['status']=='screened' for item in conditions):
                record['status']='screened'
                record['selected_retained_samples']=retained
                break
        if record['status']=='screened':
            from ghostbench.evaluation import base_metrics, base_segments
            from ghostbench.trace_runner import predict
            frozen=json.loads((root/'frozen_thresholds.json').read_text())
            rows=[]
            for scenario in ['null','intermediate']:
                data,_=validate_complete(root/'pairs/test'/scenario/'0/short')
                trees=sorted((folder/'pilot'/str(record['selected_retained_samples'])/scenario).glob('chain-*/*.trees'))
                metadata=pd.read_csv(data/'inputs/samples.tsv',sep='\t')
                mask=pd.read_csv(data/'inputs/callable.tsv',sep='\t')
                parameters=json.loads((data/'config.json').read_text())
                output=folder/'threshold-transfer'/scenario
                seconds=predict(trees,metadata,parameters,output,method='trace',callable_intervals=list(zip(mask.start,mask.end)))
                predictions=pd.read_csv(output/'predictions.tsv',sep='\t')
                truth=pd.read_csv(data/'truth/ancestry.tsv',sep='\t')
                targets=metadata[metadata.population=='target'].haplotype.tolist()
                segments=base_segments(predictions,truth,targets,mask,require_dense=True)
                segments.to_csv(output/'segments.tsv',sep='\t',index=False)
                threshold=frozen['thresholds']['short']['trace_true_arg']
                rows.append({'scenario':scenario,'replicate':0,'method':'trace','trace_seconds':seconds,
                    'threshold_source':'oracle short-context validation transfer',**base_metrics(segments,threshold)})
            write_json(folder/'threshold-transfer/metrics.json',rows)
            record['descriptive_inferred_runs']=2
            record['qualification']='One parent per history; insufficient for a stable comparison. Oracle-calibrated thresholds are transferred, not calibrated on inferred validation.'
        record['note']='Isolated patched SINGER native replay and chain-screen results are recorded. '+record.get('qualification','No qualifying inferred accuracy established.')
    except Exception as error:
        record['error']=f'{type(error).__name__}: {error}'
        record['note']='Bounded patched-SINGER investigation stopped without qualifying inferred accuracy. '+record['error']
    finally:
        write_json(folder/'summary.json',record)
print(json.dumps(record,indent=2))
