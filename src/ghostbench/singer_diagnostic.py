"""One sanitizer build, bounded native failures, and optional screened reconstruction."""

import json
import os
import random
import sys
import time
from pathlib import Path

import pandas as pd

from .io import run_command, write_json
from .registry import digest, validate_complete
from .study import Budget

ROOT=Path(__file__).resolve().parents[2]


def native_chain(binary,vcf,output,config,seed,n,thin,deadline,max_failures=5):
    """At most five actual failures; failed/missing output is never scored."""
    if not 1 <= max_failures <= 5:
        raise ValueError("Native failure cap must be between one and five")
    output=Path(output)
    output.mkdir(parents=True,exist_ok=True)
    prefix=output/'singer'
    rng=random.Random(seed)
    seeds=[seed]+[rng.randint(0,2**30-1) for _ in range(max_failures-1)]
    attempts=[]
    for index,chosen in enumerate(seeds):
        command=[str(binary),'-Ne',str(config['effective_size']),'-m',str(config['mutation_rate']),
            '-r',str(config['recombination_rate']),'-input',str(vcf).removesuffix('.vcf'),
            '-output',str(prefix),'-start','0','-end','100000','-polar','0.99',
            '-n',str(n),'-thin',str(thin),'-ploidy','2','-seed',str(chosen)]
        if index:
            command.append('-debug')
        log=output/f'attempt-{index}.log'
        remaining=deadline-time.monotonic()
        if remaining<=0:
            raise TimeoutError('SINGER diagnostic allocation exhausted')
        try:
            seconds=run_command(command,log,timeout=remaining)
            attempts.append({'seed':chosen,'status':'complete','seconds':seconds})
            write_json(output/'attempts.json',attempts)
            return prefix
        except RuntimeError as error:
            text=log.read_text(errors='replace')
            sanitizer='ERROR: AddressSanitizer' in text or 'runtime error:' in text or 'SUMMARY: UndefinedBehaviorSanitizer' in text
            attempts.append({'seed':chosen,'status':'sanitizer-failure' if sanitizer else 'native-failure','error':str(error)})
            write_json(output/'attempts.json',attempts)
            if sanitizer:
                raise RuntimeError(f'Sanitizer identified a native defect; see {log}') from error
    raise RuntimeError(f'SINGER exhausted {max_failures} native failures; see {output}')


def convert(prefix,start,end,deadline):
    converter=ROOT/'.tools/singer/convert_to_tskit'
    run_command([sys.executable,str(converter),'-input',str(prefix),'-output',str(prefix),
                 '-start',str(start),'-end',str(end),'-step','1'],prefix.parent/'convert.log',timeout=max(0,deadline-time.monotonic()))
    trees=sorted(prefix.parent.glob('*.trees'))
    if len(trees)!=end-start:
        raise RuntimeError('Incomplete SINGER posterior conversion')
    return trees


def diagnostic(root,model):
    root=Path(root).resolve()
    destination=root/'singer'
    destination.mkdir(exist_ok=True)
    summary_path=destination/'summary.json'
    if summary_path.exists():
        return json.loads(summary_path.read_text())
    # Require the planned primary expansion before spending on optional reconstruction.
    for scenario in ['null','recent','intermediate','older']:
        for replicate in range(10):
            control=root/'pairs/test'/scenario/str(replicate)/'pair.json'
            if not control.exists() or json.loads(control.read_text())['status']!='complete':
                raise ValueError('Complete all primary parent pairs before SINGER troubleshooting')
    report={'status':'running','maximum_seconds':2700,'maximum_native_failures_per_chain':5,
            'inferred_performance_claimed':False,'diagnostic_builds':1}
    write_json(summary_path,report)
    with Budget(root,21600) as budget:
        started=time.monotonic()
        deadline=min(budget.deadline-1800,started+2700)
        try:
            source=next(path for path in [ROOT/'vendor/SINGER-source/SINGER/SINGER',ROOT/'vendor/SINGER-final/SINGER/SINGER'] if path.exists())
            binary=ROOT/'.tools/singer-sanitize/singer'
            binary.parent.mkdir(parents=True,exist_ok=True)
            compiler=os.environ.get('CXX','c++')
            files=sorted(source.glob('*.cpp'))
            flags=['-std=c++17','-O1','-g','-fsanitize=address,undefined','-fno-omit-frame-pointer']
            run_command([compiler,*flags,*map(str,files),'-o',str(binary)],destination/'build.log',timeout=max(0,deadline-time.monotonic()))
            report['build']={'binary_sha256':digest(binary),'flags':flags,
                'sources':{path.name:digest(path) for path in sorted([*source.glob('*.cpp'),*source.glob('*.hpp')])}}
            input_data,_=validate_complete(root/'pairs/pilot/intermediate/0/short')
            config=json.loads((input_data/'config.json').read_text())
            native_chain(binary,input_data/'inputs/sequences.vcf',destination/'sanitizer-smoke',config,
                         config['pilot_chain_seed'],4,1,deadline)
            # Use the original production build for sampling/timings after a clean diagnostic run.
            from .convergence import diagnose_tables, posterior_statistics
            production=ROOT/'.tools/singer/singer'
            report['production_binary_sha256']=digest(production)
            settings=config|{'sequence_length':100000,'singer_samples':50,'singer_burnin':50,'singer_thin':5}
            screens=[]
            for case_index,scenario in enumerate(['null','intermediate']):
                data,_=validate_complete(root/'pairs/pilot'/scenario/'0/short')
                tables=[]
                for chain in range(2):
                    folder=destination/'pilot'/scenario/f'chain-{chain}'
                    prefix=native_chain(production,data/'inputs/sequences.vcf',folder,settings,
                        config['pilot_chain_seed']+case_index*1000+chain,100,5,deadline)
                    trees=convert(prefix,50,100,deadline)
                    table=posterior_statistics(trees,settings,folder/'diagnostics',deadline=deadline)
                    table.to_csv(folder/'diagnostics.tsv',sep='\t',index=False)
                    tables.append(table)
                screens.append({'scenario':scenario,**diagnose_tables(tables)})
                report['screening']=screens
                write_json(summary_path,report)
            if not all(row['status']=='screened' for row in screens):
                report.update(status='unresolved',note='Independent chains did not meet the predeclared screening criteria; no inferred accuracy is claimed.')
            else:
                report.update(status='screened',note='Two-chain pilot screened; subset uses transferred oracle thresholds and remains descriptive.')
                run_subset(root,destination,production,settings,deadline)
                report['inferred_performance_claimed']=True
        except Exception as error:
            report.update(status='unresolved',note=str(error))
        except BaseException as error:
            report.update(status='interrupted',note=f'{type(error).__name__}: {error}')
            raise
        finally:
            report['elapsed_seconds']=time.monotonic()-started
            write_json(summary_path,report)
    return report


def run_subset(root,destination,binary,config,deadline):
    from .evaluation import base_metrics, base_segments
    from .trace_runner import predict
    threshold=json.loads((root/'frozen_thresholds.json').read_text())['thresholds']['short']['trace_true_arg']
    metrics=[]
    for replicate in range(3):
        for case_index,scenario in enumerate(['null','recent','older']):
            if deadline-time.monotonic()<60:
                write_json(destination/'subset_status.json',{'status':'partial','completed':len(metrics)})
                return
            data,manifest=validate_complete(root/'pairs/test'/scenario/str(replicate)/'short')
            settings=json.loads((data/'config.json').read_text())|{'sequence_length':100000}
            folder=destination/'subset'/scenario/str(replicate)
            prefix=native_chain(binary,data/'inputs/sequences.vcf',folder,settings,
                config['pilot_chain_seed']+20000+1000*case_index+replicate,100,5,deadline)
            trees=convert(prefix,50,100,deadline)
            metadata=pd.read_csv(data/'inputs/samples.tsv',sep='\t')
            mask=pd.read_csv(data/'inputs/callable.tsv',sep='\t')
            seconds=predict(trees,metadata,settings,folder/'trace',method='trace',callable_intervals=list(zip(mask.start,mask.end)))
            calls=pd.read_csv(folder/'trace/predictions.tsv',sep='\t')
            truth=pd.read_csv(data/'truth/ancestry.tsv',sep='\t')
            segments=base_segments(calls,truth,metadata[metadata.population=='target'].haplotype.tolist(),mask,require_dense=True)
            metrics.append({'scenario':scenario,'replicate':replicate,'threshold_status':'transferred oracle short-context threshold',
                'trace_hmm_seconds':seconds,**base_metrics(segments,threshold)})
            segments.to_csv(folder/'segments.tsv',sep='\t',index=False)
            write_json(folder/'provenance.json',{'source_fingerprint':manifest['fingerprint'],
                'vcf_sha256':digest(data/'inputs/sequences.vcf'),'callable_sha256':digest(data/'inputs/callable.tsv'),
                'backend_sha256':settings['trace_binary_sha256'],'posterior_hashes':{path.name:digest(path) for path in trees}})
            pd.DataFrame(metrics).to_csv(destination/'subset_metrics.tsv',sep='\t',index=False)


def reproduce_failure(root):
    """One bounded diagnostic execution on the exact failed input, without rebuilding."""
    root=Path(root).resolve()
    destination=root/'singer'
    summary_path=destination/'summary.json'
    report=json.loads(summary_path.read_text())
    if 'sanitizer_reproduction' in report:
        return report
    binary=ROOT/'.tools/singer-sanitize/singer'
    if digest(binary)!=report['build']['binary_sha256']:
        raise ValueError('Diagnostic binary changed since the recorded build')
    original=json.loads((destination/'pilot/null/chain-0/attempt-0.command.json').read_text())
    command=list(original['command'])
    command[0]=str(binary)
    folder=destination/'sanitizer-reproduction'
    folder.mkdir(exist_ok=True)
    command[command.index('-output')+1]=str(folder/'singer')
    with Budget(root,21600) as budget:
        started=time.monotonic()
        allowance=min(300,2700-report['elapsed_seconds'],budget.remaining()-1800)
        try:
            if allowance<=0:
                raise TimeoutError('No remaining diagnostic allowance')
            seconds=run_command(command,folder/'native.log',timeout=allowance)
            result={'status':'completed-under-instrumentation','seconds':seconds,
                'note':'One instrumented chain is diagnostic only; production stability/convergence is not established'}
        except Exception as error:
            result={'status':'diagnostic-failure','error':str(error)}
        finally:
            elapsed=time.monotonic()-started
            report['elapsed_seconds']+=elapsed
        result['source_input_command']=original['command']
        report['sanitizer_reproduction']=result
        write_json(summary_path,report)
    return report
