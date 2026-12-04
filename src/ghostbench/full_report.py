"""Full-campaign summaries using the explorer's callable-base aggregation."""
import json
import shutil
from pathlib import Path

import pandas as pd

from .context_analysis import summarize_context
from .context_report import context_track, selected_track
from .figures import COLORS, LABELS, figure_bytes, static_performance, static_tracks
from .io import write_json
from .study import Budget


def export():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    root=Path('results/full-local-v5')
    destination=Path('reports/full-local-v5')
    destination.mkdir(parents=True,exist_ok=True)
    with Budget(root,43200):
        frame,summary,ranking,effects,curves=summarize_context(root)
        for name,table in [('replicate_metrics',frame),('performance',summary),('average_precision',ranking),('context_effects',effects),('pr_curves',curves)]:
            table.to_csv(destination/f'{name}.tsv',sep='\t',index=False)
        long=frame[frame.context_label=='long']
        fig=static_performance(long,summary[summary.context_label=='long'],curves[(curves.context_label=='long') & (curves.scenario!='structure')])
        axis=fig.axes[2]
        axis.clear()
        positive_curves=curves[(curves.context_label=='long') & ~curves.scenario.isin(['null','structure'])]
        palette=plt.get_cmap('tab10')
        for index,(scenario,group) in enumerate(positive_curves.groupby('scenario',sort=True)):
            for method,values in group.groupby('method',sort=True):
                axis.plot(values.recall,values.precision,color=palette(index),
                          linestyle='-' if method=='archie' else '--',linewidth=1,
                          label=f'{scenario}: {"ArchIE" if method=="archie" else "TRACE oracle"}')
        axis.set(xlabel='Recall',ylabel='Precision',xlim=(0,1),ylim=(0,1.02))
        axis.legend(fontsize=6,ncol=2,loc='upper right')
        figures={'performance':fig}
        choice=selected_track(frame)
        if choice:
            COLORS.update(trace_short='#777777',trace_long='#D55E00')
            LABELS.update(trace_short='TRACE: 100-kb context (oracle)',trace_long='TRACE: 1-Mb context (oracle)')
            figures['matched_tracks']=static_tracks(*context_track(choice))
            write_json(destination/'track_selection.json',choice)
        fig,axes=plt.subplots(1,2,figsize=(10,4),constrained_layout=True)
        labels=[]
        timing=[]
        for method,key in [('archie','archie_inference_seconds'),('trace_true_arg','trace_true_arg_seconds')]:
            for context in ['short','long']:
                timing.append(frame[(frame.method==method)&(frame.context_label==context)][key].tolist())
                labels.append(f'{method}\n{context}')
        axes[0].boxplot(timing,tick_labels=labels)
        axes[0].set(yscale='log',ylabel='Inference wall time (s)')
        rows=effects[effects.method=='trace_true_arg']
        for index,row in enumerate(rows.itertuples()):
            if pd.notna(row.difference_long_minus_short):
                axes[1].scatter(index,row.difference_long_minus_short,color='#D55E00')
                axes[1].vlines(index,row.ci_low,row.ci_high,color='#D55E00')
        axes[1].set(xticks=range(len(rows)),xticklabels=rows.scenario,ylabel='Oracle TRACE AP: long minus short')
        axes[1].tick_params(axis='x',labelsize=7,rotation=40)
        axes[1].axhline(0,color='black',linewidth=.7)
        figures['cost_and_robustness']=fig
        for name,fig in figures.items():
            for ext in ['png','svg']:
                (destination/f'{name}.{ext}').write_bytes(figure_bytes(fig,ext))
            plt.close(fig)
        frozen=json.loads((root/'frozen_thresholds.json').read_text())
        text=['# Full local ghost-introgression benchmark','',
            '## Design','',
            'This prospectively specified extension uses ten independent 1-Mb parents in each of eight histories. '
            'Six independent intermediate-age validation parents select recall-maximizing nonempty thresholds at estimated FDR <=5%. '
            'The existing independently trained ArchIE model is fixed. All test histories use the same frozen thresholds. '
            'Validation/test seeds start at 12/13 million and are disjoint from earlier campaigns. '
            'Both contexts score only the same central 100 kb; crops and haplotypes are not independent replicates.','',
            'The published stdpopsim 0.3.0 Anopheles Gabon backbone, mutation rate 3.5e-9 and recombination rate 1.3e-8 '
            'are retained. The unsampled-donor extension is hypothetical: donor/reference divergence 2,000,000/50,000 generations. '
            'Histories are null; 5% pulses at 500, 2,000, 8,000 generations; 1% at 2,000; ancestral migration; '
            '5% admixture into the reference; and doubling every simulated population-size epoch while inference assumptions remain baseline. '
            'Neutrality, correct phasing and known ancestral states are simplifying assumptions.','',
            'TRACE receives true genealogies with population/migration labels removed, an explicit information advantage. '
            'These primary results do not rank complete sequence-analysis pipelines. The separately audited float64 backend '
            'is used uniformly. Historical studies are preserved; new calibration follows the explicit size-scaling implementation.','',
            '## Results and uncertainty','',
            f'Integrity-checked usable method/context rows: {len(frame)}; independent test parents: {frame.parent_region_id.nunique()}. '
            'Missing or failed results are never interpreted as no ancestry. See summary/run_status.tsv for all statuses. '
            'Intervals resample independent parents 2,000 times, paired across methods and contexts; fewer than five paired parents '
            'are descriptive only. Main endpoints are exact callable-base recall and achieved FDR; context AP differences are secondary.','',
            '| History | Method | Recall (long) | Achieved FDR (long) | Parents |','|---|---|---:|---:|---:|']
        for (scenario,method),group in summary[summary.context_label=='long'].groupby(['scenario','method']):
            values=group.set_index('metric')
            def fmt(value):
                return 'undefined' if pd.isna(value) else f'{value:.3f}'
            text.append(f'| {scenario} | {method} | {fmt(values.loc["recall","estimate"])} | {fmt(values.loc["fdr","estimate"])} | {int(values.replicates.iloc[0])} |')
        text += ['', '### Null and alternative-history call rates', '',
                 '| History | Method | Called kb/Mb (long) |', '|---|---|---:|']
        for row in summary[(summary.context_label=='long') & summary.scenario.isin(['null','structure']) & (summary.metric=='call_rate')].itertuples():
            text.append(f'| {row.scenario} | {row.method} | {1000*row.estimate:.3f} |')
        text += ['', 'The 5% validation target is not a guarantee under new histories. No qualifying nonempty operating point '
            'means abstention, with precision/FDR undefined; it is not evidence of error control. '
            'The structure condition is interpreted only as an alternative-history call rate. Null false-called kb/Mb, '
            'structure call rates, confidence intervals and denominators are in performance.tsv.','',
            '![Frozen performance and PR ranking](performance.png)','',
            '![Matched focal tracks](matched_tracks.png)','',
            'The illustrated haplotype maximizes integrated absolute score change without truth filtering; '
            'it is an extreme, not typical, example. Colored bars use frozen thresholds; pale gray marks callable sequence, '
            'pink outlines false negatives, black outlines false positives. Coordinates are rebased to the central 100 kb.','',
            '![Runtime and context sensitivity](cost_and_robustness.png)','',
            '## Operating points','', '```json',json.dumps(frozen['operating_points'],indent=2),'```','',
            '## Reproducibility and limitations','',
            'Run `python -m ghostbench.full_study` and `python -m ghostbench.full_report` from the installed environment. '
            'The twelve-hour cumulative ledger carries forward 3,840.636802 seconds of prior computation. '
            'Two workers each use one numerical thread. Raw genomes, ARGs and binaries remain ignored. '
            'Selection, inversions, local maps and sequencing uncertainty are omitted. Results are conditional on this model, '
            'not evidence that a new ghost lineage exists. Sources: stdpopsim AnoGam/GabonAg1000G_1A17 '
            '(https://doi.org/10.1038/nature24995), ArchIE (https://doi.org/10.1126/sciadv.aax5097), '
            'TRACE (https://doi.org/10.1126/science.aef8874).','']
        singer=root/'singer/summary.json'
        if singer.exists():
            record=json.loads(singer.read_text())
            text += ['## Inferred-genealogy feasibility','',f"Status: {record['status']}. "+record.get('note','See native diagnostic evidence.'),'',
                'The pinned upstream node regression reproduces heap-use-after-free; the minimal iterator-lifetime patch passes '
                'that regression and the full failing-input sanitizer replay. This repairs one confirmed defect, not a proof '
                'that the native program is free of all defects. The default historical binary is untouched.','',
                '| Retained / burn-in | History | Statistic | Split R-hat | ESS | Screen |',
                '|---|---|---|---:|---:|---|']
            for screen in record.get('screens',[]):
                for condition in screen['conditions']:
                    for name,item in condition['diagnostics'].items():
                        text.append(f"| {screen['retained']} | {condition['scenario']} | {name} | {item.get('rhat')} | {item.get('ess')} | {item['status']} |")
            text += ['', 'Screening requires split R-hat <=1.05 and ESS >=50 with at least two informative summaries. '
                'Constant statistics do not establish mixing. These are scalar diversity/incompatibility/topology proxies, '
                'not proof of convergence of the complete ARG posterior or of ancestry calls. '
                'Unscreened chains are excluded from inferred-accuracy conclusions.','']
        else:
            text += ['## Inferred-genealogy feasibility','','Native repair/pilot pending; no inferred accuracy claimed.','']
        (destination/'research-report.md').write_text('\n'.join(text))
    shutil.copy2(root/'budget.json',destination/'budget.json')


if __name__=='__main__':
    export()
