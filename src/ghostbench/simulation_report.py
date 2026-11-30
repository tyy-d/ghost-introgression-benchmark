"""Write a report from completed simulation evidence, without filling absent results."""

import json
from pathlib import Path

import pandas as pd

from .analysis import collect, ranking_summary
from .figures import export_study
from .simulation_qc import export_qc


def number(value, digits=3):
    return 'undefined' if pd.isna(value) else f'{value:.{digits}f}'


def write_report(root, destination):
    root, destination = Path(root), Path(destination)
    frame, summary, differences, runs = export_study(root, destination)
    qc = export_qc(root, destination)
    ranking, ranking_differences = ranking_summary(frame)
    ranking.to_csv(destination / "average_precision.tsv", sep="\t", index=False)
    ranking_differences.to_csv(destination / "paired_average_precision.tsv", sep="\t", index=False)
    frozen = json.loads((root / 'frozen_thresholds.json').read_text())
    budget = json.loads((root / 'budget.json').read_text())
    model = Path('work/archie-anopheles/training_summary.json')
    training_result = json.loads(model.read_text()) if model.exists() else None
    sections = [
        '# Age-dependent recovery of unsampled ancestry in short mosquito-inspired regions',
        '', '## Research question and interpretation', '',
        'How does introgression age affect detection by ArchIE and TRACE under an Anopheles-inspired history? '
        'The primary experiment compares sequence-based ArchIE with TRACE supplied with true simulated genealogies. '
        'TRACE therefore has an information advantage. These results assess this oracle-genealogy comparison; '
        'they do not rank complete sequence-to-ancestry pipelines.', '',
        '## Biological model and data', '',
        'The size trajectory comes from the Ag1000G Gabon model GabonAg1000G_1A17 in stdpopsim 0.3.0: '
        '67 historical size changes plus the present epoch. Both sampled descendant populations follow independent '
        'copies until their assumed split at 50,000 generations. The unsampled donor diverges at 2,000,000 '
        'generations; its size and the deeper ancestral sizes equal the trajectory\'s final ancient size '
        '(409,527.128 diploid individuals). The donor and symmetric reference extension are experimental assumptions, '
        'not a fitted mosquito species history.', '',
        'The main mutation rate is 3.5e-9/base/generation, preserving the scale used to infer this demographic model. '
        'Recombination is 1.3e-8/base/generation, the published chromosome-3L average. JC69 mutations supply '
        'finite-sites nucleotide data. Strict biallelic, ancestral-oriented SNPs are shared by both detectors; '
        'unsupported sites, including historical third alleles, are excluded from both callable masks. '
        'All remaining bases are accessible and all genotypes are correctly phased. Each independent region spans '
        '100 kb and samples ten diploid target and ten diploid reference individuals; no donor is sampled.', '',
        'The test histories are no introgression, or a 5% pulse 500, 2,000, or 8,000 generations ago. '
        'Realized ancestry varies among independent regions and is not forced to equal 5%. Empty-ancestry '
        'positive-pulse regions are retained. Split times, pulse fraction and ages are controlled hypotheses.', '',
        '![Population history, diversity, SFS and LD](simulation_qc.png)', '',
        'The QC plot checks the imported demographic history and describes filtered diversity, site-frequency '
        'spectra and LD for these sample sizes. Published Gabon diversity around 0.015 is contextual; '
        'filtered summaries of our extended two-population model need not reproduce it exactly. '
        'These are plausibility checks, not a validation of the hypothetical donor history.', '',
        '## Methods and validation', '',
        'ArchIE was retrained using 2,000 independent 50-kb regions, equally allocated to the null and the three '
        'pulse ages. The published feature family and binomial classifier are retained. Training uses only '
        'near-unadmixed (<30%) or mostly introgressed (>70%) windows; mixed windows are omitted from training '
        'but included in primary evaluation. Training, validation, test and pilot seeds are disjoint. '
        'All three pulse ages are represented in training: the test evaluates new realizations within '
        'this history family, not transfer to an unseen introgression age.', '',
        'Six independent 100-kb intermediate-age validation regions select a threshold for each method, '
        'maximizing recall subject to estimated base-level FDR at most 5%, breaking ties toward a stricter '
        'threshold. Thresholds are frozen before test evaluation. TRACE uses a fixed 1,000,000-generation '
        'genealogical cutoff. A method with no qualifying nonempty validation call set abstains; undefined '
        'FDR is not evidence of FDR control.', '',
        '| Method | Frozen threshold | Validation status |', '|---|---:|---|']
    for method, item in frozen['operating_points'].items():
        sections.append(f"| {method} | {number(item['threshold'])} | {item['status']} |")
    if training_result:
        sections += ['', f"Training retained {training_result['labeled_haplotypes']:,} labeled haplotype-windows, "
                     f"including {training_result['positive_haplotypes']:,} positives. One-time training took "
                     f"{training_result['total_seconds']:.1f} seconds."]
    sections += ['', '## Primary results', '',
        'Counts use exact intersections over all callable bases, including mixed regions. Intervals resample '
        'independent simulation replicates with 2,000 draws and seed 20261101, retaining paired IDs for '
        'method differences. They do not resample individual bases or treat correlated haplotypes as independent.', '',
        '| History | Method | Replicates | Recall [95% CI] | Achieved FDR [95% CI] |', '|---|---|---:|---|---|']
    for (scenario, method), group in summary.groupby(['scenario', 'method'], sort=True):
        values = group.set_index('metric')
        def estimate(key):
            row = values.loc[key]
            return f"{number(row.estimate)} [{number(row.ci_low)}, {number(row.ci_high)}]"
        sections.append(f'| {scenario} | {method} | {int(group.replicates.iloc[0])} | {estimate("recall")} | {estimate("fdr")} |')
    sections += ['', '### Secondary precision-recall summary', '',
        'Average precision integrates the saved PR curves without selecting a new threshold. It is a '
        'secondary ranking summary; it does not replace the failed 5%-FDR operating target. Its 95% intervals '
        'resample independent regions, and paired differences use identical resampled region IDs.', '',
        '| History | Method | Average precision [95% CI] | Donor prevalence |', '|---|---|---:|---:|']
    for row in ranking.itertuples():
        sections.append(f'| {row.scenario} | {row.method} | {number(row.average_precision)} [{number(row.ci_low)}, {number(row.ci_high)}] | {number(row.donor_prevalence)} |')
    sections += ['', '![Frozen-threshold performance and FDR](performance.png)', '', 
        'Null false-called sequence:', '', '| Method | False-called kb / Mb [95% CI] |', '|---|---:|']
    for row in summary[(summary.scenario == 'null') & (summary.metric == 'false_called_kb_per_mb')].itertuples():
        sections.append(f'| {row.method} | {number(row.estimate)} [{number(row.ci_low)}, {number(row.ci_high)}] |')
    sections += ['', '![Deterministically selected localization error](localization.png)', '',
        'Thin colored lines show posterior scores; filled bars show calls under frozen operating points. '
        'The illustrated case follows the saved largest-FP/FN selection rule and deterministic ties. '
        'Tract-recall data distinguish boundary-censored tracts from complete observed tracts. '
        'Reported short-region performance includes boundary effects; 100-kb regions are not complete chromosomes.', '',
        '## Computation and reconstruction check', '',
        '![Inference cost and age-dependent detection](cost_robustness.png)', '',
        f"The cumulative experiment ledger records {budget['elapsed_seconds']/3600:.2f} elapsed hours against "
        'a twelve-hour cap, carrying forward earlier computation. At most two workers use one numerical '
        'thread each. Training is reported separately from per-region inference. Oracle TRACE excludes '
        'ARG reconstruction; SINGER+TRACE runtime, where available, includes reconstruction.', '']
    pilot = root / 'pilot/pilot.json'
    if pilot.exists():
        report = json.loads(pilot.read_text())
        sections.append(f"SINGER convergence screening status: **{report['status']}**. "
            'Screening uses two independent chains; at least two informative statistics must meet split-Rhat <=1.05 '
            'and ESS >=50. A constant statistic cannot establish mixing. The topology-based deep-coalescence '
            'fraction is a mixing proxy, not an ancestry label. Inferred SINGER uses its supported '
            '0.99 ancestral-polarization probability; exact 1.0 caused a native assertion in a preserved '
            'preflight attempt. The known simulated ancestor remains the VCF reference allele.')
    else:
        sections.append('SINGER screening has not yet run; no inferred-genealogy performance is claimed.')
    feasibility = root / 'inferred_feasibility.json'
    if feasibility.exists():
        audit = json.loads(feasibility.read_text())
        sections += ['', f"The optional pilot was stopped after {audit['native_starts_observed']} native starts "
            f"and {audit['native_recovery_seeds_observed']} recovery seeds, before a usable chain was available. "
            'This was a manual stop for repeated native failures, not a failed Rhat/ESS result. '
            'No inferred-genealogy accuracy or reconstruction-loss estimate is reported. '
            'The native logs and partial checkpoints are retained locally; their compact audit is distributed.']
    _, all_rows = collect(root)
    inferred = all_rows[all_rows.eligible_test.eq(True) & (all_rows.comparison_panel == 'inferred-genealogy')]
    if len(inferred):
        sections.append('The inferred subset uses the first three predetermined null/recent/older replicates. '
            'It transfers the oracle-calibrated TRACE threshold rather than independently targeting 5% inferred FDR. '
            'With fewer than five pairs per history, the reconstruction comparison is descriptive.')
        from .analysis import bootstrap_summary, paired_differences
        bootstrap_summary(inferred).to_csv(destination / 'inferred_performance.tsv', sep='\t', index=False)
        paired_differences(inferred).to_csv(destination / 'inferred_differences.tsv', sep='\t', index=False)
    failures = root / 'preflight_failures.json'
    if failures.exists():
        records = json.loads(failures.read_text())['runs']
        failed = sum(record['status'] == 'failed' for record in records)
        superseded = len(records)-failed
        sections += ['', f'{failed} preflight validation attempts failed and {superseded} completed preflight '
            'attempts were superseded before calibration. Strict historical-third-allele filtering required '
            "retraining. Upstream TRACE's float32 transition boundary required a documented open-interval "
            'repair [1e-6, 1-1e-6]; nonfinite and materially invalid estimates still fail. '
            'The original attempts and their charged computation are preserved.']
    tract_data = pd.read_csv(destination / 'tract_recall.tsv', sep='\t')
    recent_tracts = tract_data[(tract_data.method == 'archie') & (tract_data.scenario == 'recent')]
    whole_region = int(((recent_tracts.start == 0) & (recent_tracts.end == 100000)).sum())
    sections += ['', '## Limitations and conclusions', '',
        f'The recent condition contains {len(recent_tracts)} observed donor tracts, including {whole_region} '
        'spanning an entire 100-kb target haplotype. The cohort-wide donor proportion is small, but a '
        'particular haplotype can contain little or no within-region nonintrogressed background. '
        'TRACE initializes its emission model within each focal region, making this a plausible '
        'explanation for poor recent-ancestry score ranking. This mechanism is a hypothesis, not an '
        'isolated causal test. The reported age pattern is conditional on short-region context and '
        'cannot establish a general preference of either method for a particular introgression age.', '',
        'Average precision is prevalence-sensitive; realized donor prevalence is shown beside every '
        'estimate. The strict 5%-FDR endpoint yielded no qualifying validation operating point for '
        'either method. Null zero-call rates result from abstention and must not be presented as '
        'evidence of successful FDR control.', '', 
        'This study measures detection in a specified neutral demographic model. Finite-sites mutations, '
        'population-size changes and published rates improve biological motivation, but selection, inversions, '
        'gene conversion, fine-scale recombination maps, missing genotypes, phase error and sequencing error '
        'are omitted. No empirical accuracy or new extinct lineage is inferred.', '',
        'The oracle comparison changes information availability as well as algorithm. Any apparent advantage '
        'for TRACE must be described together with its true-genealogy input. Validation FDR may not transfer '
        'to different pulse ages; achieved test FDR is the reported result. Confidence intervals reflect '
        'between-region sampling within this model, not uncertainty in the demographic reconstruction.', '',
        '## Reproduction and references', '',
        'See the repository README and configs/anopheles-local.yaml. Published epochs and their hash are saved '
        'in published_backbone.json; per-run manifests record source, software, model and artifact hashes. '
        'performance.tsv, paired_differences.tsv, tract_recall.tsv and run_status.tsv provide numeric evidence.', '',
        '- Ag1000G Consortium (2017): https://doi.org/10.1038/nature24995',
        '- stdpopsim Anopheles catalog: https://popsim-consortium.github.io/stdpopsim-docs/stable/catalog.html',
        '- Durvasula and Sankararaman (2020): https://doi.org/10.1126/sciadv.aax5097',
        '- Zhang et al. (2026), TRACE: https://doi.org/10.1126/science.aef8874',
        '- Direct mutation-rate study (uncertainty discussion): https://pmc.ncbi.nlm.nih.gov/articles/PMC8742016/', '']
    (destination / 'research-report.md').write_text('\n'.join(sections))
    return frame, qc
