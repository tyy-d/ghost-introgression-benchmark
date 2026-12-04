# Ghost Introgression Benchmark

A reproducible comparison of **ArchIE** and **SINGER + TRACE** for ancestry from an
unsampled donor. The project separates research evidence, diagnostic runs, and
interactive threshold previews.

**Milestones:** minimal presentable version and written professor/TA approval by
**November 14**; final readiness targeted for **December 7**. The assignment states
**December 8** as the submission deadline. See [course requirements](reports/course-requirements.md).

## Full local campaign (December 3)

The twelve-hour cumulative campaign completed **80 independent test parents**
(ten in each of eight histories) and six fresh validation parents. It extends the
paired-context design with rare introgression, ancestral migration, reference
admixture, and doubled population-size epochs. Calibration is frozen before test
execution; the independently trained ArchIE model remains fixed. Historical
results are preserved. All 56 tests and the full-data explorer checks pass.

The isolated SINGER patch passed the memory-error regression and full sanitizer
replay. Twelve production chains completed without retries, but the 50/100/200
sample settings failed the complete mixing screen. **Inferred accuracy remains
unclaimed.** The reconstruction limitation is statistical after this repair,
not a completed comparison of full pipelines.

See [the full protocol](reports/full-local-plan.md) and the generated
[full results report](reports/full-local-v5/research-report.md). The report separates
oracle-genealogy accuracy from native reconstruction feasibility; successful
native execution alone does not establish convergence. Twelve hours is a cap,
not a required duration of repeated computation.

```bash
export MPLCONFIGDIR="$PWD/.cache/matplotlib"
.venv/bin/python -m ghostbench.full_study
.venv/bin/python scripts/continue_full.py
.venv/bin/ghostbench view --output reports/full-local-v5/explorer-results
```

The continuation performs bounded isolated SINGER repair acceptance, chain
screening, a fresh reproduction, exports and full-data explorer verification.
It requires local artifacts from the earlier study for the exact native failure
replay. Browsing the distributed results requires no raw data or native build.
Completed native investigations are not overwritten by retrying this command.
Source/model changes require a new calibration campaign; use the archived Git
commit to reproduce an older campaign's exact source fingerprint.

## Paired context follow-up (December 2 update)

The six-hour cumulative local follow-up completed **40 independent 1-Mb test
parents**, six validation parents and two numerical/runtime pilot parents. Each
parent supplies 100-kb and 1-Mb inputs; both are scored on the identical central
100 kb. ArchIE is unchanged on those bases, as required by the negative control.
TRACE on true genealogies has positive paired average-precision effects in all
three introgression conditions (parent-bootstrap 95% intervals exclude zero).
Long-context TRACE test FDR is **9.5-11.7%, exceeding the 5% validation target**.
ArchIE has no qualifying nonempty operating point. These results support a context
effect under this model, not a ranking of complete sequence-analysis pipelines.

See the [current research report](reports/context-v4/research-report.md),
[three figures and tables](reports/context-v4/), and
[portable explorer bundle](reports/context-v4/explorer-results/).
The isolated float64 TRACE backend passed independent numerical checks before
science; its hashes and limited sensitivity audit are distributed with the results.
One SINGER sanitizer build confirmed a heap-use-after-free in `Node::write_state`
on the failing null input after five production failures. Reconstruction remains
unresolved; no inferred-ARG accuracy or reconstruction-loss result is claimed.

From the repository root, after the installation steps below:

```bash
export MPLCONFIGDIR="$PWD/.cache/matplotlib"
.venv/bin/ghostbench context-study --stage audit
.venv/bin/ghostbench context-study --stage train
.venv/bin/ghostbench context-study --stage core
.venv/bin/ghostbench context-study --stage expansion
.venv/bin/ghostbench context-study --stage reproduce
.venv/bin/ghostbench context-report
.venv/bin/python scripts/package_context.py
.venv/bin/python scripts/verify_context.py
.venv/bin/ghostbench view --output reports/context-v4/explorer-results
```

The train stage reuses the compatible fixed model when present. On a clean setup
it trains that model first. Source/model fingerprints must match frozen calibration
for resumption. A different binary build requires a fresh campaign and calibration;
the saved numerical results are never silently reused with incompatible software.
The optional `ghostbench context-singer --model work/archie-anopheles/model.rds`
command performs the bounded native diagnostic; it is unnecessary for browsing.
The cumulative ledger includes historical time and all new experiment stages;
workers are capped at two, with one numerical-library thread each. Stop once the
specified matrix is complete. Raw genomes, ARGs and binaries remain ignored.

## Historical simulation-only local study (November 29)

The primary simulation study is complete: six validation regions and ten test regions
per condition (forty total), using both actual methods. Neither method met the
nonempty 5% validation-FDR target; secondary PR summaries and uncertainty are
reported without changing that endpoint. SINGER repeatedly restarted natively,
so the optional reconstruction check remains unresolved. All 45 tests pass.

See [the results report](reports/anopheles-local-v3/research-report.md),
[the figures and tables](reports/anopheles-local-v3/), and
[the portable explorer data](reports/anopheles-local-v3/explorer-results/).
The TA-approved direction uses published mosquito-inspired simulations. See
[the redesign](reports/simulation-redesign.md) and `configs/anopheles-local.yaml`.
The primary comparison is **ArchIE versus oracle TRACE supplied with true simulated
genealogies**. TRACE has extra information; this is not a ranking of complete
sequence-analysis pipelines. A bounded SINGER subset tests reconstruction and
threshold transfer separately. Empirical inference and HPC are outside this study.

```bash
export MPLCONFIGDIR="$PWD/.cache/matplotlib"
.venv/bin/ghostbench local-study --stage train
.venv/bin/ghostbench local-study --stage core
.venv/bin/ghostbench local-study --stage expansion
.venv/bin/ghostbench local-study --stage inferred
.venv/bin/ghostbench simulation-report
.venv/bin/ghostbench view --output results/anopheles-local-v3
```

The campaign carries prior elapsed computation forward and charges training,
failed jobs and retries. The inferred stage has a two-hour allowance within the
cumulative twelve-hour budget. No SINGER convergence gate applies to true genealogies.
For a fresh checkout, `ghostbench view` automatically opens the distributed
processed-results bundle. Its summaries and intervals were verified against the
local experiment output. A fresh reproduction produced byte-identical inputs
and both method predictions. The cumulative compute ledger used about 0.62 hours
including carried historical time; raw data, ARGs and models stay ignored.

The known ancestor is encoded as REF/0, unsupported finite-sites alleles are
masked, and the old ArchIE model is rejected for this biological configuration.
Training/validation/test seeds are disjoint. Published history and hypothetical
donor assumptions are documented separately. Existing November 1 results below
are historical functionality evidence, not the new experiment's results.

## Historical November MVP

- [Approval proposal](reports/approval-proposal.md), ready for student review and submission.
- [November MVP report](reports/nov14-mvp/research-report-draft.pdf), with five text
  pages plus figures, 12-point type and 1.5 spacing. It is a draft, not an approval record.
- A read-only explorer with performance, ancestry-track and run-quality views.
- A portable processed-results demonstration in `reports/nov14-mvp/explorer-results/`.
- Exact callable-base scoring, validation-only FDR calibration, paired replicate
  bootstrapping, convergence screening, integrity checks, and bounded job execution.

The original [smoke report](reports/smoke/report.md) is preserved as historical
functionality evidence. Its perfect window-level scores excluded mixed regions.
**They are not the current primary evaluation.** The new diagnostic run includes
all callable bases and reveals errors at the unfrozen 0.5 threshold. Neither that
single seed nor an explorer threshold preview establishes comparative accuracy.

## Open the explorer

From this project directory, using the already installed local environment:

```bash
export MPLCONFIGDIR="$PWD/.cache/matplotlib"
.venv/bin/ghostbench view --output results/research-v2
```

Open the printed localhost URL. For a fresh checkout without raw experiment output,
use the portable demonstration instead:

```bash
.venv/bin/ghostbench view --output reports/nov14-mvp/explorer-results
```

The explorer never launches jobs or modifies frozen thresholds. It filters saved
results, validates hashes, links genomic x-axes, and exports PNG/SVG/PDF plus TSV and
selection metadata. Start/End controls define the export range; transient mouse
zoom is not saved. Threshold previews are labeled **EXPLORATORY PREVIEW** and are
excluded from research summaries. Validation results are not displayed as test evidence.

## Install a clean environment

Requires Git, Conda, and a C++17 compiler:

```bash
bash scripts/bootstrap.sh
conda activate "$PWD/.tools/environment"
```

The bootstrap pins upstream source commits and installs Python, R and explorer
requirements inside the project. Empirical libraries are optional:
`pip install -e '.[empirical]'`. The current verified checkout instead uses `.venv/`
and `.tools/r/`; executable discovery supports both arrangements. `SINGER_BINARY`
points to the official Python wrapper `singer_master`, not the C++ core executable.
`RSCRIPT` can override R discovery. Package versions and upstream commits are recorded.

The inherited Python/readline sandbox requires this test invocation:

```bash
PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 MPLCONFIGDIR=.cache/matplotlib .venv/bin/python \
  -m pytest -p no:debugging -p no:capture -q
.venv/bin/ruff check src tests scripts
```

## Execute the research protocol

```bash
# Always use a new directory for a genuinely changed scientific configuration.
.venv/bin/ghostbench pilot --config configs/research.yaml --output results/research-v2
.venv/bin/ghostbench calibrate --config configs/research.yaml --output results/research-v2
.venv/bin/ghostbench benchmark --config configs/research.yaml --output results/research-v2 --stage core
.venv/bin/ghostbench summarize --output results/research-v2
.venv/bin/ghostbench export --output results/research-v2 --destination reports/research-v2
.venv/bin/ghostbench paper --output results/research-v2 --destination reports/nov14-mvp
```

The first long pilot was interrupted and remains unscreened; calibration and the
replicated study have not run. Before retrying this local campaign, archive the
existing `results/research-v2/pilot/` directory under a dated history directory,
then rerun the pilot with the same study root and budget ledger. Its source
fingerprint is preserved and must not be rewritten. See [execution status](reports/setup-status.md).

The pilot must finish with screened settings before calibration or research
inference proceeds. Unresolved convergence is reported rather than silently ignored.
The pilot runs two independent chains for baseline and null datasets, trying
50/50, 100/100 and 200/200 retained/burn-in samples, thinning five. Screening uses
classical split R-hat <=1.05 and ESS >=50 for scalar statistics; constants alone
cannot prove mixing, and a passing pilot does not prove convergence in every test run.

Calibration uses **six independent 1-Mb baseline regions**. Each method maximizes
validation recall subject to estimated base-level FDR <=5%, preferring stricter
thresholds on ties. A method with no qualifying nonempty call set abstains. Thresholds
are frozen before testing. Report achieved test FDR; a validation target is not a
guarantee under changed histories or ancestry prevalence.

Core scheduling interleaves conditions and initially targets five replicates per
condition. Only after that stage and within the remaining budget:

```bash
.venv/bin/ghostbench benchmark --output results/research-v2 --stage expansion
.venv/bin/ghostbench benchmark --output results/research-v2 --stage stress
```

Expansion adds replicates 5-9; stress tests add five replicates each of reference
admixture and demographic mismatch. The ArchIE model remains fixed. Study execution
allows at most four workers, one numerical-library thread per worker, and twelve
elapsed batch hours. The pilot is included in that budget and separately capped
at two hours. No new work is scheduled when the remaining budget is below the
estimated job duration. Keep a single study directory for the campaign so elapsed
budgets carry across batches. Changing directories must not be used to evade the budget.

## Evaluation and interpretation

Primary metrics use exact intersections of called and true ancestry at each
method's native resolution over **all callable bases**, including mixed regions.
TP, FP, FN and TN are base counts. Common 50-kb scores remain secondary diagnostics.
Undefined FDR/precision means no called bases, not perfect FDR control. The pure-null
condition is summarized by false-called callable fraction and false-called kb/Mb.
The structure scenario includes ancestral migration: report its call rate, not an
ordinary false-positive rate against a biologically unadmixed truth.

Confidence intervals resample independent simulation replicates with 2,000 bootstrap
draws and seed 20261101. Paired differences use the same replicate IDs for both
methods. With fewer than five usable pairs, results remain descriptive without
confidence intervals. Unscheduled, failed, interrupted, corrupted and diagnostic-only
runs remain visible. The displayed illustrative research cases are selected by the
largest FP/FN region with deterministic tie-breaking, not by visual appeal.

## Run integrity and data layout

Each managed run stores a manifest and fresh numbered attempt directories. Its
identity covers configuration, RNG seeds, input/model/source/software hashes and
thresholds. Only matching, completed, hash-validated results are cached. Changed
configurations and altered/missing output are rejected. Incomplete attempts are
not reused as successful results. Missing method files are never scored as zero ancestry.

- `inputs/`: phased biallelic VCF, ordered sample metadata, callable intervals.
- `truth/`: exact migration-based ancestry and true ARGs, separate from detector inputs.
- Method directories: predictions, exact scoring segments, PR curves and secondary grids.
- Run metadata: configuration, versions, wall/CPU time and memory availability notes.

Prediction TSV columns are `replicate`, `method`, `haplotype`, `chromosome`, `start`,
`end`, `probability`; intervals are **zero-based half-open**, unlike one-based VCF
positions. Genome length and generation-based times are explicitly labeled.

The explorer bundle contains processed intervals only, with a distinct fingerprint.
It cannot be resumed as an inference run. Raw genomes, ARGs, models, environments,
local settings and bulk results remain ignored. The historical smoke report is not overwritten.

## Empirical readiness and course submission

```bash
.venv/bin/ghostbench readiness --config configs/empirical.yaml --output results/empirical-readiness
```

The bounded metadata check encountered HTTP 403 responses from the documented GCS
URLs. This is an access result, not evidence that the public dataset does not exist.
Empirical inference remains gated on QC/relatedness evidence, ancestral polarization,
species parameters, a correctly sized ArchIE model, and validation-frozen thresholds.
Do not treat reference alleles as ancestral or the controlled software parameters
as fitted mosquito biology. Optional biological observations would be exploratory.

The final paper should follow the course's approximate two-page introduction,
2-3 results pages excluding figures, and 1-2 discussion pages, plus annotated
executed code. The student must obtain written approval by November 14. This
software does not send messages to instructors or claim approval was obtained.

## Sources

- [Durvasula and Sankararaman, 2020](https://doi.org/10.1126/sciadv.aax5097)
- [Zhang et al., TRACE, 2026](https://doi.org/10.1126/science.aef8874)
- [ArchIE source](https://github.com/sriramlab/ArchIE)
- [TRACE source](https://github.com/YulinZhang9806/trace)
- [SINGER source and convergence guidance](https://github.com/popgenmethods/SINGER)
- [Ag1000G public phased data](https://www.malariagen.net/data_package/ag1000g-phase3-hap/)
- [Anopheles mutation-rate study](https://pmc.ncbi.nlm.nih.gov/articles/PMC8742016/)
