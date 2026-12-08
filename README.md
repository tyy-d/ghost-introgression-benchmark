# Ghost Introgression Benchmark

A local, reproducible comparison of **ArchIE** and **TRACE** for detecting ancestry
from an unsampled donor. The human-written class report is submitted separately;
this repository provides the implementation, final result tables, original figures,
read-only explorer, tests and technical reproduction records.

## Current results and presentation

The final campaign completed **80 independent test parents across eight histories**
and six validation parents, with 160 matched context runs. **All 56 tests passed**,
a fresh paired reproduction matched the original inputs and predictions, and the
portable explorer matched local summaries exactly.

The accuracy comparison is **ArchIE versus oracle TRACE using true simulated
genealogies**. TRACE has extra information; the results do not rank complete
sequence-analysis pipelines. ArchIE had no qualifying nonempty operating point at
the 5% validation-FDR target. The isolated SINGER crash repair passed its regression
and full sanitizer replay, but none of the 50/100/200-sample settings passed the
complete mixing screen. Inferred-ARG accuracy remains unclaimed.

- [Final result tables and figures](reports/full-local-v5/)
- [Processed explorer bundle](reports/full-local-v5/explorer-results/)
- [Technical experiment protocol](reports/full-local-plan.md)
- [Method adaptations and interpretation](reports/methods.md)
- [Current verification record](reports/full-local-v5/verification.json)
- [Native repair evidence](reports/full-local-v5/evidence/native/)

For class presentation, use the original `performance.png`, `matched_tracks.png`
and `cost_and_robustness.png` figures in the final result directory. Numerical
source tables and the explorer are retained for inspection. The canonical full
precision-recall curve table is
`reports/full-local-v5/explorer-results/summary/pr_curves.tsv`; its redundant
top-level copy is omitted from Git and may be regenerated locally by exports.

## Install and open the explorer

Requires Git, Conda and a C++17 compiler. From the repository root:

```bash
bash scripts/bootstrap.sh
conda activate "$PWD/.tools/environment"
export MPLCONFIGDIR="$PWD/.cache/matplotlib"
ghostbench view --output reports/full-local-v5/explorer-results
```

On the already prepared local checkout, use `.venv/bin/ghostbench` instead.
The explorer does not launch experiments or modify frozen thresholds. Preview
thresholds are visibly marked exploratory and excluded from research conclusions.
The bootstrap pins upstream versions; `RSCRIPT` can override R discovery, and
`SINGER_BINARY` refers to the official `singer_master` Python wrapper, not the C++
core. Optional empirical libraries are not needed for the simulation study.

## Minimum files needed to run experiments

For the main **ArchIE versus oracle TRACE** campaign, keep this practical bundle
with its directory structure intact. Keeping `src/ghostbench/` together avoids
breaking imports and the source files required by run fingerprints.

```text
ghost-introgression-benchmark/
├── pyproject.toml
├── environment.yml
├── requirements.lock.txt
├── src/ghostbench/
├── configs/
│   ├── full-local.yaml
│   ├── context-local.yaml
│   ├── anopheles-local.yaml
│   └── smoke.yaml
├── scripts/
│   ├── archie_glm.R
│   └── bootstrap.sh
├── vendor/ArchIE/data/
│   └── calc_stats_window_data.py
├── work/archie-anopheles/
│   ├── model.rds
│   └── training_summary.json
├── .tools/trace-f64/
│   ├── build.json
│   └── trace_utils_f64*.so
└── results/context-v4/
    └── budget.json
```

The four YAML files form an inheritance chain, so `full-local.yaml` alone is not
sufficient. The current `full_study` entry point requires the earlier budget
record even when starting its own output directory. The installation specifications
and bootstrap are needed to rebuild the environment; installed Python dependencies,
upstream `tracehmm`, and R must be available at execution time. The two model files
allow reuse of the independently trained ArchIE model; `training.tsv` is not needed
for prediction. Retraining requires the training implementation and compatible
configuration, and produces a new model and metadata.

The compiled TRACE extension is specific to the operating system, processor, and
Python version. Rebuild it on a different machine using the numerical audit stage
and pinned upstream TRACE source. A different binary hash requires a fresh
campaign and calibration rather than reuse of frozen results. Installation and
rebuild sources can be restored with `scripts/bootstrap.sh`; on a clean checkout,
run `ghostbench context-study --stage audit --output results/install-audit` after
activating the installed environment.

Raw DNA is generated locally by `msprime`; it is not downloaded from GitHub.
Generated VCFs, truth ARGs, models, environments and bulk results are ignored by
Git. The public repository includes source, configurations and compact processed
results. PDFs, notebooks, report figures, explorer bundles, and SINGER binaries
are not required for the main oracle campaign.

For the **separate SINGER repair and reconstruction investigation**, additionally
keep `scripts/run_repaired_singer.py`, `patches/singer-node-iterator.patch`,
`tests/singer_node_regression.cpp`, pinned upstream SINGER source, and the
`convert_to_tskit` converter. The script also requires the earlier failing local
input under `results/context-v4/pairs/pilot/null/0/short/` and the new campaign's
null/intermediate inputs. Its native code is built in an isolated directory.

To **resume** an existing campaign, retain its complete `results/full-local-v5/`
run records, manifests, artifacts, frozen thresholds and budget ledger as well.
The minimum bundle for generating outputs is not a substitute for those saved
resume artifacts. The processed explorer bundle cannot resume inference.

## Reproducibility and experiment reproduction

The recorded full-campaign source version is
[`9019118`](https://github.com/tyy-d/ghost-introgression-benchmark/commit/9019118bcb92b0fcc4ee1943e9eeea48f4b22885).
`requirements.lock.txt` records resolved Python package versions; the bootstrap
pins upstream source commits. Saved manifests and evidence record source/model
hashes, the numerical backend, seeds, software versions, frozen thresholds,
runtime and native recovery attempts. Use the matching source revision and local
artifacts when checking a historical run. Do not overwrite a working checkout's
changes to switch revisions; use a separate checkout when necessary.

### Inspect published results without rerunning inference

After installation, the distributed processed bundle can be opened directly:

```bash
export MPLCONFIGDIR="$PWD/.cache/matplotlib"
.venv/bin/ghostbench view --output reports/full-local-v5/explorer-results
```

This reproduces the results view from saved processed intervals. It does not
regenerate genomes, retrain ArchIE or reconstruct ARGs.

### Reproduce one paired experiment on the prepared local checkout

Run all commands from the repository root. The commands below use the existing
`.venv/`; after the clean Conda installation, substitute `python` and `ghostbench`
for `.venv/bin/python` and `.venv/bin/ghostbench`.

```bash
export MPLCONFIGDIR="$PWD/.cache/matplotlib"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

.venv/bin/python - <<'PY'
from pathlib import Path
from ghostbench.context_launch import reproduce_context, validate_frozen_execution

root = Path("results/full-local-v5")
model = Path("work/archie-anopheles/model.rds")
validate_frozen_execution(root, model)
reproduce_context(root, model, budget_seconds=43200)
PY
```

This uses the saved configuration and seeds for `recent/0`, with both input
contexts, and compares the reproduction with the original run. The first execution
creates an independent resimulation under `results/full-local-v5/reproduction/`;
subsequent executions can reuse matching completed reproduction artifacts. Input
VCFs, sample order, masks, truth intervals and method predictions must agree byte
for byte. Genealogy tables must agree after removing provenance timestamps.
The outcome is written to `results/full-local-v5/reproduction.json`. This command
requires original local artifacts and the fixed model; the public processed bundle
alone is insufficient. The reproduction is excluded from the test replicate count.

### Resume the full matrix and regenerate summaries

```bash
.venv/bin/python -m ghostbench.full_study
.venv/bin/python -m ghostbench.full_report
.venv/bin/python scripts/package_context.py \
  --root results/full-local-v5 \
  --destination reports/full-local-v5 \
  --expected-parents 80 --budget-seconds 43200
.venv/bin/python scripts/verify_context.py \
  --root results/full-local-v5 \
  --destination reports/full-local-v5 --budget-seconds 43200
```

The experiment runner reuses only matching completed runs; repeating the command
does not create new independent replicates. Packaging compares the portable and
original performance tables, average precision, context effects and PR curves
exactly. Verification runs the tests, checks frozen source/model compatibility,
and exercises all explorer views and visibly labeled threshold previews.

The full campaign uses validation seeds beginning at 12,000,000 and test seeds
beginning at 13,000,000. Test ancestry seeds are
`seed + 1000 * scenario_index + 2 * replicate_index`; mutation seeds add one.
Do not change seeds, sample counts, models or other scientific settings inside an
existing frozen campaign. A changed experiment requires a fresh output directory,
compatible training, and new independent calibration. The current full runner and
continuation scripts contain fixed paths, so those paths must be updated
consistently for a new campaign; there is not yet a single portable fresh-run flag.
Do not reset or invent historical budget records to bypass these dependencies.

`scripts/continue_full.py` performs the optional native investigation, reproduction,
reporting, packaging and verification on the prepared local checkout. It depends
on earlier local audit and replay inputs. A completed native investigation is
preserved rather than overwritten. Successful SINGER execution does not substitute
for the mixing screen: the recorded chains failed that screen, and inferred-ARG
accuracy remains unclaimed. Exact resumption on another machine is not promised
when binary, model or source fingerprints differ.

## Human-AI cooperation

The human team built the project's research structure: the scientific question,
comparison goals, conceptual workflow, experiment priorities, and interpretation
requirements. Human direction also established the simulation-only scope, local
resource constraints, and revisions to the evaluation and presentation. The team
reviews the scientific meaning of the results; a team member is investigating
ArchIE's failure to achieve the required calling threshold.

AI assistance translated that human-designed structure into executable code and
connected the existing scientific libraries and upstream tools:

- `stdpopsim`, `msprime` and `tskit` provide demographic models, simulations and
  genealogical data structures.
- Upstream ArchIE features and the R GLM provide the ArchIE implementation;
  upstream TRACE and SINGER provide ancestry detection and ARG reconstruction.
- Python adapters coordinate inputs, sample ordering, coordinate conversions,
  standardized predictions, provenance and bounded execution.
- Shared evaluation code, pytest and Ruff support validation; Matplotlib,
  Streamlit, Plotly and ReportLab support figures, exploration and reports.

AI assistance included implementation, compatibility fixes, diagnostic tooling,
verification, and drafting explanations under the team's direction. ArchIE, TRACE,
SINGER and the simulation libraries remain the work of their original authors;
this project integrates and evaluates them. Human review determines which AI-assisted
changes and interpretations are accepted and which conclusions enter the final
report. Automated tests and generated prose support that review rather than
replace scientific judgment.


## Evaluation and verification

Primary accuracy uses exact intersections over all callable bases, including mixed
ancestry, at native prediction resolution. Intervals are zero-based half-open;
VCF positions are one-based. Thresholds maximize validation recall subject to
estimated nonempty-call FDR <=5% and freeze before testing. Empty calls have
undefined precision/FDR; they do not establish error control. Pure-null error is
also reported as false-called kb/Mb. Ancestral-structure results are alternative-
history call rates, not ordinary null accuracy.

Uncertainty resamples independent parents, paired across methods and contexts.
The common 50-kb grid is secondary. Missing, failed and corrupted results remain
visible and never become zero-ancestry predictions. Illustrative context tracks
are selected by the largest integrated absolute score change without truth
filtering; they are extreme examples, not average effects.

```bash
PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 MPLCONFIGDIR=.cache/matplotlib .venv/bin/python \
  -m pytest -p no:debugging -p no:capture -q
.venv/bin/ruff check src tests scripts
```

## Archived development results

Earlier campaigns, generated reports, approval documents and development logs are
preserved at the immutable archive tag
[`archive/pre-presentation-cleanup`](https://github.com/tyy-d/ghost-introgression-benchmark/tree/archive/pre-presentation-cleanup).
They are excluded from the presentation branch to keep the final campaign clear.
The archive records the pre-cleanup state at commit `e09b03b`.

The numerical audit's small historical budget fallback is retained as
`reports/full-local-v5/evidence/historical-anopheles-budget.json`. Original local
`results/`, `work/`, `.tools/` and `vendor/` artifacts have not been removed; the
current runner's historical local replay/audit dependencies are documented above.
The Python implementation is retained to preserve source fingerprints and tests;
legacy commands may reference archived documents and are not the supported
presentation workflow. Generated written reports are not part of this submission.

## Sources

- [ArchIE study](https://doi.org/10.1126/sciadv.aax5097)
- [TRACE study](https://doi.org/10.1126/science.aef8874)
- [Anopheles population-genomic history](https://doi.org/10.1038/nature24995)
- [ArchIE source](https://github.com/sriramlab/ArchIE)
- [TRACE source](https://github.com/YulinZhang9806/trace)
- [SINGER source](https://github.com/popgenmethods/SINGER)
- [Pinned upstream commits](configs/upstream-lock.json)
