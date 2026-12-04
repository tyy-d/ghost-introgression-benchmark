# Setup and verification status

## December 2 paired context follow-up

The new independent context experiment completed six validation parents and forty
test parents (ten per null/recent/intermediate/older history), each supplying short
and long inputs scored on the same central 100 kb. The historical November 29
numerical results are unchanged. See [the current report](context-v4/research-report.md)
and its portable, read-only explorer data.

All ArchIE focal controls agree exactly. The isolated float64 TRACE implementation
passed twelve independent log-space reference cases; direct HMM enumeration checks
the reference itself. Focal coalescent summaries match exactly on both pilot
histories. Fresh resimulation of recent parent 0 reproduces both methods' inputs
and predictions exactly in both contexts (genealogy provenance timestamps excluded).

TRACE's paired context AP effect is positive in all positive histories, but its
long-context achieved test FDR is 9.5-11.7%, exceeding the 5% validation target.
ArchIE abstains because no qualifying nonempty point exists. The short TRACE
threshold is near machine precision and does not establish robust error control.

SINGER received one instrumented build and five production null-chain failures.
The instrumented replay identified a heap-use-after-free in Node::write_state.
The saved evidence includes the pinned source commit, source/binary hashes, flags,
commands and sanitizer report. No native repair or inferred performance is claimed.
This is a concrete blocker for this build/input, not proof all SINGER runs fail.

The six-hour cumulative ledger includes the 2,228.38-second historical carryover.
Final elapsed time and verification records are distributed in context-v4/evidence.
The older statuses below are retained as dated history.

## November 29 simulation-only study

The TA-approved simulation direction has been implemented. The primary oracle-genealogy
comparison completed all six calibration regions and forty test regions (ten per
condition), using actual ArchIE and TRACE. The new report, QC plots, exact metrics,
replicate-bootstrap intervals, PR curves, runtime tables and portable explorer
bundle are in [anopheles-local-v3](anopheles-local-v3/research-report.md). All 45
tests pass, and a repeated recent-ancestry region reproduced inputs and predictions
byte for byte. Portable and original aggregation agree exactly.

Neither method obtained a nonempty operating point at validation FDR <=5%. The
frozen endpoint therefore abstains; zero null calls are not evidence of controlled
FDR. Secondary average-precision summaries describe score ranking with paired
replicate uncertainty. The true-genealogy input is an explicit information advantage.

The optional SINGER pilot was manually stopped after 22 native starts and 21
recovery seeds without usable chains. Exact ancestral polarization 1.0 also
triggered an earlier native assertion; a supported 0.99 attempt remained unstable.
No inferred performance or reconstruction-loss estimate is claimed. All inference
processes were verified stopped. About 0.62 cumulative elapsed hours were charged,
including historical computation, failed preflights and retraining.

The source-level TRACE repair bounds numerically rounded EM transition estimates
to [1e-6, 1-1e-6], reflecting the upstream Cython float32 local arithmetic. Nonfinite
or materially invalid estimates still fail. A real failing genealogy is replayed
in the test suite. Both methods receive strict ancestral-oriented biallelic sites
and the same masks; oracle trees have migration/population labels removed before
TRACE feature extraction. Original failed/superseded results remain archived.

## November 1 development update

The November MVP now provides exact callable-base scoring, a read-only Streamlit
explorer, static scientific exports, an approval proposal, and a course-format
draft. All 35 tests pass; the earlier 15-test record below is historical.
The corrected deadlines are November 14 for written approval and a presentable
version, December 7 for our readiness target, and December 8 in the assignment.

A fresh actual-method diagnostic includes mixed-ancestry bases and exposes errors
hidden by the historical unambiguous-window scores. It remains a single-seed,
unfrozen-threshold functionality test, not evidence of calibrated accuracy. The
latest rerun required one recorded SINGER recovery attempt; native recovery can
change the posterior, and short-chain outputs are not treated as stable accuracy estimates.

The two-chain convergence pilot was manually interrupted after 1,405 elapsed
seconds. A sandbox-denied redundant cleanup signal caused its saved failure status;
a process-table audit confirmed no inference processes remained. The runner now
preserves interruption/timeout status and records cleanup errors separately.
Calibration, replicated research experiments, and empirical inference are pending.
The failed pilot is retained with its original source fingerprint. Before retrying,
archive `results/research-v2/pilot/` outside that path, then use the same study root
so its elapsed budget remains charged. Do not overwrite the old pilot record.

The final report draft is provisional. Its empirical gate remains unresolved,
including metadata retrieval HTTP 403, QC/relatedness, polarization, and parameters.

## Historical initial setup

The isolated project repository is published publicly at
[tyy-d/ghost-introgression-benchmark](https://github.com/tyy-d/ghost-introgression-benchmark).
The initial remote commit was verified against local HEAD; the final push includes
the tested pipeline and compact synthetic results.

## Completed

- Installed project-local Python dependencies and R, compiled native Apple Silicon
  SINGER, and installed upstream TRACE with its compiled extension.
- Trained ArchIE on 2,000 independent 50-kb windows: 39,401 eligible haplotype
  examples, including 707 positives. One-time training took approximately 82 s.
- Completed both actual methods on the same seed-42, 1-Mb simulated sequences:
  10 diploid target and 10 diploid reference samples, with the donor unsampled.
- Retained four SINGER posterior ARGs after discarding four initial samples,
  then ran upstream TRACE. This functional run is deliberately short and does
  not establish MCMC convergence. The verified run required no native retries.
- Ran the separately labeled true-ARG TRACE diagnostic and exported metrics,
  precision-recall curves, callable-weighted grids, timings, tool provenance,
  and a visually checked figure to [the saved report](smoke/report.md).
- All 15 tests pass without skips. Ruff and shell syntax checks pass.
- Both actual methods classified the 392 unambiguous grid cells correctly;
  eight mixed-ancestry cells were reported separately. There were only eight
  positive cells, so perfect single-seed scores are not general accuracy estimates.

## Remaining research work

The six-scenario replicated study and the mosquito empirical pilot have not been
run. The benchmark configuration preserves longer MCMC settings for university HPC.
The empirical pipeline requires documented QC/relatedness evidence, ancestral
allele orientation, species-specific parameters, and validation-frozen thresholds.
It rejects missing prerequisites and models trained at incompatible sample counts.
Empirical overlap is agreement, not an accuracy measurement.

## Environment notes

Early network approval attempts timed out, but subsequent installation and GitHub
publication succeeded. The earlier network-disabled GitHub attempt is retained in
`github-push-attempt.txt` as diagnostic history; it is not the current status.

The inherited Conda Python readline module crashes under this sandbox when pytest
loads interactive debugging/capture support. The complete passing test command was:

```bash
PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 MPLCONFIGDIR=.cache/matplotlib .venv/bin/python \
  -m pytest -p no:debugging -p no:capture -q
```

The verified local environment uses `.venv/` and `.tools/r/`. A clean installation
can instead use `scripts/bootstrap.sh` and the project-local Conda environment.
Python package versions are in `requirements.lock.txt`; R session details and
upstream source commits are saved with the reports/configuration. Bulk genomes,
ARGs, environments and models remain ignored.

## December 3 full local campaign

The expanded matrix completed 80 independent 1-Mb test parents (eight histories,
ten per history), each with two matched contexts, and six new validation parents.
The new validation baseline freezes thresholds across all stress histories.
The size-mismatch control explicitly doubles every demographic size epoch while
retaining baseline inference settings and the independently trained ArchIE model.
Historical result files are unchanged.

All 56 tests pass. Fresh simulation reproduces both methods' inputs and predictions
in both contexts. The 160 processed context runs (320 method/context rows) reproduce
local summaries and bootstrap intervals exactly; the full-data explorer passes
all three views, context switching and immutable threshold-preview checks.

An isolated SINGER iterator-lifetime patch passes the upstream-failing regression
and full 100-iteration sanitizer replay. All twelve production pilot chains finish
without retries across 50/100/200 retained/burn-in samples, thinning five. None of
the settings meets the complete split-Rhat/ESS screen. Inferred accuracy remains
unclaimed; successful native execution does not establish posterior convergence.
Patch, source/binary hashes, commands, statistics and compact diagnostic evidence
are included in full-local-v5. Raw genomes, ARGs and binaries remain ignored.

See [the full report](full-local-v5/research-report.md). The twelve-hour cumulative
ledger carries forward all 3,840.64 seconds of prior computation; its final total
is in full-local-v5/budget.json. No additional jobs are scheduled to fill unused time.
