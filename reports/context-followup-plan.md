# Paired genomic-context follow-up

This is a fresh, prospectively specified follow-up to the completed 100-kb study.
The earlier results and unsuccessful nonempty 5%-FDR target are preserved.

## Budget and hypothesis

The user's six-hour limit includes prior local computation, not six additional
hours. Carry forward 2,228.379699 seconds from the historical ledger. Charge new
numerical checks, pilots, failed attempts, scientific batches and final analysis.
No server, HPC, paid cloud, whole-genome data or empirical inference is required.
At most two worker jobs use one numerical-library thread each.

Hypothesis: TRACE's performance on a 100-kb focal region depends on the surrounding
genomic context available to its per-haplotype HMM. The primary follow-up effect
is pooled average precision with long input minus short input on identical focal
bases. Its paired bootstrap resamples independent parent regions; the two crops
are never treated as independent replicates.

## Frozen design

Simulate 1-Mb parents using the same Anopheles Gabon backbone and hypothetical
unsampled donor extension. Both methods receive either 1 Mb or the central 100 kb
(450,000-550,000 bp), while both are scored only on that identical center. ArchIE
uses 50-kb windows; TRACE uses 1-kb summaries and true genealogies with migration
and population labels stripped out. An oracle information advantage remains.

The existing ArchIE model is fixed. Six new intermediate-age validation parents
freeze context-specific nonempty FDR<=5% thresholds. Five test parents per null,
recent/intermediate/older condition are completed before expanding all conditions
to ten. No parent is rejected for low or absent realized donor ancestry.

Training seeds remain 1,000,000-based; new validation seeds are 8,000,000-based,
tests 9,000,000-based with condition offsets of 1,000 and replicate steps of two.
Numerical/runtime pilot parents use 7,000,000-based seeds. Mutation seeds use +1.
Role ranges are checked for overlap before execution.

## Numerical and coordinate controls

An isolated TRACE extension changes two float32 local declarations to double;
the installed upstream package is untouched. Its forward/backward probabilities
and likelihoods must agree with an independent log-space reference before science
runs. The reference is checked against direct enumeration of a small HMM.
The accepted backend uses a documented 1e-12 open-probability boundary, distinct
from the historical 1e-6 repair. Backend source/binary hashes are recorded.

Pilot comparisons separate precision from boundary size by including float64
with the old 1e-6 boundary. Backend acceptance does not use ancestry accuracy.
Crops preserve genotypes, coalescent relationships, sample order, migration truth
and masks. ArchIE focal predictions must be identical. A separate audit checks
that TRACE's focal summaries match before HMM fitting.

## Execution and delivery

Allocate at most 45 minutes to numerical/runtime setup, three cumulative hours
to the scientific matrix, 45 minutes to bounded SINGER diagnosis, 30 minutes to
analysis and the remaining roughly 23 minutes to contingency. The cumulative
six-hour ledger is the overriding limit. Stopping early is preferred once the
specified work is complete.

SINGER gets one sanitizer build and no more than five native failures per chain.
An instrumented reproduction is diagnostic only. No inferred accuracy is reported
without independent screened chains. A failed reconstruction does not invalidate
the completed oracle comparison.

Deliver paired context effects and intervals, matched focal tracks selected by
the largest integrated absolute score change without truth filtering, runtime
and numerical sensitivity, a read-only explorer, compact processed results and
a report. Numerical backend and context cannot be silently pooled. Frozen
calibration rejects changed source/model files, and incomplete pairs are excluded.
