# Research delivery plan, revised November 29, 2026

The current direction and protocol are in [simulation-redesign.md](simulation-redesign.md).
The TA approved a simulation-only project, according to the user. Empirical inference
and HPC are excluded. Final readiness remains December 7; the documented deadline is
December 8.

## Completed evidence

- Published Anopheles Gabon size history, with explicit hypothetical donor extension.
- Retrained ArchIE: 2,000 independent 50-kb regions and disjoint seeds.
- Six independent validation regions and frozen nonempty FDR-target selection.
- Ten independent test regions in each null/recent/intermediate/older condition.
- Actual ArchIE and TRACE with true genealogies throughout the primary matrix.
- Both methods had no qualifying nonempty 5%-FDR validation point; this remains the
  reported endpoint. Secondary PR curves and average precision summarize ranking.
- Exact callable-base scoring, paired replicate uncertainty, tract censoring,
  deterministic error selection, biological QC and runtime accounting.
- Portable read-only explorer with verified aggregation and a byte-identical
  independent reproduction of one paired region.

The optional inferred-genealogy pilot encountered repeated native restarts and was
manually stopped before usable independent chains. It is unresolved, not a completed
convergence or reconstruction experiment. The saved audit records this decision.

## Remaining submission work

Review the source-backed assumptions and interpretation with the student. The short
100-kb context plausibly affects TRACE's within-haplotype emission initialization;
this is discussed as a hypothesis rather than a general age-specific advantage.
Check course formatting and annotations, then polish introduction/results/discussion
and select the final figures by December 5-6. Perform the final reproducibility and
submission review on December 7. No instructor messages or automations are created.
