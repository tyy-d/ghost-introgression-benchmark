# Does genomic context affect ghost-ancestry detection?

## Prospective follow-up design

This independent follow-up tests a hypothesis suggested by the earlier 100-kb experiment: TRACE may lack nonintrogressed background when a recent donor tract occupies most of a short region. The completed historical study and its unsuccessful 5%-FDR endpoint are preserved unchanged.

Each independent parent spans 1 Mb and follows the same published Anopheles Gabon history plus explicitly hypothetical donor/reference extension. Ten diploid target and ten diploid reference individuals are sampled; no donor is sampled. Rates remain mu=3.5e-9 and r=1.3e-8 per base per generation. The donor/reference splits remain 2,000,000/50,000 generations and positive pulses remain 5% at 500, 2,000 or 8,000 generations. Finite-sites mutations and the shared strict SNP filter are unchanged.

Both methods receive either the full parent or only its central 100 kb (450,000-550,000 bp). Only that identical center is evaluated in both contexts. Crop coordinates are translated to [0,100,000); leaf order, variants, genealogy, ancestry and masks are preserved. ArchIE focal predictions must match exactly, providing a negative control. TRACE receives true genealogies without migration/population labels in both contexts; it remains an oracle comparison.

Six fresh intermediate-age validation parents calibrate context-specific thresholds targeting nonempty base-level FDR<=5%. Thresholds freeze before new test parents are evaluated. ArchIE retains its independently trained model. Test seeds start at 9,000,000, validation at 8,000,000 and pilots at 7,000,000; all are disjoint from the previous study and training.

The prespecified primary follow-up effect is pooled average precision in long context minus short context. Its 95% intervals use 2,000 bootstrap draws of independent parent IDs, paired across contexts and methods (seed 20261202). Crops are not independent replicates. Both contexts have identical true ancestry and donor prevalence, so their effect is not a prevalence contrast. A separate extraction audit verifies that focal TRACE coalescent summaries match before HMM fitting; this rules out a crop-induced feature-binning discrepancy on the pilot histories.

## Independent numerical audit

An isolated extension changes only two upstream Cython local declarations from float32 to float64. The installed upstream package is untouched. The HMM/EM family is unchanged; the new backend uses an explicit open-probability boundary of 1e-12 rather than the historical 1e-6 repair. This is a distinct, fingerprinted numerical backend used uniformly in the new study.

All 12 independent log-space HMM reference cases passed, including extreme transitions. The maximum posterior discrepancy was 4.54e-13. The reference is additionally checked by direct enumeration of a small HMM in the test suite. Backend acceptance was based on numerical agreement, never ancestry accuracy.

On the two pilot histories, the largest focal score difference across precision/boundary comparisons was 7.43e-06. Separate float64-with-1e-6 comparisons distinguish precision from the boundary change. This limited pilot does not prove numerical insensitivity in every demographic history.

## Held-out paired results

| History | Method | Paired parents | AP long-short | 95% interval |
|---|---|---:|---:|---|
| intermediate | archie | 10 | 0.000 | [0.000, 0.000] |
| intermediate | trace_true_arg | 10 | 0.545 | [0.343, 0.732] |
| null | archie | 10 | undefined | [undefined, undefined] |
| null | trace_true_arg | 10 | undefined | [undefined, undefined] |
| older | archie | 10 | 0.000 | [0.000, 0.000] |
| older | trace_true_arg | 10 | 0.426 | [0.358, 0.498] |
| recent | archie | 10 | 0.000 | [0.000, 0.000] |
| recent | trace_true_arg | 10 | 0.379 | [0.273, 0.495] |

TRACE has a positive paired context effect with a 95% interval above zero in 3 of 3 introgression conditions. ArchIE differences are exactly zero, as required by the local-window negative control. These are paired effects on the same bases, not comparisons between different ancestry prevalences.

![Paired context effects](context_effects.png)

## Frozen operating points

| Context | Method | Validation status | Threshold |
|---|---|---|---:|
| short | archie | no qualifying operating point | none |
| short | trace_true_arg | qualified | 0.9999999999999992 |
| long | archie | no qualifying operating point | none |
| long | trace_true_arg | qualified | 0.9975339827347447 |

The short-context TRACE threshold may lie very close to one. Its full precision is recorded; it should not be interpreted as a robust guarantee of error control. Unattainable operating points abstain, and FDR/precision with no called bases are undefined.

| History | Context | Method | Test recall | Achieved test FDR |
|---|---|---|---:|---:|
| intermediate | long | archie | 0.000 | undefined |
| intermediate | long | trace_true_arg | 0.747 | 0.117 |
| intermediate | short | archie | 0.000 | undefined |
| intermediate | short | trace_true_arg | 0.021 | 0.136 |
| null | long | archie | undefined | undefined |
| null | long | trace_true_arg | undefined | 1.000 |
| null | short | archie | undefined | undefined |
| null | short | trace_true_arg | undefined | 1.000 |
| older | long | archie | 0.000 | undefined |
| older | long | trace_true_arg | 0.926 | 0.113 |
| older | short | archie | 0.000 | undefined |
| older | short | trace_true_arg | 0.071 | 0.081 |
| recent | long | archie | 0.000 | undefined |
| recent | long | trace_true_arg | 0.366 | 0.095 |
| recent | short | archie | 0.000 | undefined |
| recent | short | trace_true_arg | 0.002 | 0.333 |

The achieved test FDR is the result, not the validation target. Full precision, recall, null false-called kb/Mb, denominators and replicate-bootstrap intervals are in performance.tsv. Long-context TRACE achieves about 9.5-11.7% test FDR across positive histories, exceeding the 5% validation target. The improved ranking does not establish successful FDR control.

### Pure-null call rates

| Context | Method | False-called kb/Mb | 95% interval |
|---|---|---:|---|
| long | archie | 0.000 | [0.000, 0.000] |
| long | trace_true_arg | 4.600 | [3.399, 6.150] |
| short | archie | 0.000 | [0.000, 0.000] |
| short | trace_true_arg | 0.350 | [0.100, 0.700] |

Zero ArchIE null calls result from abstention at an unattainable operating point; they are not evidence of FDR control.

![Matched focal tracks](matched_tracks.png)

The illustrated haplotype maximizes integrated absolute posterior change across all callable focal bases, without filtering on true ancestry. Ties use scenario, parent ID and haplotype. It is an extreme example, not a claim of typical improvement. Thin lines are posterior scores; filled bars use their frozen context-specific thresholds. Pale gray marks callable bases; pink outlines mark false negatives and black outlines mark false positives.

## Cost and feasibility

![Cost and numerical sensitivity](cost_and_numerics.png)

The cumulative experiment ledger records 1.07 hours against six hours, including carried historical time. Paired parent jobs run at most two workers with one numerical thread each. Inference timings distinguish input context lengths; TRACE times exclude ARG reconstruction because this is an oracle study.

## Interpretation and limits

A positive paired context effect supports sensitivity to available genomic background under this model. It does not isolate emission initialization from every other HMM boundary effect, nor establish a general age preference. The numerical backend changed from the historical experiment, so comparisons with historical scores are contextual, not paired causal effects.

The histories remain neutral, correctly phased and ancestrally oriented. Selection, inversions, fine-scale maps, sequencing errors and empirical genotype uncertainty are omitted. These simulations are biologically motivated, not fitted evidence of a real unsampled species. True genealogies give TRACE extra information; complete sequence-analysis pipelines are not ranked.

## Sources and reproducibility

The source model is stdpopsim 0.3.0 AnoGam/GabonAg1000G_1A17 (Ag1000G: https://doi.org/10.1038/nature24995). Methods: https://doi.org/10.1126/sciadv.aax5097 and https://doi.org/10.1126/science.aef8874. See configs/context-local.yaml, the frozen protocol, numerical build hashes, manifests and context-pair control records. The earlier report remains under reports/anopheles-local-v3.

## Optional SINGER check

Status: unresolved. Production sampling stopped after five segmentation faults. A single bounded instrumented reproduction confirmed heap-use-after-free during Node::write_state. No convergence or inferred accuracy is claimed; native repair is deferred.
