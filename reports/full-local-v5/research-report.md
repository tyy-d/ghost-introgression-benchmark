# Full local ghost-introgression benchmark

## Design

This prospectively specified extension uses ten independent 1-Mb parents in each of eight histories. Six independent intermediate-age validation parents select recall-maximizing nonempty thresholds at estimated FDR <=5%. The existing independently trained ArchIE model is fixed. All test histories use the same frozen thresholds. Validation/test seeds start at 12/13 million and are disjoint from earlier campaigns. Both contexts score only the same central 100 kb; crops and haplotypes are not independent replicates.

The published stdpopsim 0.3.0 Anopheles Gabon backbone, mutation rate 3.5e-9 and recombination rate 1.3e-8 are retained. The unsampled-donor extension is hypothetical: donor/reference divergence 2,000,000/50,000 generations. Histories are null; 5% pulses at 500, 2,000, 8,000 generations; 1% at 2,000; ancestral migration; 5% admixture into the reference; and doubling every simulated population-size epoch while inference assumptions remain baseline. Neutrality, correct phasing and known ancestral states are simplifying assumptions.

TRACE receives true genealogies with population/migration labels removed, an explicit information advantage. These primary results do not rank complete sequence-analysis pipelines. The separately audited float64 backend is used uniformly. Historical studies are preserved; new calibration follows the explicit size-scaling implementation.

## Results and uncertainty

Integrity-checked usable method/context rows: 320; independent test parents: 80. Missing or failed results are never interpreted as no ancestry. See summary/run_status.tsv for all statuses. Intervals resample independent parents 2,000 times, paired across methods and contexts; fewer than five paired parents are descriptive only. Main endpoints are exact callable-base recall and achieved FDR; context AP differences are secondary.

| History | Method | Recall (long) | Achieved FDR (long) | Parents |
|---|---|---:|---:|---:|
| double_size | archie | 0.000 | undefined | 10 |
| double_size | trace_true_arg | 0.675 | 0.010 | 10 |
| intermediate | archie | 0.000 | undefined | 10 |
| intermediate | trace_true_arg | 0.900 | 0.057 | 10 |
| null | archie | undefined | undefined | 10 |
| null | trace_true_arg | undefined | 1.000 | 10 |
| older | archie | 0.000 | undefined | 10 |
| older | trace_true_arg | 0.826 | 0.066 | 10 |
| rare | archie | 0.000 | undefined | 10 |
| rare | trace_true_arg | 0.845 | 0.068 | 10 |
| recent | archie | 0.000 | undefined | 10 |
| recent | trace_true_arg | 0.220 | 0.063 | 10 |
| reference_admixed | archie | 0.000 | undefined | 10 |
| reference_admixed | trace_true_arg | 0.499 | 0.026 | 10 |
| structure | archie | undefined | undefined | 10 |
| structure | trace_true_arg | undefined | undefined | 10 |

### Null and alternative-history call rates

| History | Method | Called kb/Mb (long) |
|---|---|---:|
| null | archie | 0.000 |
| null | trace_true_arg | 0.700 |
| structure | archie | 0.000 |
| structure | trace_true_arg | 0.600 |

The 5% validation target is not a guarantee under new histories. No qualifying nonempty operating point means abstention, with precision/FDR undefined; it is not evidence of error control. The structure condition is interpreted only as an alternative-history call rate. Null false-called kb/Mb, structure call rates, confidence intervals and denominators are in performance.tsv.

![Frozen performance and PR ranking](performance.png)

![Matched focal tracks](matched_tracks.png)

The illustrated haplotype maximizes integrated absolute score change without truth filtering; it is an extreme, not typical, example. Colored bars use frozen thresholds; pale gray marks callable sequence, pink outlines false negatives, black outlines false positives. Coordinates are rebased to the central 100 kb.

![Runtime and context sensitivity](cost_and_robustness.png)

## Operating points

```json
{
  "short": {
    "archie": {
      "threshold": null,
      "status": "no qualifying operating point",
      "target_fdr": 0.05
    },
    "trace_true_arg": {
      "threshold": null,
      "status": "no qualifying operating point",
      "target_fdr": 0.05
    }
  },
  "long": {
    "archie": {
      "threshold": null,
      "status": "no qualifying operating point",
      "target_fdr": 0.05
    },
    "trace_true_arg": {
      "threshold": 0.9999906315090511,
      "status": "qualified",
      "target_fdr": 0.05,
      "validation_recall": 0.8391220924190618,
      "validation_fdr": 0.04807664659639195,
      "validation_called_bases": 347778.0
    }
  }
}
```

## Reproducibility and limitations

Run `python -m ghostbench.full_study` and `python -m ghostbench.full_report` from the installed environment. The twelve-hour cumulative ledger carries forward 3,840.636802 seconds of prior computation. Two workers each use one numerical thread. Raw genomes, ARGs and binaries remain ignored. Selection, inversions, local maps and sequencing uncertainty are omitted. Results are conditional on this model, not evidence that a new ghost lineage exists. Sources: stdpopsim AnoGam/GabonAg1000G_1A17 (https://doi.org/10.1038/nature24995), ArchIE (https://doi.org/10.1126/sciadv.aax5097), TRACE (https://doi.org/10.1126/science.aef8874).

## Inferred-genealogy feasibility

Status: unresolved. Isolated patched SINGER native replay and chain-screen results are recorded. No qualifying inferred accuracy established.

The pinned upstream node regression reproduces heap-use-after-free; the minimal iterator-lifetime patch passes that regression and the full failing-input sanitizer replay. This repairs one confirmed defect, not a proof that the native program is free of all defects. The default historical binary is untouched.

| Retained / burn-in | History | Statistic | Split R-hat | ESS | Screen |
|---|---|---|---:|---:|---|
| 50 | null | diversity_fit | 1.0872436306201785 | 16.039385922421168 | nonmixing |
| 50 | null | incompatibilities | 1.7350991038342514 | 3.276902258989657 | nonmixing |
| 50 | null | deep_coalescence_fraction_h0 | 1.32101144730455 | 5.591345186277214 | nonmixing |
| 50 | intermediate | diversity_fit | 1.3304174290870516 | 5.154779610572132 | nonmixing |
| 50 | intermediate | incompatibilities | 1.4917835245617859 | 3.8953802979034964 | nonmixing |
| 50 | intermediate | deep_coalescence_fraction_h0 | 1.7933210474680175 | 3.140387963661467 | nonmixing |
| 100 | null | diversity_fit | 1.7986581651434441 | 3.004360696031962 | nonmixing |
| 100 | null | incompatibilities | 1.3005217672670752 | 5.283075602763863 | nonmixing |
| 100 | null | deep_coalescence_fraction_h0 | 1.1608962096318785 | 8.721823160607316 | nonmixing |
| 100 | intermediate | diversity_fit | 1.2140069808998089 | 9.635178700860065 | nonmixing |
| 100 | intermediate | incompatibilities | 1.2174176961241778 | 10.285545722219457 | nonmixing |
| 100 | intermediate | deep_coalescence_fraction_h0 | 1.0305574552962136 | 23.175978275068736 | nonmixing |
| 200 | null | diversity_fit | 0.9977649053874927 | 71.10494051117557 | pass |
| 200 | null | incompatibilities | 1.1403855473914553 | 17.122980334231816 | nonmixing |
| 200 | null | deep_coalescence_fraction_h0 | 1.0365593920146112 | 44.322705215679406 | nonmixing |
| 200 | intermediate | diversity_fit | 1.0644223513690318 | 43.260446785185955 | nonmixing |
| 200 | intermediate | incompatibilities | 1.1794119265269831 | 9.40606589453426 | nonmixing |
| 200 | intermediate | deep_coalescence_fraction_h0 | 1.0346231356097448 | 39.798760118959734 | nonmixing |

Screening requires split R-hat <=1.05 and ESS >=50 with at least two informative summaries. Constant statistics do not establish mixing. These are scalar diversity/incompatibility/topology proxies, not proof of convergence of the complete ARG posterior or of ancestry calls. Unscreened chains are excluded from inferred-accuracy conclusions.
