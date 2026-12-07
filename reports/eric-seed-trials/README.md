# Eric seed trials

These runs extend the eight-history benchmark with 240 independent test regions, 30 per history. Each benchmark run used the same ArchIE model, six validation regions with seed base `21000000`, and identical frozen operating points. TRACE used the true genealogies. The short and long contexts score the same focal 100 kb within each parent region.

| Trial | Test seed base | Test regions |
| --- | ---: | ---: |
| EricTrial1 | 22000000 | 80 |
| EricTrial2 | 23000000 | 80 |
| EricTrial3 | 24000000 | 80 |

- [Replicate metrics](replicate_metrics.tsv) contains 960 method-by-context rows. Use `parent_region_id` to join paired observations across methods and contexts. `region_seed` is the starting simulation seed for each parent.
- [Pooled performance](performance.tsv) uses summed callable-base counts and 2,000 parent-region bootstrap draws per history, method, and context. Blank estimates are undefined or inapplicable. The ancestral-structure history is summarized by call rate.
- [Evidence](evidence/) records each run's resolved configuration, operating points, and completion status. Validation artifact paths are relative to each original run root. The raw runs are required to resolve those paths.

The export checked saved metric hashes against the run manifests, matched the short and long runs to their parent records, and verified the test seeds, model hash, and frozen thresholds. It used `ghostbench.analysis.bootstrap_summary` to aggregate the pooled counts. All three batches used source commit `dd09fb7`, with the test seed overrides recorded in their protocols. The 5% validation FDR target is distinct from the achieved test FDR in the performance table.
