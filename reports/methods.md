# Method adaptations and interpretation

## ArchIE

Use upstream `N_ton`, `distance_vector`, and `min_dist_ref` from commit
`00820bc61beca8a958f04fb17291ff66e03b9e94`. Reimplement the same S* score/recurrence
with vectorized operations and consistent physical positions after both reference
and focal-site filtering. The published scripts remove genotype columns without
consistently removing their positions; the adapter fixes that alignment. Test the
recurrence against upstream on aligned inputs and against a known filtered example.

Use a dynamically sized feature vector (2n + 8 features for n target haplotypes),
instead of the original R script's hard-coded 209th label column. Fit the same
unpenalized binomial GLM with R `glm`, standardizing nonconstant columns for numerical
conditioning. Drop constant features and replace undefined skew/kurtosis with zero.
The R adapter uses base R, removing the incidental `data.table` dependency from the
original training script. Do not substitute human-trained model weights.

Training labels come from exact simulated migration intervals, not an interpolation
between SNP labels. Use >70% donor ancestry as positive and <30% as negative;
exclude mixed windows from fitting. Balance windows across introgression versus
no-introgression scenarios, not positive versus negative haplotype labels.

These are documented adaptations of ArchIE, not an unmodified reproduction of
every implementation detail. The full empirical pipeline additionally needs
ancestral-state orientation for allele-frequency and private-derived-allele features.

## TRACE and SINGER

Use upstream TRACE commit `70cab6c6687900826eb0b2ded69c39554b1b4146` and SINGER
commit `eb8e39b1a15be4a9a4df4fdaab61847bf73515d7`. Extract genealogical statistics
on a 1-kb grid for each retained posterior ARG and average them before fitting the
upstream TRACE HMM. State 1 is archaic, following upstream output utilities.

The completed full campaign supplies true simulated genealogies to TRACE, with
population and migration labels removed. This is an oracle information advantage,
not a comparison of full sequence-analysis pipelines. Each independent parent
provides short and long input contexts; both are scored on the identical central
100 kb. ArchIE focal predictions must agree exactly across those contexts.

The isolated float64 TRACE extension changes two Cython local declarations to
double precision and uses an explicit 1e-12 transition boundary. Its numerical
reference audit, source/binary hashes and limited sensitivity checks are retained
in the current evidence directory. Historical numerical backends are not pooled.

The separate reconstruction investigation applies the explicit SINGER iterator-
lifetime patch, tests it against the upstream-failing regression, and replays the
failing input under sanitizers. Twelve production chains finished without retries,
but no 50/100/200 retained/burn-in setting (thinning five) passed the complete
split-Rhat <=1.05 and ESS >=50 screen. Scalar diagnostics are only screening
proxies; constant statistics do not establish mixing. Inferred accuracy and
reconstruction-loss estimates remain unclaimed. Oracle TRACE timing excludes
ARG reconstruction; reused ArchIE training is accounted for separately.

## Evaluation

Primary scoring uses exact intersections between called and true donor ancestry
over all callable bases, including mixed-ancestry regions, at native prediction
resolution. TP, FP, FN and TN are base counts. Coordinates are zero-based half-open;
VCF positions are one-based. Common 50-kb window scores are secondary diagnostics.

Six independent baseline validation parents select context-specific thresholds
that maximize recall subject to estimated nonempty-call FDR <=5%, with stricter
thresholds preferred on ties. The fixed ArchIE model is not retrained on test
histories. Thresholds freeze before all stress tests. No qualifying nonempty
operating point means abstention; precision and FDR are undefined for empty calls.
Achieved test FDR is reported separately from the validation target.

Confidence intervals use 2,000 bootstrap draws of independent parent regions,
paired across methods and contexts. Crops, haplotypes and bases are not independent
replicates. The pure null is also summarized by false-called kb/Mb. The ancestral-
structure scenario contains migration and is interpreted as an alternative-history
call rate rather than ordinary false-positive accuracy.

Illustrative context tracks maximize integrated absolute score change without
filtering on truth; they are extreme examples, not typical effects. Missing,
failed or corrupted outputs never become zero-ancestry predictions. Run manifests,
frozen thresholds, sample/mask controls and numerical hashes support verification.
