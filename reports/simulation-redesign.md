# Simulation-only local study, approved direction November 29

The user confirmed that the TA approved a simulation-only direction. The study
uses published Anopheles parameters and population-size history; no real-data
inference, server hosting, paid compute or HPC is needed.

## Scientific design

The primary question is age-dependent recovery of ancestry from an unsampled
donor. ArchIE receives phased descendant sequences and a reference population;
TRACE receives true simulated genealogies in the primary comparison. This is an
oracle-genealogy experiment with unequal information, not a ranking of complete
sequence-analysis pipelines. SINGER+TRACE is a separately labeled, bounded
reconstruction and threshold-transfer check on the same sequences.

The biological backbone is stdpopsim 0.3.0 AnoGam/GabonAg1000G_1A17, inferred from
Ag1000G data (https://doi.org/10.1038/nature24995). Its 67 changes plus present epoch
are imported without smoothing. Target and reference independently copy that
history until their hypothetical 50,000-generation split. The unsampled donor
splits 2,000,000 generations ago. Donor and deeper ancestors use the trajectory's
final ancient size, 409,527.128. These extensions are assumptions, not a published
mosquito species tree or fitted interspecies model.

Use mu=3.5e-9/base/generation, preserving the original demographic scale, and
r=1.3e-8/base/generation, the chromosome-3L average. JC69 finite-sites mutations,
known ancestral orientation, phased biallelic SNPs, and shared callable masks are
used. Unsupported sites, including historical third alleles, are masked. There
are 10 diploid target and 10 reference individuals in each 100-kb region. All
remaining bases are accessible. Selection, inversions, phase/sequencing errors,
gene conversion and fine-scale recombination variation are omitted.

ArchIE is retrained on 2,000 independent 50-kb regions, 500 each of the null and
5% pulses at 500, 2,000 and 8,000 generations. Mixed training windows remain excluded
under the existing feature/classifier protocol, but all mixed callable bases are
included in evaluation. Six independent 100-kb intermediate-age regions calibrate
the nonempty FDR<=5% operating point. Thresholds freeze before testing. An
unattainable target produces abstention, not an empty-call FDR guarantee.

The core has five independent regions each for null/recent/intermediate/older;
expansion adds five per condition. No region is rejected for containing little or
no donor ancestry. Primary data, truth and seeds are shared across methods.
TRACE's genealogical cutoff is fixed at 1,000,000 generations. Results include
exact base counts, achieved FDR, PR curves, null false-called kb/Mb and paired
replicate-bootstrap intervals. Tract-length diagnostics label boundary-censored
tracts; short-region boundary effects remain a limitation.

Training seeds start at 1,000,000; validation at 2,000,000; tests at 3,000,000
with 1,000 offsets per condition and step two per replicate. Mutation seeds use
ancestry seed+1. Pilot simulation and chain seeds start at 4,000,000 and 5,000,000.

## Local execution

The cumulative twelve-hour ledger carries forward 1,405 seconds of earlier
computation and charges failed attempts and retraining. Two workers maximum,
one numerical-library thread each. The primary oracle study takes priority.

The inferred check has a separate two-hour allowance within the overall budget.
Two chains on the preassigned null/intermediate datasets try 50/50 then 100/100
retained/burn-in samples with thinning five. At least two informative diagnostics
must have split-Rhat<=1.05 and ESS>=50. A topology-only deep-coalescence fraction
replaces expensive per-posterior TRACE fitting as a mixing proxy. Constants do
not prove mixing. Unresolved screening is reported without inferred accuracy.
If screened, run the first three null/recent/older replicates and transfer the
oracle TRACE threshold. This does not claim independent inferred-FDR calibration.

## Milestones

November 29-30: validate model, retrain, execute initial paired comparisons.
December 1-4: finish bounded primary expansion and optional reconstruction check.
December 5-6: interpret, revise report and inspect figures. December 7: readiness
target, before the assignment's December 8 deadline.

## Evidence and limitations

Population-size, diversity, SFS and LD plots are plausibility checks; they cannot
validate an unknown donor history. The later direct A. coluzzii mutation estimate
(https://pmc.ncbi.nlm.nih.gov/articles/PMC8742016/) motivates uncertainty discussion
rather than mixing a new mutation rate into the unchanged inferred history.
No empirical discovery, extinct donor identity or empirical accuracy is claimed.
