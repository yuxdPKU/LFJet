# Matched MB configurations, Run 28

## Scope

The two inputs are MB and MB_newtest in /sphenix/u/xyu3/hftg01/LFJet/pp_sim_run28. Both have physical sample MB, run 28 and generator pythia8_Detroit. The paired exposure is segment IDs 000000 through 009999 (1,000 input events each). The 20,000-segment historical comparison in ppg16_comparison_20261216 remains independent.

The outputs live in analysis/out/MC/run28_controls/MB_newtest_20261216. The code reads the production folders without modifying them. The entry point runs bounded foreground work under the existing process-group supervisor. It does not submit production or Condor jobs.

## Commands

Run from analysis/tracking_efficiency/ppg16_comparison/mb_paired. Only one instance should write a cache at a time.

- bash run_paired.sh status reports available markers and cached segments.
- bash run_paired.sh prepare validates and builds the old 10,000-segment control, then tests original flat ROOT files against the validated merged tree. This step has already run. On a fresh copy, run it once before any new-arm analysis.
- bash run_paired.sh selftest compares seven nonconsecutive old segments directly against the corresponding merged reference and checks for exactly zero gains and losses.
- bash run_paired.sh partial --jobs 2 --chunk 50 --limit 500 processes up to 500 additional complete segments and publishes a snapshot of the validated pairs only. With no new markers the command reports that fact and writes no estimate. Missing segments are never treated as failures. Since completion order can select atypical events, partial findings are diagnostic.
- bash run_paired.sh cache --jobs 2 --limit 1000 reads 1,000 new segments at most and retains validated blocks without publishing a summary. Repeat until the cache covers the available sample. Each block is keyed by its SHA-256 digest.
- bash run_paired.sh full --jobs 2 requires every ID 0–9999. It verifies the full exposure and all existing blocks before reading uncached input. The default wall-clock bound is 1,200 s. For shorter scans, set LFJET_MB_TIMEOUT and use incremental cache calls. Never use the full label for a subset.

A successful scan produces snapshots/partial_NNNNN_HASH or snapshots/full_10000. Preserve output logs and the completed file list alongside the counts. Interrupted runs may leave an exclusive .paired_active directory. Verify that its process group has stopped before removing only that empty lock directory. In a fresh location where no baseline exists, run prepare again.

## Input verification

The old manifests were checked one-by-one against the immutable merged index and the sizes and identities of all declared output files. The baseline uses the first 10,000 segments from those same validated ROOT trees for faster sequential reads. A separate comparison uses seven original flat segments (0, 1, 49, 189, 3333, 8499, 9999). The input and truth digests and all recorded tracking flags agreed exactly in that test. The original sample can subsequently use merge/segments.jsonl alone. For new production, only published manifests/NNNNNN.json are eligible until an ordered complete merge/segments.jsonl is available. When both exist, the two records must match.

Digest 6799e17e6529a4d11d9bc180263f53a74f3247fdfe9cd3c0f0eca0a60120c79e identifies the reference code. Digest 85520e1e6ab91838d58fcf1fcd46785eefdd5972c65769ebf536fe9e6251c7c0 identifies the new code. The analysis validates all four original DST paths exactly. Within each segment the C++ reader checks all 1,000 event IDs, truth primary vertex z and every truth R04 jet four-vector. It sorts mothers by (event, signed mother ID) and daughters by signed daughter ID. A second SHA-256 covers these fields plus mother PDG, parent and primary identities, Xi origin, true four-momentum, production z and both daughter ID, PDG and momentum triples. Any discrepancy aborts pairing. The strict test also checks the true classifications and PPG-16 and LFJet momentum bins. Linked tracks may differ. A daughter without an associated track has a distinct explicit empty record.

## Reading the tables

- baseline_10000/counts.csv is one independent old reference. For a partial comparison use the old arm of the partial snapshot. Its event population can differ from the baseline.
- counts.csv includes one row per arm, region, charge, vertex range and pT bin. Bin −1 integrates that region’s pT interval. The event windows are all, absz_lt10, absz_lt20, absz_10to20 and absz_ge20, in cm. They overlap. LambdaBoth and AllSpecies are sums over mothers, not unweighted means of species efficiencies.
- T counts true primary mothers with a complete recorded charged decay and the indicated mother fiducial selection. A additionally requires both true daughters within |η| < 1.1. M counts mothers in A for which two different reco IDs each pass match weight > 15. Pair drops the daughter acceptance cut. The three ratios are A/T, M/A and M/T. An empty ratio is undefined. M/T is the product of these first two stages only.
- anySi, MVTX, bothSi and bothSi_BC0 count mothers passing Pair with each track satisfying the respective cluster requirements, without applying truth daughter acceptance. A_bothSi and A_bothSi_BC0 also require A. The eventwise paired.csv reports old_only and new_only versus both and neither among the same accepted mothers. No reconstructed KFParticle or final selection efficiency follows from these counts.
- inclusive is the full MB sample before any jet requirement. JC_MBslice requires leading truth jet pT < 7 GeV/c, a valid LFJet reference axis from the frozen eta11 selection, and ΔR < 0.4 from that axis. JC_no_slice only removes the leading truth pT interval. inclusive_MBslice applies the MB interval but drops the cone requirement. These four use LFJet prompt selection and the eight open 0.5–5 GeV/c bins.
- PPG_Overleaf and PPG_Invenio use the two Table 3 pT binnings from 0.5 to 4 GeV/c, truth |y| < 1 and the G4-primary definition including primary K0 parents for K short. They impose no truth daughter cut in the numerator anySi or denominator T. The two prompt variants additionally use LFJet’s generator-parent Xi veto. See the parent comparison README.md for the data and reconstruction limitations. anySi/T is an association proxy. The production pair trees lack full reconstruction details needed to match the original KF, pT and vertex requirements. Never compare the Table 3 column directly to M/A.

All values are unweighted mother counts from the same segment IDs. Cross-section normalization cancels for this one MC sample. No Geant4 event generation or reprocessing is performed.

## Figures for each paired snapshot

The reducer creates the input for plot_mb.cc. The same temporary directory is used
for counts, graphics and the PPG-16 difference table. All must succeed before the
snapshot is published. The baseline folder contains original tracking only.
The inclusive plot shows the shared charged-daughter acceptance, then matched
pairs conditional on acceptance and matched pairs per generated mother. A missing
denominator leaves a gap. Horizontal bars span the bin. Statistical error bars are
binomial estimates, with no extra correction from the reference.

The Table 3 plot uses the 19 October 2026 Overleaf note and the PPG_Overleaf view,
including a primary neutral kaon parent for K short. Both reconstructed tracks need
a silicon hit and weight above 15. This numerator has no truth daughter eta cut.
Run 28 combines Lambda and anti-Lambda for the overlay. The lower row restricts the
Run 28 truth vertex to |z| below 20 cm. Reference points are unchanged. The final
column in ppg16_difference.csv gives Run 28 minus Table 3 in percentage points.
This is a diagnostic because vertex distributions, decay volumes, momentum cuts
and KF requirements differ.

To build the plotter in a new working area after setting up new.5, run
    c++ -O2 -std=c++17 $(root-config --cflags) plot_mb.cc $(root-config --libs) -o "$o/plot_mb"
where o points to the paired output directory. The installed binary already exists.
