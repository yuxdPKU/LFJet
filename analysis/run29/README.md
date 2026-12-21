# Run 29 pp offline corrections

This directory is self-contained. It builds separately from the Run 28 analysis and preserves the earlier Run 28 results. The shared analysis cuts were copied from the data analysis after restoring full containment. Compare include/jet_mass_spectra.h with the data copy before changing either one.

## Operating the workflow

Use sphnxuser06 in /sphenix/user/xyu3/LFJet/analysis/run29. Each command launches its own bounded process-group supervisor.

    ./run29.sh build
    ./run29.sh plan wave1_20000
    ./run29.sh plan full_40000
    ./run29.sh check wave1_20000

The plan command requests HTCondor dry runs. It reads the PHGenIntegral index and checks the binaries. It never queues jobs. After the merge supervisor verifies any one sample for a snapshot, advance that snapshot. Each invocation checks all samples independently.

    ./run29.sh advance wave1_20000
    ./run29.sh advance full_40000

Call advance periodically. Each match job reads 500 consecutive segments from five merged ROOT channels. Submit ten such jobs per group of 5,000 segments. Each sample can start once its own verified.json and indexed files pass validation. Per-group submission receipts and one shared lock protect both snapshots.

The first verified snapshot to claim a 5,000-segment group writes an entry in analysis/out/MC/run29/match_registry. Before reuse the other snapshot checks the exact segment manifest digest, production code and matching software. After each block is read back successfully by the producer, the driver creates a hard link in the other match directory and records the source in its completion marker. Wave 1 and the full set together thus require 80 unique nominal jobs. The shared files store unweighted truth, reconstruction and matching information. Each snapshot independently normalizes its own event exposure during the analysis.

The analysis stage waits for all four samples and every matched block in that snapshot. A final job applies those factors to the data after the eta07 publication marker and all six checksums pass. A frozen exposure, binary hashes, merge file sizes and modification times accompany each snapshot.

Check progress in analysis/out/MC/run29/<snapshot>/eta07/jobs and checks. Each receipt records the submit host and cluster range. A pending marker without a receipt denotes an uncertain submission. Inspect the indicated host and the scheduler history before reattempting. These safeguards prevent resubmission on the wrong host. After confirming no live jobs, an operator can move only the affected stage receipt or pending marker to the archive, then run advance again. The driver skips completed match blocks and resumes analysis from the last successful step. Run 29 stages use their own job attribute LFJetCampaign = LFJet-run29-offline.

## Samples and exposure

| Production | Number of segments per sample | Events per sample | Total events |
| --- | ---: | ---: | ---: |
| wave1_20000 | 5,000 | 5,000,000 | 20,000,000 |
| full_40000 | 10,000 | 10,000,000 | 40,000,000 |

The full sample includes wave 1. Never sum these two snapshots. The analysis checks the exact sorted segment IDs per sample and requires 1,000 input events in each. The nominal label in tables designates the combined sample for that snapshot. It does not imply physics approval.

The working slices use the largest pT of all stored R = 0.4 truth jets before analysis cuts. These are MB [0,10), Jet10GeV [10,14), Jet12GeV [14,21) and Jet20GeV [21,32) GeV/c. Treat the Jet10 turn-on as a diagnostic until its comparison with MB supports the boundary. The leading-jet study and uncut spectra are in analysis/out/MC/run29_leading/{wave1,full}.

For each source and arm, sum the per-segment luminosity over exactly the segments in that arm. The effective cross section is input events divided by that luminosity. A candidate is weighted by 1 / summed luminosity before combining samples. The files run29.tsv and tables/weights.csv report the normalizations. Even segments train corrections and odd segments test closure. The data factors use both arms. Weighted unlike-sign mass spectra include the combinatorial background. Each combined fit uses the per-bin sums of weights and squared weights.

## Selections and figures

* Use the highest-pT eligible jet with pT > 5 GeV/c before the containment test. Require |eta_jet| <= 0.7 for R = 0.4, with no fallback to a lower-pT jet. Reject overlapping perpendicular cones. The >5 and >10 GeV/c selections are nested.
* Require |eta_V0| < 1.1 independently on the truth and reco sides. Track acceptance also requires both truth daughters within |eta| < 1.1. The default adds no daughter pT cut.
* Use true mother pT from 0.5 to 5 GeV/c for both axis projections, with the same open pT-bin boundaries as the data. Signed mother eta has 11 bins of width 0.2. The common event weight is applied separately to each numerator and denominator.
* JC requires Delta R < 0.4. OutsideJC requires a valid reference and Delta R > 0.4. It includes PC+ and PC−, which are also tabulated individually. Do not add these PC counts to OutsideJC. Inclusive has no reference-jet requirement.
* T counts fiducial primary mothers with a recorded target decay. A also requires daughter acceptance. M requires a distinct pair of tracks with both truth weights > 15 within A. S requires at least one MVTX and one INTT hit on each matched track. S0 additionally requires both tracks at BC0. K requires an accepted truth pair with a correctly associated selected KFParticle candidate, including the silicon, BC0 and mass requirements. F keeps the selected matched candidates regardless of the truth daughters' acceptance. K and F use the true mother bin.
* The mass windows are 0.40 <= m(pi pi) < 0.60 GeV/c² and 1.09 <= m(p pi) < 1.14 GeV/c². The acceptance, tracking and selection product is K/T. The F/T comparison diagnoses acceptance migration. The actual bin correction uses T / (R_prompt + R_Xi) in the corresponding reco bin. Do not multiply it again by a separate acceptance, efficiency or unfolding factor.
* See tables/efficiency_axes.csv for raw counts, sum of weights, sum of squared weights and efficiencies per sample and fold. Axis plots in artwork/efficiency_axes show the combined sample. Each JC panel has a companion OutsideJC panel and each pT projection has a companion eta projection. The PC sides are shown separately. All plots use a one-standard-deviation Wilson approximation with effective entries. Ratios of two species show central values only. Bins without valid denominators remain blank.
* The program checks axis-integrated event counts and weights and compares the pT projection with the correction analysis for the shared regions. The matrix diagnostics are in artwork/migration_compare and artwork/conditional.
* Match trees stay on hftg01 in pp_sim_run29/<sample>/match/<snapshot>_eta07. Corrected data are under analysis/out/merged_all_20261208/run3pp/calofitting/corrected/R04/run29_<snapshot>_eta07. Require an independent closure check before using them as final physics results.

The host migration ledger is in analysis/out/MC/run29/match_registry/transfer_02_06/approved06.map. It records each original job ID, current job ID and unchanged command arguments. The per-snapshot job files and receipts reflect the current host.
