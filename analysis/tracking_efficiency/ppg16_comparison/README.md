# PPG-16 comparison using original-production Run 28 minimum bias

## Inputs and outputs

The study uses only these merged ROOT inputs under /sphenix/u/xyu3/hftg01/LFJet/pp_sim_run28/MB/merge/final_20261215/:

- all_mctruth_28.root (truth_jet for event z and leading pT, truth_v0 for the mother and daughters)
- all_mc_track_match_28.root (TrackTruthMatches)

There are 20,000 segments and 20,000,000 events in the original production, all with the original streaming configuration. The companion LFJet reference check keeps 19,985,534 events in the MB truth-jet interval. The PPG-16 comparison requires no jet and uses the entire MB sample before the jet interval selection. The same σ/N applies to every event of this sample and cancels in the conditional ratios.

Run bash run_compare.sh once in a fresh directory configuration, then bash summarize.sh to verify the results against the completed production. The wrappers use the LFJet process supervisor. They do not submit jobs. The scan refuses an existing mb.csv. The current output directory is analysis/out/MC/run28_controls/ppg16_comparison_20261216.

- mb.csv contains all raw counts and efficiencies. Bin −1 sums the indicated pT interval. Empty ratios mean zero denominators.
- table3.csv beside the code contains the two versions of the reference values. table3_side_by_side.csv associates each reference bin with all Run 28 species and event-vertex windows.
- lfjet_validation.csv recovers the frozen MB sample’s inclusive T, Pair, A, M by dividing its weighted sums by 2,098.5 pb per event. All 24 rows × 4 counts agree. The separately written files scan.sha256 and checked.sha256 cover the input program and tables.

## Methods and interpretation

Both reference notes use the version label 0.1. The Overleaf text dated 19 October 2026 describes section 4.1 in lines 145–186 and has 16 Table 3 bins. The Invenio text dated 23 May 2026 has 7 coarser Table 3 bins and its definition is at lines 149–152. All comparisons below use the exact edges of their respective table, lower edge included and upper edge excluded. The LFJet check preserves its original open bin edges.

- section41_y1 and invenio_y1 select complete recorded charged decays, a G4-primary mother and |y_mother| < 1 without a truth daughter acceptance or pT cut. For K short a primary direct K0 or anti-K0 parent also qualifies. A generator-level Xi decay can leave a G4-primary Lambda. The prompt variants section41_prompt_y1 and invenio_prompt_y1 additionally use LFJet’s primary-origin test.
- source_truth_y05_z10 emulates only the checked-out Polyseed denominator window with 0.6 ≤ pT ≤ 3.99999 GeV/c, |y| ≤ 0.5 and |z_birth of mother| ≤ 10 cm. See config/binning.h:10–12 and ResonanceGeometricAcceptance.{h:180–191,cc:292–334}. The companion invenio_y05_z10 retains the coarse table edges over 0.5–4 GeV/c while using those narrower y and z windows.
- lfjet_mb uses the LFJet primary criterion, mother |η| < 1.1 and the 8 published bins between 0.5 and 5 GeV/c. lfjet_mb_slice additionally applies the MB leading truth jet pT < 7 GeV/c selection. Only these rows with the slice should be compared against the formal MB exposure.
- all, absz_lt10, absz_lt20 and absz_ge20 refer to the generated primary-vertex z in cm. The two central limits overlap.
- D counts the selected truth mothers. M counts mothers with two distinct associated reconstructed track IDs with a cluster weight strictly greater than 15 on each. The anySi numerator requires at least one MVTX or INTT cluster per track. MVTX requires at least one MVTX cluster on each, bothSi requires both detectors on each. These tests consider all associated pairs, counting each mother once. MVTX_sameBC also checks both crossings valid and equal. bothSi_BC0 requires crossing zero on both tracks. In this production the anySi and MVTX mother totals coincide in all reported bins. This observation is sample-dependent.
- A and M_in_A add the LFJet two-daughter truth |η| < 1.1 condition. M_in_A/A is the LFJet tracking metric. Only the columns over D use the comparison denominator with no daughter kinematic cut.
- LambdaBoth is the sum of particle and antiparticle counts before division. The checked-out Fun4All_HFG_GeometricAcceptance_Polyseed.C:93–139 produces both charge-specific and combined histograms. get_geomAccept_polyseed.sh:7 uses the combined histogram for the inclusive comparison. The printed Table 3 Λ⁰ heading by itself does not identify the specific input files. Its values are repeated as a reference for the three baryon rows, without presuming a separate anti-Λ measurement.

## Limitations

This is a truth-bin association study only. It cannot reproduce the PPG-16 published values exactly. The notes describe a dedicated decay sample with a separate vertex profile (σz = 16 cm in the Overleaf version), a different crossing angle, and a PYTHIA decay-volume restriction. The present G4 record includes only complete saved target decays. The original missing truth daughters cannot be recovered by rescanning.

The checked-out Polyseed code requires an MVTX hit on both tracks, equal crossings, allowed reconstructed charge assignments, a reconstructed PV and a constructible KF mother, reconstructed pT and rapidity windows, and reconstructed daughter pT ≥ 0.20 GeV/c. The October note mentions 0.25 GeV/c in the text and 0.20 GeV/c in the figure caption. TrackTruthMatches has no reconstructed track momenta, charges or covariances. No truth-pT substitution was made. The code fills reconstructed mother pT for every passing combination (ResonanceGeometricAcceptance.cc:346–477), whereas this test fills true mother pT once per mother, consistent with the written definition.

Section 4.2 uses track-acceptance maps derived from data and simulation in (pT,η,ϕ), followed by probabilistic two-track rejection and a species ratio. Those maps and the data-driven correction are not included here. Neither jet subtraction nor any update to the production factors is performed.
