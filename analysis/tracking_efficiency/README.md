# Run 28 tracking checks for charged V⁰ decays

The study counts accepted prompt truth mothers. Its purpose is to separate losses before the cluster contribution cut from losses caused by that cut. A missing association is evidence about the truth-to-track table. It does not on its own establish that no fitted track existed.

## Run from the server analysis directory

```bash
bash tracking_efficiency/run_tracking.sh all preliminary_20261215
```

The entry point uses the LFJet process-group supervisor. No Condor submission is needed. The single-input modes are MB, Jet5GeV, Jet8GeV, Jet12GeV and Jet20GeV. The scan mode runs them in order, with locks, immutable completed parts and input hashes. A pilot reads one Jet5 block outside the published sample directories. The combine mode rebuilds, verifies and plots all completed samples. The plot mode checks the published tables and draws the figures again. Use an independent snapshot for different reconstruction or diagnostic definitions.

The inputs are the frozen MC tables and C++ definitions under `out/MC/preliminary_20261215/eta11/` and the five sample directories under `/sphenix/u/xyu3/hftg01/LFJet/pp_sim_run28/`. Results go to `out/MC/preliminary_20261215/eta11/tracking_efficiency/diagnostics/`. No MC inputs or standard correction factors are overwritten.

Run the initial scan before combine. A clean rerun of all reuses verified sample outputs. Check the process exit status and the timestamp in complete_utc.txt before using files from a new plot run.

## Definition

* `match_events` supplies the leading R=0.4 truth jet before analysis cuts. Use the slices [0,7), [7,14), [14,21) and [21,32) GeV/c for MB, Jet5, Jet12 and Jet20. Jet8 is a separate check.
* `matched_v0` supplies the truth-jet reference, truth region, primary status and daughter momenta from the V2 selection. Reuse the frozen analysis headers. The reference jet and mother satisfy |η| < 1.1. Keep JC, PC+, PC−, the pooled PC, and the inclusive population without any jet requirement. The two thresholds overlap. The exclusive jet bin covers 5 < pT ≤ 10 GeV/c.
* A counts each accepted prompt mother with a complete recorded charged decay once. Both truth daughters have |η| < 1.1. There is no additional positive daughter pT threshold. Ξ and material backgrounds are excluded according to the frozen origin definition. Read `truth_v0.g4_decay_vertex_xyz` by sample, run, segment, event and mother ID. Radius is sqrt(x²+y²) in cm about the detector axis. It differs from transverse flight length from the collision vertex.
* Match the two G4 daughter IDs to `TrackTruthMatches` in that same event. For Λ and anti-Λ, first means p or anti-p, second means the corresponding pion. For K short, first is π+ and second is π−. Any explicit unmatched row is an empty list. An absent row is a separate error. The checks reject missing lookup rows.
* M requires distinct reco IDs and both cluster contribution weights strictly above 15. Keep the best achievable smaller weight over all allowed pairs. This is equivalent to testing whether any distinct pair passes. It avoids selecting the same track for both daughters. BC0, silicon hits, KFParticle and the mass range belong to the later selection step.
* The categories `none`, `first_only` and `second_only` use any association before the weight cut. `shared_only` means both lists have links but no distinct pair. `weak` means a distinct pair is possible yet none passes the specified threshold. These five categories plus M and `missing` sum to A. Per-daughter link fractions do not measure single-track efficiency after quality requirements.
* The raw total excludes Jet8. The weighted total sums counts times σ/N for each nominal sample using input exposure before stitching. The event weight is distinct from the per-track cluster count. Effective counts (Σw)²/Σw² are at mother level. Weighted Wilson intervals are approximate diagnostics and omit event and inter-bin correlations.

## Reading the results

* `pair_summary.csv` contains all counts, M/A, effective counts, link fractions, and loss shares. Bin 0 uses 0.5 < pT < 0.8 GeV/c. The frozen V2 mother bins exclude exact edges on both sides. Bin −1 integrates the eight V⁰ bins. `lambda_low_pt.csv` focuses on Λ in the JC with truth jet pT > 5 GeV/c and bin 0.
* `diagnostics.csv` gives per-sample raw counts, raw sums and weighted sums. For the threshold scan, low = high is the strict threshold. The pT, radius and weight histograms use [low,high) with a final overflow bin. For the weight profiles only mothers with at least one link for the indicated daughter enter that profile. Each mother contributes once at the maximum single-daughter weight. The pair still requires distinct IDs.
* `pt_radius.csv` and `kinematics.csv` show the charged pion pT and radius together. The latter groups radius into [0,4), [4,10) and ≥10 cm for comparisons. These are diagnostic bins only. A trend in either variable need not be causal.
* `plots/JC_pt5_inf/` has per-species fractions across all V⁰ bins and detailed bin-0 profiles. Other folders cover JC and the three PC choices at both thresholds, plus Inclusive. To plot another bin from analysis/ in a supervised ROOT process, call `tracking_efficiency/plot_tracking_diagnostics.C("OUTPUT","JC","pt5_inf",1)` with an absolute OUTPUT path.
* `verification.log` checks all individual samples, raw and weighted mixtures, both PC sides and all thresholds against the V2 reference. The scan also checks every accepted mother against its stored nominal pair flag and reproduces the input and retained event counts. `complete_utc.txt` is written after the standard plots pass their file checks.
