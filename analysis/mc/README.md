# Offline corrections for Run 28 p+p simulation

Run the commands in this guide from `/sphenix/user/xyu3/LFJet/analysis`. The entry point, `mc/workflow.sh`, loads the `new.5` environment used for this production. It uses the project’s process-group supervisor to enforce a timeout and clean up child processes. The workflow reads reconstructed files without modifying them. It does not submit Condor jobs or change `macro/`, `src/` or installed libraries.

## Merged inputs and compact match trees

First merge each channel for the campaign. Then write compact ROOT trees under each sample’s `match/` directory on hftg01. Run `bash mc/workflow.sh from-match out/run28_from_match` to calculate corrections from those trees. See the [matching guide and worked examples](../matching/README_MC.md). The `full`, `preview`, `prepare` and `merge` modes below retain the original segment-based workflow for comparison.

## Source files and entry points

Build the C++ and ROOT analysis with `make -C mc` and list commands with `mc/lfjet_mc --help`. The `new.5` environment on the server provides ROOT with RooFit, the Boost.JSON headers and OpenSSL libcrypto. Use `workflow.sh` for environment setup and orchestration. The Python supervisor handles time limits and process-group cleanup.

| Source | Purpose |
|---|---|
| `mc/manifest.cc`, `mc/manifest.h` | Check manifests, segment coverage, production version and file sizes. |
| `mc/run.cc`, `mc/campaign.h` | Validate inputs, read blocks and manage the cache and aggregation. |
| `mc/reader.cc`, `mc/analysis.h` | Read ROOT events and accumulate event-level counts. |
| `mc/summarize.cc` | Calculate weights, conditional efficiencies, feed-down, migration and matched-count closure. |
| `mc/export_root.C` | Convert `bins.csv` into ROOT histograms. |
| `plot/plot_mc.C` | Check sample stitching and efficiency distributions. |
| `closure/fit_mass.C` | Fit mass spectra and test closure on independent events. |
| `ratio/apply_mc.C` | Apply corrections to yields from the data `fit_summary`. |
| `mc/test.cc`, `mc/test_tables.cc` | Test segment ranges, physics selections, weighting and closure. |

You can also load the four `.C` macros separately in a supervised ROOT session. The paths below are relative to `analysis/`. Supply the branching fractions for the two charged decay channels when correcting data.

```cpp
.L mc/export_root.C
export_root("out/run28_mc/tables", "out/run28_mc/tables/corrections.root")
.L plot/plot_mc.C
plot_mc("out/run28_mc/tables", "out/run28_mc/tables/plots", "pt5_inf")
.L closure/fit_mass.C
fit_mass("out/run28_mc/tables/mass.csv", "out/run28_mc/tables/factors.csv", "out/run28_mc/tables/fit_closure.csv")
.L ratio/apply_mc.C
// apply_mc(ksFits, lambdaFits, factors, output, brKS, brLambda, "all")
```

## Run the analysis

```bash
bash mc/workflow.sh check
bash mc/workflow.sh preview out/run28_preview
bash mc/workflow.sh full out/run28_mc
```

- `check` builds the C++ tools and compares matching, boundary handling, migration, weights and closure against known results.
- `preview` includes only validated, completed segments. Use partial results for QA only. Jobs that finish early may favor low-multiplicity events. The workflow writes no new correction tables if no segment has finished.
- `full` requires all 60,000 segments across five samples, totaling 60,000,000 events. It prepares the manifest, scans and aggregates counts, exports ROOT histograms and runs mass-fit closure. The default timeout is 21,600 seconds per invocation. Set `LFJET_TIMEOUT` to a finite value to change it. Repeat the same command to resume after a timeout. Use batch resources for large scans.
- For parallel processing, run `bash mc/workflow.sh prepare out/run28_mc` once to write the expanded manifest. With the same manifest and executable, run each shard from `bash mc/workflow.sh shard out/run28_mc 0 20` through `bash mc/workflow.sh shard out/run28_mc 19 20`. Finish with `bash mc/workflow.sh merge out/run28_mc`. Allow one merge process per directory. A missing block stops the merge.
- Each cache block covers 50 segments of one sample. Each sample and segment pair must be unique. Cache keys include the binary, matching threshold, daughter acceptance parameters, paths, production version and stitching boundaries. Use a new work directory when file contents change. The merge reads only blocks in the current manifest, writes new results to `tables/` and retains previous tables in sibling `previous-*/` directories.
- To inspect the 100-event test directory, set up the environment and run `mc/lfjet_mc manifest --pilot DIRECTORY --out out/pilot.tsv` followed by `mc/lfjet_mc run --manifest out/pilot.tsv --work out/pilot` under the supervisor. This mode accepts only segment 0 of MB. Keep pilot and production manifests separate.

## Inputs and sample normalization

The reader checks `/sphenix/u/xyu3/hftg01/LFJet/pp_sim_run28/<sample>/` for `manifests/<segment:06d>.json` or the legacy `<segment:06d>/_SUCCESS.json`. Each segment may have only one completion marker. In the flat layout, column 4 of the manifest points to the sample directory. The reader resolves the exact segment file in each channel and skips `inReconstruction/`. Legacy paths with six-digit segment directories also work.

Only submitted ranges enter the scan. The reader checks Run 28, input DSTs, valid event counts, production versions and the ROOT file inventory with byte sizes. It skips unpublished and historical directories. The event key combines sample, run, segment and event. For a single segment, `truth_jet` supplies the complete event list. Missing reco jet rows or KFParticle candidates do not reduce the denominator. Empty or absent opposite-sign (OS) streams must agree with the manifest.

`run28.tsv` uses the cross sections and R = 0.4 stitching intervals from the sPHENIX jet substructure wiki table for **Run 28, 0 mrad, PYTHIA, single interaction**. MB covers segments 0–19,999 and each jet sample covers 0–9,999. Each segment contains 1,000 events. The planned event counts below are a cross-check of full production coverage.

| Sample | Cross section (pb) | Planned events | Weight at full exposure (pb/event) | Leading truth jet pₜ (GeV/c) |
|---|---:|---:|---:|---|
| MB | 4.1970e10 | 20,000,000 | 2098.5 | [0,7) |
| Jet5GeV | 1.3878e8 | 10,000,000 | 13.878 | [7,14) |
| Jet8GeV | 1.3013e7 | 10,000,000 | 1.3013 | Separate QA |
| Jet12GeV | 1.4903e6 | 10,000,000 | 0.14903 | [14,21) |
| Jet20GeV | 6.2623e4 | 10,000,000 | 0.0062623 | [21,32) |

Use `tables/plots/leading_truth_jet.png` from `plot/plot_mc.C` to check stitching boundaries. By default, `v0_corrections.png` shows acceptance, total candidate efficiency, Ξ fractions and corrections for the jet cone (JC) and perpendicular cones (PC). Select a specific jet group with `--jet-group`.

The actual event weight for each sample is `w = sigma_pb / N_input`. Count all input events used in the current analysis before stitching, vertex, jet or candidate cuts. For each sample, `sum w = sigma_pb` holds only before stitching. Using the actual input count accounts for unequal exposures, so do not divide MB by two again. Sum the weighted counts separately in each bin before forming ratios. The tables retain `sumw2` and `neff = sumw^2 / sumw2`. This calculation omits covariance among candidates in the same event.

Use the maximum pₜ in the complete `truth_jet_r04_pt` collection for stitching before selecting the reference jet. Assign zero to events without a jet. With no Jet30 sample, count values at or above 32 GeV/c separately as overflow. Scan and normalize Jet8 independently until it has an exclusive interval. When editing the TSV, keep nominal intervals contiguous and non-overlapping. The wiki gives provisional upper limits of 14, 24 and 59 GeV/c for uncalibrated reco jets in MB, Jet5 and Jet20. Count events above those limits using raw jets stored in `jettree`, but keep them in the analysis. Do not use the Jet10 or Jet15 caps for Jet8 or Jet12.

## Count definitions

- Use `eligible_jet`, `pc_reference_jet` and `jet_region` from `include/jet_mass_spectra.h`. Independently at truth and reco level, take the highest-pₜ eligible jet with positive energy and pₜ > 5 GeV/c. Use calibrated reco pₜ. Require ΔR < 0.4 for the JC and both PCs. Each PC has the jet η and an azimuthal offset of ±π/2. Require full cone containment within |η| ≤ 1.1. Veto the cone set if either PC center lies within 0.8 of another eligible jet. MC does not require a data GL1 trigger.
- Use the parent direction for the V⁰ and the same eight pₜ intervals and boundary conventions as in data. The jet groups `pt5_inf`, `pt5_10` and `pt10_inf` correspond to >5, (5,10] and >10 GeV/c. Do not add the inclusive threshold to its subgroups. `Inclusive/all` diagnoses reconstruction losses independently of the jet requirement.
- `truth_v0` requires a fully recorded π⁺π⁻, pπ⁻ or charge-conjugate decay with a common decay vertex. Accept a G4-primary K⁰ₛ or one whose direct parent is a primary K⁰ or anti-K⁰. Treat Λ and Λ̄ separately. The provisional signal definition requires a G4 primary with `xi_origin=1`, meaning no identified Ξ ancestor. Count charged and neutral Ξ sources separately, including generator decays and G4 chains traced to a primary Ξ. Keep other secondaries in `Other` and unresolved ancestry in `Unknown`. Other weak decays and material sources still need evaluation.
- `A/T` estimates the fraction with both truth daughters inside |η| < 1.1. There is no additional truth pₜ cut by default. `mc/lfjet_mc run --daughter-pt` affects the acceptance diagnostic only. This angular criterion does not measure the probability of crossing particular silicon layers.
- `tracking_efficiency/matching.h` starts from the two truth daughters and requires different reco IDs, each with `match_weight > 15`. This initial threshold follows PPG-16 and can be varied using `--min-weight`. ID 0 is valid. The association weight is independent of the cross-section weight. This step precedes mass and silicon cuts.
- `selection_efficiency/selection.h` includes BC0 and silicon requirements in selection. Each track needs a valid BC0, nMVTX ≥ 1 and nINTT ≥ 1. Apply the same OS selection and mass fit ranges as in data. Match both track IDs and signed daughter PDGs to one truth parent, rejecting incorrect mass hypotheses. Rank competing pairs by the sum of their association weights and break ties in input order. Each parent and each reco track can contribute at most once. Keep all candidates passing the data selection in the full OS mass spectrum.
- In each truth bin, `T → A → M → K` applies angular acceptance, two-track matching and final selection in sequence. The efficiencies are `acceptance = A/T`, `tracking = M/A` and `selection = K/M`. With nonzero denominators their product is `inside_efficiency = K/T`. Older tables defined selection as K/S. Keep those versions separate. Current tables and ROOT outputs omit standalone B, S, bc0 and silicon entries. In parallel, `Pair` and `F` skip the truth daughter acceptance cut. The total candidate efficiency `efficiency = F/T` includes recovered decays outside acceptance, counted by `F-K`. Use `Same/T` for the fraction retained in the same measurement bin. `R` counts primaries in a reco region and bin, including migration into that bin, so it generally differs from F.

## Corrections and closure

Calculate the correction separately for each species, jet interval, V⁰ bin and region (JC or pooled PC). Let X denote the sum of selected reco contributions from charged and neutral Ξ decays. For a fitted yield Y, the provisional correction is

```
f_Xi = X / (R + X)
C = (1 - f_Xi) T / R = T / (R + X)
Y_corrected = Y C / BR
Y_jet = Y_corrected(JC) - Y_corrected(PC) / 2
ratio = (Y_jet(Lambda) + Y_jet(LambdaBar)) / (2 Y_jet(Kshort))
```

The tables use `primary_bin_factor = T/R` and `primary_fraction = 1−f_Xi`. They store the fraction among target truth decays (`xi_truth_fraction`) separately from the reco fraction (`xi_fraction`). The bin-by-bin factor C accounts for net migration and depends on the MC prior. Use the response table to assess whether unfolding is necessary. A zero denominator or insufficient support gives NaN. The calculation does not subtract `Other` or `Unknown` contributions to the peak. Combine the two PC counts before computing the PC correction to match the pooled data fit. Use 1/2 only when both PCs and the JC are valid and have equal area. Divide by the branching fraction once. Omit that division in closure for the specified charged decay.

Use even segments for training and odd segments for validation. Normalize each split by its own N_input within each sample. First compare `C_train (R+X)_test` with `T_test`, then compare each species and the ratio after underlying-event subtraction. For a second check, fit the binned mass spectra of all selected OS candidates with a single Gaussian and a quadratic Bernstein background. Differences between fitted yields and matched counts can reveal mismatches, duplicates, reflections or other sources. Check fit status and effective statistics. The `ok` flag indicates a usable numerical result. Evaluate physical closure by checking consistency with unity.

| File under `tables/` | Purpose |
|---|---|
| `weights.csv`, `qa.csv` | Check exposure, leading jet spectra before stitching, overflow, matching and coverage in G4, HepMC and DecayFinder. |
| `geometric_acceptance.csv`, `tracking_efficiency.csv`, `selection_efficiency.csv` | Conditional efficiencies and their numerators and denominators. |
| `feed_down.csv`, `factors.csv` | Counts by origin, Ξ fractions and JC/PC factors for data. |
| `bins.csv`, `corrections.root` | Full counts and histograms. ROOT directories group results by sample, fold, species, jet interval and region. |
| `response.csv` | Exclusive truth-to-reco migrations by region, jet interval and V⁰ pₜ. `lost` means no eligible candidate, `out` means outside the cones and bin −1 means outside the V⁰ binning. |
| `mass.csv`, `closure.csv`, `fit_closure.csv` | Weighted OS spectra, matched-count closure and independent mass-fit closure. |
| `provenance.json` | Manifest, executable hash, thresholds and configuration. |

After validation, use `bash mc/workflow.sh apply out/run28_mc --br-ks "$BR_KS" --br-lambda "$BR_LAMBDA" --jet-group all` to read the existing data fits. Set the charged-channel branching fractions to the values approved for the analysis. The default fit directory is `out/merged_all_20261208/run3pp/calofitting/fit/R04`. Set `LFJET_FITS` to use another directory with identical cuts. The output is `corrected_data.csv`. Uncertainties currently include independent fit statistics only. They omit finite MC statistics, correlations across cones and systematic effects.

## Mass spectrum test

The K⁰ₛ test spectrum has 200 mass bins over 0.4–0.6 GeV/c². A Gaussian with mean 0.4976 and width 0.005 GeV/c² contributes an expected signal of 9,000. Add a linear background, round each bin to an integer and weight every count by 2. Before rounding, the weighted signal expectation is 18,000. The factor 2 applies only to this test. Production uses the cross-section weights above. On the server, ROOT 6.32.06 returned about 17,986 ± 242. The error comes from the weighted-fit covariance. This deterministic test checks the model, weighting, normalization and fit interface. Use independent production segments to evaluate yields and closure.

## Checks before physics use

1. Check truth retention in Run 28. Older G4Hits files may lack low-pₜ daughters. Rerunning tracking cannot restore them. Compare HepMC and G4 by event, embedding ID, barcode and signed PDG. Inspect `decay_pdgs` for DecayFinder. HepMC also includes other final states, so a simple count ratio cannot establish reconstruction efficiency.
2. Check unknown origins, duplicates, missing match rows, the high raw-jet tail, migration into each bin and effective statistics. Use `response.csv` to inspect migrations across jet bins and regions, particularly when the leading jet changes. Check JC, PC+ and PC− individually before the jet-cone yield after underlying-event subtraction.
3. The correction conditions on fully recorded target decays. Missing truth, other weak decays, material backgrounds, trigger and vertex inefficiencies, or substantial jet migration may require additional treatment. Use data results for studies only until these checks pass.

## Frozen Run 28 sample and data products

From `analysis/`, `bash mc/workflow.sh apply final_20261215` recalculates data corrections in a temporary directory and compares them with the published tables. It neither queues jobs nor replaces existing results. The data inputs are `R04` and `inclusive/BC0` under `out/merged_all_20261208/run3pp/calofitting/fit`. Corrected data are under `corrected/R04/final_20261215/` in that dataset.

The frozen `out/MC/final_20261215/eta11/` snapshot covers 60,000 segments, including 20,000 MB segments and 10,000 for each of four jet samples. Jet8 remains an independent check. Normalize the other four samples by their preselection exposures. Independent reconstruction checks in `out/MC/run28_controls/` never enter the nominal numerator or denominator.

This historical merge used the original production code. The analysis required |ηjet| < 1.1 and |η(V⁰)| < 1.1 and retained the perpendicular-cone overlap veto. Both truth daughters needed |η| < 1.1 to enter A. M required two distinct tracks, each with more than 15 contributing clusters. F included matched candidates whose truth daughters fell outside acceptance. Data used T/(R+X) in each bin without another F/T factor. Complete segment coverage does not guarantee fit closure. Empty spectra and bins with low effective statistics retain diagnostic flags.

## Run 28 completion markers

When a standalone segment JSON is missing, the raw reader looks up the corresponding record in the sample’s `merge/segments.jsonl`. The validated index starts at segment 0 and stores all fields of each original marker in contiguous segment order. The reader scans line offsets once per sample. A malformed individual marker causes an error. It cannot fall back to a historical entry. Keep the original 60,000-segment merge separate from tests with other configurations.
