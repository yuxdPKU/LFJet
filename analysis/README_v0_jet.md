# Kshort and Lambda in jets

Run the macros from `/sphenix/user/xyu3/LFJet/analysis`. The default input is
`run3pp/merged_root_calofitting`. Pass a full versioned merge path and its run list for production data.
The common header supplies the run list for the selected collision system.
The short names `merged_root_jetcalo` and `merged_root_calofitting` select run3pp.

CALOFITTING figures share `out/data/<tag>/<collision_system>/`. The default tag is the
Beijing date in YYYYMMDD format. Set `V0_JET_FIGURE_TAG` before opening
ROOT to give a preview or processing pass a stable name.

```sh
export V0_JET_FIGURE_TAG=preview_79510
```

| Source directory | Role | Default output |
| --- | --- | --- |
| `include/` | Shared run configuration, matching schema and selections, and mass-fit helpers. | |
| `QA/` | Independent Kshort, Lambda and jet QA. Jet and vertex QA share one entry point. | `QA/` |
| `matching/` | Join raw KFP and jet trees, then draw V0–jet geometry from their joined columns. | `matching/` |
| `fit/` | Fit broad mass spectra from the joined trees. | `fit/R04/` at the default radius |
| `ratio/` | Draw fitted yields and ratios using the ROOT fit summaries. | `ratio/R04/` at the default radius |

## Run 28 MC corrections

See [the offline workflow](mc/README.md) for input validation, sample normalization,
acceptance, track and candidate selection, feed-down, response and closure tests.
The generator and detector samples share the event selection and bin definitions
with the matched mass fits. MC has no GL1 requirement.

## Data primary vertex

Apply the strict cut `abs(primary_vertex_z) < 10` cm to finite KFParticle
candidate primary vertices in both charge samples. The common selection
in `include/v0_candidate_categories.h` is used by the V0 QA, inclusive fits,
and the jet and perpendicular cone analyses. Rebuild old QA histograms
before using them for inclusive fitting. The unchanged matching ntuples
retain all candidates and can be reused when this branch is available.
The standalone jet QA is independent of V0 candidates.

At R = 0.4 the reference jet must satisfy |eta| <= 0.7. The V0 selection
requires |eta| < 1.1. For Run 3 pp calofitting, `eta07_20261217` labels
the earlier production without an explicit vertex cut. The frozen Run 29
MC and the earlier data variant `eta07_z10` used an inclusive endpoint.
The data variant `eta07_pvlt10` excludes both endpoints.

## ROOT entry points

These are ROOT commands for one dataset. Use the same directory argument at
each step.

```cpp
.x QA/plot_ks.C("merged_root_calofitting")
.x QA/plot_lambda.C("merged_root_calofitting")
.x QA/plot_jet.C("merged_root_calofitting")

.x matching/build_v0_jet_ntuple.C("merged_root_calofitting")
.x matching/plot_v0_jet.C("both", true, nullptr, "merged_root_calofitting")

.x fit/fit_ks_mass.C("merged_root_calofitting")
.x fit/fit_lambda_mass.C("merged_root_calofitting")
.x ratio/plot_fit_yields.C("merged_root_calofitting")
```

The three QA macros read the raw inputs independently. Jet QA writes a
directory for each radius from `R02/` through `R08/` under `QA/jet/`, plus
one shared `vertex/` directory. For split QA work, pass a fresh private
work directory and a part number from 0 through 5 as the second argument.
Part -1 merges the six newly generated parts. Part -2 is the default direct scan.
The jet vertex validity plot shows the fractions of entries with
reco_has_zvtx equal to 0 or 1, using all events from trees with that flag.
The combined plot is normalized after the run or part counts are added.

## Matched ntuple

`matching/build_v0_jet_ntuple.C(input, matching_dir, run_list)` writes
the matched trees under hftg01 at `LFJet/<system>/match/<version>/v0_jet_matched_<run>.root`
when the input is `LFJet/<system>/merge/<version>`. Use the frozen `runs.txt`
from that merge. Figures and fits go to `out/data/<version>/<system>/`.
Legacy merged_root inputs use `match/<tag>/<input basename>/`. An explicit matching_dir overrides the default.
The four trees are `ks_os`, `ks_ls`, `lambda_os` and `lambda_ls`, with
one entry per finite-angle KFP candidate that has an eligible same-event jet
for at least one of the seven reconstructed radii.
Entries are paired only when both `runNumber == run_id` and
`eventNumber == event_id`. The source KFP branches retain their names.
The original jet branches follow them with a `jet_` prefix.

For each reconstructed anti-kT radius from 0.2 through 0.8, a jet is
eligible if the signed energy is finite and positive, calibrated pT is
finite and above 5 GeV, and eta and phi are finite. The event must pass
one of the scaled GL1 trigger bits 12, 15, 20, 21, 22, 23, 32, 33 or 34.
For each eligible pair the builder stores wrapped deltaPhi and deltaR.

- `nearest_jet_index_R04`, `nearest_jet_pt_R04`,
  `nearest_delta_eta_R04`, `nearest_delta_phi_R04` and
  `nearest_delta_r_R04` are scalars for the closest eligible jet.
  Index -1 and NaN coordinates denote the absence of an eligible pair for
  that radius. A candidate with no eligible pair at any radius is skipped.
- The corresponding `all_pairs_*` branches are vectors with one
  element per eligible jet. Indices refer to the original jet vectors.
- The same columns are present with radius suffixes `R02` through
  `R08`. The joined tree preserves the bunch-crossing, mass and silicon
  information so the downstream macros can select candidates from it.
  The join retains the KFP input mass range, including sidebands.

The builder writes a run file only after reading all five input files
and completing the join. It reuses a matching-schema-compatible result
when the source paths, sizes and modification times are unchanged.
Existing schema-1 files remain readable by the plot and fit macros. Run the
builder again to apply the any-radius requirement and write schema 2.
Runs with missing files are reported. An optional run-list file takes
whitespace-separated run numbers.

## Matching plots, fits and ratios

`plot_v0_jet.C` reads the matched opposite-sign trees and plots all seven
jet radii by default. Pass a specific fifth argument, such as `0.4`, to plot
only that radius. The default BC0 selection requires zero bunch crossing for
both daughter tracks and writes directly under `matching/plots/Rxx/`. Setting BC0 off writes
under the radius directory's `allBC/` subdirectory.
The narrow mass windows are `0.475 < m(K_S^0) < 0.512` and
`1.110 < m(Lambda) < 1.122` GeV. Only the silicon-matched sample is plotted. Each species directory contains
the PNG files, `summary.txt` and `matching.root`. The ROOT histograms retain the
`match` key for compatibility with existing readers. The last argument may override
the matching ntuple directory.

`fit_ks_mass.C` and `fit_lambda_mass.C` read the same matched files.
They select BC0. At the requested anti-kT radius the highest calibrated pT
eligible jet is the common reference for the three cones in each event.

- `in_jet` uses the cone centered on the reference jet, with deltaR < 0.4
  by default.
- `out_of_jet` pools PC+ and PC- into one mass fit. Both have radius 0.4
  and share the jet eta. Their phi centers are phi_jet +/- pi/2.

The event passes the same geometric cuts for both regions. The cone
edges must lie within the nominal |eta| <= 1.1 acceptance. Both PCs must
clear any other eligible jet by at least R_PC + R_jet. The reference
jet sets the jet pT group for all three cones.

The broad spectra keep the mass sidebands. RooFit fits the original OS
candidate masses in an unbinned `RooDataSet`, using extended likelihood
with one Gaussian signal and a quadratic Bernstein background. The
histograms for OS and LS are saved alongside the fit. The signal yield
and its fit uncertainty are the extended-likelihood signal parameter
and its error over the full mass fit range.
For this pass, use RooFit status 0 with a finite yield and uncertainty.
Display Pearson chi-squared per degree of freedom on the mass plots and
retain covariance quality in the log. Neither is used to reject a fit.
An empty spectrum or a failed minimization does not supply a ratio point.
Each configured V0 pT bin has a ROOT directory and fit status, including
empty and low-statistics bins. Fit PNGs are named by bin at the group level
and text results are stored in `fit_result_log/`. The group also has
`peak_parameters/` with the fitted Gaussian mean and width versus V0 pT.
For each species and radius, the integrated and V0-pT bin results share one file, `ks_fits.root` or
`lambda_fits.root`. The file contains both regions for the silicon-matched sample, and the Lambda fit keeps `Combined`, `Lambda` and
`LambdaBar` results. Each fit stores its spectrum, state and, when
available, residual, covariance and signal yield.

The fit macro arguments are
`(input, jet_radius, matching_dir, output_dir, pt_min, pt_max, min_entries,
cone_max, split_jet_pt, run_list)`. Candidate QA, mass fits, and ratios share
the V0 pT edges 0.5, 0.8, 1.1, 1.4, 1.8, 2.2, 3, 4, and 5 GeV/c.
The pT arguments select complete bins within this range. The integrated
fit uses all selected candidates. The minimum OS count is 100, and the jet pT scope is the inclusive
calibrated pT > 5 GeV group. Enable `split_jet_pt` to also write the
`pt5_10` and `pt10_inf` groups.

`plot_fit_yields.C` writes `in_jet`, `out_of_jet` and `in_jet_UEsub`
for the silicon-matched sample. The legacy value `all` selects the same sample. The subtraction is performed
on each fitted species yield in each V0 pT bin before forming
`(N_Lambda + N_LambdaBar)/(2*N_Kshort)` and `N_Lambda/N_LambdaBar`.

`N_UEsub = N_in - A_in/(2*A_PC) * N_(PC+ + PC-)`. The default area
factor is 0.5. The result includes signed subtracted yields and ratios
with positive denominators in PNG, ROOT and CSV files. A bin needs
usable fits in both regions to contribute a subtracted yield.
The input fits must share the run list, cone selection, area scale and
yield definition for subtraction. The calculation uses raw fitted yields
and propagates statistical errors assuming independent fits. It does not
include efficiency corrections or correlations between regions.
Archived fit files retain their original raw plots.

The PID and conversion utilities and the historical cone-cache validator
are in `old/`. The historical validator applies to the earlier nearest
cache format.

For example, the R=0.4 Kshort overview is in `matching/plots/R04/Kshort/nearest_overview.png`.
The raw ratio is in `ratio/R04/in_jet/lambda_over_2kshort.png`.
The `fit/inclusive/` subtree contains standalone V0 fits with no jet requirement.
The separate TG01 `match/<version>/` directory stores the joined events.
