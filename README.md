# LFJet

> **Development and review**
> We use OpenAI Codex and GPT models to develop the code in this repository. Every step undergoes human review.

**LFJet (Light Flavor in Jets)** measures the baryon-to-meson yield ratio `(Λ + Λ̄) / (2 K⁰ₛ)` as a function of V⁰ transverse momentum in sPHENIX jets. The analysis reconstructs jets and charged V⁰ decays with Fun4All, matches them within each event, fits invariant-mass spectra, and studies reconstruction efficiency, Ξ feed-down and closure on independent samples.

The main dataset is Run 3 p+p at √s = 200 GeV. The repository also includes data processing for Run 3 O+O and simulation workflows for MDC2 Runs 28 and 29. This guide describes the configuration as of **December 21, 2026**.

[Status](#status) · [Repository layout](#layout) · [Build and test](#build) · [Data](#data) · [MC production](#production) · [Corrections](#corrections) · [Next steps](#plan)

<a id="status"></a>
## Analysis status

| Area | Completed work | Limitations |
|---|---|---|
| Run 3 p+p data | Studied invariant-mass spectra and raw yield ratios in jets using Track, Seed and CaloFitting inputs from 50 runs. | Keep outputs from different tracking releases, vertex cuts and jet acceptances separate. |
| Run 28 MC | Processed 20 million minimum-bias (MB) events and 10 million events per jet sample across four samples. | Jet8 serves as a cross-check. The original production and the later streaming tests use different settings. |
| Run 29 MC | Completed a first round of merging, matching, efficiency studies, migration checks and closure with 10 million events each from MB, Jet10, Jet12 and Jet20. | The December 17 offline results belong to an earlier production. The current LFJet vertex selection has a different production identifier. |
| Efficiency and purity | Studied track pairs, silicon matching, decay radii, final selection, comparisons with PPG-16 and candidate purity. | A few high-weight events dominate some low-jet-pₜ bins. Closure remains unresolved in some bins. |
| Tracking embedding | Identified Run 79516 as a reference and defined a first test using real jet events. | End-to-end validation is pending. This repository does not yet include a runnable embedding workflow. |

**Check the production identifier before combining files.** The current Run 29 [production metadata](MC/pp_sim_run29_condor/code.json) and [merge program](MC/pp_sim_run29_condor/merge/run29_merge.cc) use a digest beginning with `c3557b18`. The historical [z10 controller](analysis/run29_z10/control.py) and [reader](analysis/run29_z10/mc/manifest.h) expect `53c5eec1`. Both use the snapshot name `full_40000`. Compare the full digests, input lists and vertex definitions. Keep the integrity checks enabled.

At the December 21 inventory check, each current Run 29 sample had 10,000 segment markers in `manifests`. Its active `merge` and `match` directories were empty. Verify receipts, segment contents and merged outputs before treating these samples as ready for analysis.

<a id="layout"></a>
## Repository layout

This overview covers tracked source directories and the main entry points. DSTs, job manifests, ROOT products, figures, logs, caches and binaries live outside version control.

```text
LFJet/
├── src/                         Fun4All modules and Autotools build files
├── macro/                       Data and MC macros, candidate cuts, data workers
├── MC/
│   ├── pp_sim_run28_condor/     Run 28 submission, reconstruction and manifest tools
│   └── pp_sim_run29_condor/     Run 29 input preparation, batch control and merging
│       ├── macro/               Frozen production macros
│       └── merge/               Per-channel merging and segment indexing
├── analysis/
│   ├── include/                 Data inputs, event matching, cuts and fit helpers
│   ├── QA/                      Jet, vertex and V⁰ quality checks
│   ├── matching/                Same-event matching and MC match trees
│   ├── fit/                     K⁰ₛ, Λ and inclusive mass fits
│   ├── ratio/                   Fitted yields, corrections and yield ratios
│   ├── plot/                    V⁰–jet and MC plots
│   ├── mc/                      Run 28 offline CLI, tests and workflow
│   ├── mc_run29_leading/        Run 29 exposure, leading jets and sample overlap
│   ├── run29/                   Earlier standalone Run 29 analysis
│   ├── run29_z10/               Standalone Run 29 analysis with vertex z cuts
│   ├── geometric_acceptance/    Daughter acceptance
│   ├── tracking_efficiency/     Track links, silicon, vertex and decay studies
│   ├── selection_efficiency/    Mass windows, hypotheses and deduplication
│   ├── feed_down/               Primary, Ξ and other production sources
│   ├── closure/                 Mass fits and tests on independent samples
│   └── purity/                  Reco candidate matching and mass decomposition
├── generate_dst_lists.py        Align Track and Seed lists by calorimeter segment
├── getFiles*.sh                 Legacy list utilities with release-specific paths
├── submitCondorJobs*.sh         Data submission scripts
└── myCondor*.job                Data, Seed, Run 28 and Run 29 job descriptions
```

Both `analysis/run29/` and `analysis/run29_z10/` have their own C++ sources and selection headers. Changes to `analysis/include/` do not propagate automatically. Record the directory you built and the Git commit when comparing results.

<a id="build"></a>
## Build and test

The examples use Bash on SDCC. Install or load the sPHENIX software stack, ROOT with RooFit, a C++17 compiler, Autotools, Libtool, Boost.JSON, OpenSSL libcrypto and Python 3. Production also requires HTCondor, access to the input storage and the conditions database (CDB).

```bash
cd /sphenix/user/xyu3/LFJet
export LFJET_ROOT="$PWD"
export LFJET_GUARD="$LFJET_ROOT/MC/pp_sim_run29_condor/run_guarded.py"
export MYINSTALL="/sphenix/u/$(id -un)/install"
source /opt/sphenix/core/bin/sphenix_setup.sh -n new
git rev-parse HEAD
root-config --version
```

The following commands install the libraries under `MYINSTALL`. Use a separate prefix for development during an active production and update the paths in your workers accordingly. Replacing libraries that a frozen campaign uses will invalidate its checksums.

```bash
mkdir -p "$LFJET_ROOT/src/build" "$MYINSTALL"
(
  cd "$LFJET_ROOT/src/build" || exit 1
  python3 "$LFJET_GUARD" --timeout 1800 -- bash -ec '
    sh ../autogen.sh --prefix="$MYINSTALL"
    make -j2
    make install
  '
)
source /opt/sphenix/core/bin/setup_local.sh "$MYINSTALL"
```

The [build configuration](src/Makefile.am) installs public headers under `include/lfjet/` and builds three shared libraries.

| Library | Responsibilities |
|---|---|
| `libLFJetVertexSelection.so` | Vertex selection, SVTX and MBD information, global vertex reconstruction |
| `libLFJetReco.so` | Calorimeter jets, jet energy scale studies and reconstructed trees |
| `libLFJetMCWriters.so` | MC event keys, truth jets, V⁰ decays and daughter-to-track associations |

### Checks that do not submit jobs

Run these commands from the repository root. The first two display command-line options. The others compile offline programs and run their tests. The offline scripts load `new.5` and a fixed local installation. Check those paths first and build in a separate working copy if the current binaries belong to a frozen production.

```bash
python3 -B generate_dst_lists.py --help
python3 -B MC/pp_sim_run29_condor/submit_run29.py --help
bash analysis/mc/workflow.sh check
bash analysis/run29_z10/run29.sh build
```

For a quick test of selections, associations, feed-down and binning without production ROOT files, run the following in a development copy.

```bash
source /opt/sphenix/core/bin/sphenix_setup.sh -n new.5
for d in analysis/mc analysis/run29_z10/mc; do
  python3 "$LFJET_GUARD" --timeout 600 -- bash -ec '
    cd "$1"
    make -s -j2 test_scan
    ./test_scan
  ' lfjet-test "$d" || break
done
```

<a id="data"></a>
## Data reconstruction and analysis

### 1. Prepare Track and Seed inputs

The [list generator](generate_dst_lists.py) defaults to `ana585_2026p006_v001` tracking and `pro001_pcdb001_v001` CaloFitting in Run 3 p+p. It pairs tracks and seeds by run and tracking segment, then groups them by calorimeter segment. The second command checks existing lists without rewriting them.

```bash
mkdir -p "$LFJET_ROOT/analysis/out"
LIST_BASE="$LFJET_ROOT/analysis/out/input_lists_ana585"
python3 -B generate_dst_lists.py --output "$LIST_BASE" --timeout 300
python3 -B generate_dst_lists.py --output "$LIST_BASE" --check --timeout 300
```

The generator writes `track_list/` and `seed_list/`. The data submission script expects `track_list_<dataset>/` and `seed_list_<dataset>/`. The seed-only entry point uses `seed_list_run3pp_ana591/`. Point the appropriate script at the verified lists and check the filename patterns. Verify event IDs even when the run numbers match.

### 2. Run Fun4All

| Input | ROOT macro | HTCondor worker |
|---|---|---|
| Reconstructed tracks and seeds | [Fun4All_LF_jet.C](macro/Fun4All_LF_jet.C) | [runHFreco.sh](macro/runHFreco.sh) |
| Seeds | [Fun4All_LF_jet_seed.C](macro/Fun4All_LF_jet_seed.C) | [runHFreco_seed.sh](macro/runHFreco_seed.sh) |

Both paths use [KFParticle_selections.C](macro/KFParticle_selections.C). For a local test, load `new` and the matching `MYINSTALL` as in the build section. This example processes ten events with CaloFitting and no initial skip. Check the example run, input lists, jet energy scale file and output path first.

```bash
(
  cd "$LFJET_ROOT/macro" || exit 1
  pair=79516/run3pp-00079516-calo-00000.list
  trk="$LIST_BASE/track_list/$pair"
  seed="$LIST_BASE/seed_list/$pair"
  test -s "$trk" && test -s "$seed" || exit 1
  dest=$(mktemp -d "$LFJET_ROOT/analysis/out/reco_79516.XXXXXX") || exit 1
  python3 "$LFJET_GUARD" --timeout 1800 -- root.exe -l -b -q \
    "Fun4All_LF_jet.C(10,\"$trk\",\"$seed\",\"$dest/\",false,true,0)"
)
```

The batch workers require `_CONDOR_SCRATCH_DIR`. Check `Initialdir`, `OutDir` and the calorimeter options in [myCondor.job](myCondor.job) and [myCondor_seed.job](myCondor_seed.job). Verify that `workarea/LFJet` resolves to the intended checkout.

**The next commands submit real jobs. Choose one.** The standard script defaults to run3oo, so specify run3pp explicitly for p+p data.

```bash
python3 "$LFJET_GUARD" --timeout 900 -- bash submitCondorJobs.sh run3pp
python3 "$LFJET_GUARD" --timeout 900 -- bash submitCondorJobs_seed.sh run3pp 79516
```

### 3. Match events, fit masses and plot ratios

Start from merged data files with intact event identifiers. Data matching uses the run and event numbers. For MC, also check the sample and segment because event numbers can repeat across segments.

```bash
cd "$LFJET_ROOT/analysis"
export V0_JET_FIGURE_TAG="review_$(date +%Y%m%d_%H%M%S)"
python3 "$LFJET_GUARD" --timeout 21600 -- root -l -b <<'ROOT'
.x matching/build_v0_jet_ntuple.C("merged_root_calofitting")
.x matching/plot_v0_jet.C("both", true, nullptr, "merged_root_calofitting")
.x fit/fit_ks_mass.C("merged_root_calofitting")
.x fit/fit_lambda_mass.C("merged_root_calofitting")
.x ratio/plot_fit_yields.C("merged_root_calofitting")
.q
ROOT
cd "$LFJET_ROOT"
```

The short name `merged_root_calofitting` resolves to the Run 3 p+p path in [merged_run_inputs.h](analysis/include/merged_run_inputs.h). For archived or relocated data, pass the same absolute merged input directory to all macros. Per-job output files require merging first.

Look for `matching/ntuple/`, `fit/R04/` and `ratio/R04/` under `analysis/out/<tag>/<system>/<mode>/`. See the [data analysis guide](analysis/README_v0_jet.md) for standalone QA and inclusive fits.

**Current data cuts.** At R = 0.4, select the leading eligible jet, then check full cone containment (`|ηjet| ≤ 0.7`) and veto overlaps with the perpendicular cones. Require `|η(V⁰)| < 1.1`, both tracks at crossing zero (BC0) and a finite KFParticle vertex with `|primary_vertex_z| < 10 cm`. Compute ΔR using the V⁰ direction at decay. The jet cone and both perpendicular cones have radius 0.4. The perpendicular axes lie at ±π/2 in azimuth relative to the jet. The jet pₜ thresholds of 5 and 10 GeV/c define nested samples. See [jet_mass_spectra.h](analysis/include/jet_mass_spectra.h) and [v0_candidate_categories.h](analysis/include/v0_candidate_categories.h).

<a id="production"></a>
## MC production

### 1. Inputs and reconstruction

| | Run 28 | Run 29 |
|---|---|---|
| Samples | MB, Jet5, Jet8, Jet12, Jet20 | MB, Jet10, Jet12, Jet20 |
| Tracking starts from | [G4Hits](macro/Fun4All_LF_jet_sim.C) | [Digitized tracker hits](macro/Fun4All_LF_jet_sim_run29.C) |
| Inputs per sample | G4Hits, Calo Cluster, Truth Jet, MBD/EPD | The same four inputs plus DST_TRKR_HIT and DST_TRUTH |
| Production details | [Run 28 guide](MC/pp_sim_run28_condor/README.md) | [Run 29 guide](MC/pp_sim_run29_condor/RUN29.md) |

Run 29 still reads G4Hits for truth and generator history. DST_TRUTH supplies the underlying associations so that the analysis can rebuild truth links for the new tracks. Run 29 batch jobs use [frozen macro copies](MC/pp_sim_run29_condor/macro/). Editing the top-level `macro/` alone will not update a frozen production. Check the installed headers, shared libraries and worker digest as well.

### 2. Prepare lists and preview jobs

The controllers read `list_run28/<sample>/` or `list_run29/<sample>/` under the project root. Both require `g4hits.list`, `dst_calo_cluster.list`, `dst_truth_jet.list` and `dst_mbd_epd.list`. Run 29 additionally requires `dst_trkr_hit.list` and `dst_truth.list`.

The selector reads segment IDs from physical filenames. One job reads all input streams for a single segment, targeting 1,000 events. **The following previews do not queue jobs.**

```bash
cd "$LFJET_ROOT"
C28="$LFJET_ROOT/MC/pp_sim_run28_condor"
C29="$LFJET_ROOT/MC/pp_sim_run29_condor"

# Show available arguments.
python3 -B "$C28/submit_run28.py" --help
python3 -B "$C29/prepare_inputs.py" --help

# These previews require valid lists, installed libraries and HTCondor.
python3 "$LFJET_GUARD" --timeout 300 -- python3 -B "$C28/submit_run28.py" Jet5GeV --first 0 --count 5000 --dry-run
python3 "$LFJET_GUARD" --timeout 300 -- python3 -B "$C29/submit_run29.py" MB --first 0 --count 10 --dry-run
```

The first preview selects segments 000000–004999 of Jet5GeV. Removing `--dry-run` from the Run 28 command submits jobs. The Run 29 `submit_run29.py` command only supports previews.

For a new Run 29 campaign, [create_lists.py](MC/pp_sim_run29_condor/create_lists.py) can build the six lists and per-batch tables from central storage. If you already have verified lists, use the commands below to generate input tables. Preparation writes files. Resolve any conflicts with existing tables before proceeding.

```bash
mkdir -p "$C29"/{inputs,monitor,receipts,logs}
python3 "$LFJET_GUARD" --timeout 600 -- python3 -B "$C29/prepare_inputs.py" MB Jet10GeV Jet12GeV Jet20GeV
python3 "$LFJET_GUARD" --timeout 180 -- python3 -B "$C29/campaign.py" status
```

### 3. Submit and merge

The [host assignments](MC/pp_sim_run29_condor/nodes.tsv) split each sample into two batches of 5,000 segments. The controller chooses a batch from the current hostname. Check that host's receipts, active jobs and output directory first. Confirm success using completed files and their manifests, since the HTCondor DONE count can include removed jobs.

The merge step requires a `merge/run29_merge` binary built for the campaign. The repository tracks its source. Build it in a fresh checkout with the same `new` environment used by the workers. Keep binaries unchanged during an active campaign.

```bash
(
  cd "$C29/merge" || exit 1
  source /opt/sphenix/core/bin/sphenix_setup.sh -n new || exit 1
  python3 "$LFJET_GUARD" --timeout 600 -- c++ -std=c++17 -O2 \
    $(root-config --cflags) run29_merge.cc $(root-config --libs) -o run29_merge
)
```

**The following commands can submit jobs.** Launch reconstruction only for the intended batch on its assigned host. Advance merging from the host responsible for the first 5,000 segments of that sample. Give each new production version a separate output location and manifest set.

```bash
# Launch reconstruction for the batch assigned to this host.
python3 "$LFJET_GUARD" --timeout 900 -- python3 -B "$C29/campaign.py" launch

# Advance merging only after all segments are ready and reconstruction has left the queue.
python3 "$LFJET_GUARD" --timeout 900 -- python3 -B "$C29/pipeline.py" advance
```

Use `pipeline.py status` to check progress. The current [pipeline](MC/pp_sim_run29_condor/pipeline.py) checks `wave1_20000` before `full_40000`. The full snapshot already includes the first wave. Do not sum them. Check the ordered segment index, output files and validation markers before matching.

[channels.txt](MC/pp_sim_run29_condor/merge/channels.txt) defines seven output channels.

| Channel | Contents |
|---|---|
| `jet_reco` | Event information and reconstructed jets |
| `mctruth` | `truth_jet`, `truth_v0`, `hepmc_v0` and `decay_finder` |
| `mc_track_match` | `TrackTruthMatches` links between selected truth daughters and reconstructed tracks |
| `pipi_reco`, `ppi_reco` | Opposite-sign K⁰ₛ, Λ and Λ̄ candidates |
| `pipi_likesign_reco`, `ppi_likesign_reco` | Like-sign background controls |

Keep samples in separate directories. Within a sample, join by `(run, segment, event)`. A KFParticle channel may produce no file when it finds no candidates. Check the manifest to distinguish this case from a missing output. Workers stage temporary files, validate them, publish them into shared channel directories and record completion last.

<a id="corrections"></a>
## Offline corrections, efficiency and purity

### Normalize samples and define counts

Run 29 stitching uses the highest-pₜ stored R = 0.4 truth jet in each event, before imposing the reference jet η acceptance.

| Sample | Leading truth jet pₜ (GeV/c) |
|---|---|
| MB | [0, 10) |
| Jet10GeV | [10, 14) |
| Jet12GeV | [14, 21) |
| Jet20GeV | [21, 32) |

Calculate exposure from the complete segments in the analysis. The weight per event is `w = σ / N_input`, where `N_input` counts all input events before stitching and analysis cuts. Run 29 also obtains `w = 1 / ΣL` from PHGenIntegral. Sum weighted numerators and denominators separately before taking their ratio in each bin. Run 28 uses its own [cross sections and intervals](analysis/mc/run28.tsv) and excludes Jet8 from the nominal combination.

- **Efficiency** counts each eligible truth parent at most once. Matching requires two distinct tracks with the correct charges and daughter mass hypotheses. Each association must have weight greater than 15 by default.
- **Purity** counts reconstructed candidates. The denominator includes all selected opposite-sign candidates. The numerator requires both tracks to match daughters of the same fiducial truth parent. Migration, secondary production and duplicate candidates can make this count differ from the efficiency numerator.
- **Count definitions vary by analysis version.** In `run29_z10`, `K` requires both truth daughters inside acceptance and `F` also includes successful decays with a daughter outside acceptance. The later [purity study](analysis/purity/review.cc) uses `K` for all successfully reconstructed primary parents, `M/T` for tracking and `K/T` for total efficiency. It checks `A/T` separately. Always identify the code version and denominator when quoting an efficiency.
- **Feed-down and closure.** Use Geant4 and HepMC ancestry to identify primary and Ξ sources. A combined correction that includes Ξ already accounts for that contribution. Check matched counts, fitted yields, migration and effective statistics independently on validation samples.

### Run the workflows

```bash
cd "$LFJET_ROOT"
bash analysis/mc/workflow.sh help
# Use a fresh output path with matching Run 28 inputs.
bash analysis/mc/workflow.sh from-match out/run28_from_match_review

# The historical Run 29 z10 workflow requires a compatible exposure index and tools.
bash analysis/run29_z10/run29.sh plan full_40000
bash analysis/run29_z10/run29.sh check full_40000
```

For Run 29, `plan` previews jobs and `check` inspects progress. The controller reads exposure records and checksums from `analysis/out/MC/run29_leading/full/`. Each matching job processes 500 segments.

Only after verifying the production digest, merged inputs, analysis binaries and data selection, use `bash analysis/run29_z10/run29.sh advance full_40000` on `sphnxuser06` to dispatch missing matching, analysis and data correction jobs. **This command can submit to the live queue.**

- [Run 28 offline workflow](analysis/mc/README.md) and [match tree guide](analysis/matching/README_MC.md)
- [Earlier Run 29 workflow](analysis/run29/README.md) and [z10 controller](analysis/run29_z10/control.py)
- [Track-pair diagnostics](analysis/tracking_efficiency/README.md) and [PPG-16 comparison](analysis/tracking_efficiency/ppg16_comparison/README.md)

### Output locations and reproducibility

Large products live on shared storage. Production jobs default to `/sphenix/u/xyu3/hftg01/LFJet`. Analysis tables and figures live under `analysis/out/`. Paths, run lists, CDB settings, jet energy calibrations and install prefixes depend on the site. Check fixed paths in scripts, macros and job descriptions when using a different account or a fresh checkout.

- Run 28 uses `final_20261215` as its reference merge and matching snapshot. Keep the original streaming-on production separate from later tests.
- The historical Run 29 products under `merge/full_40000` and `match/full_40000_eta07_z10` have moved to the archive. The corresponding tables are under `analysis/out/MC/run29/full_40000/eta07_z10/tables/`. Inspect `provenance.json`, `weights.csv`, `bins.csv`, `factors.csv` and `fit_closure.csv`. Use a separate location for new production.
- The data variant `eta07_20261217` has no explicit PV cut. The historical `eta07_z10` selection includes the endpoints at ±10 cm. The current `eta07_pvlt10` data selection requires `|z| < 10 cm`.
- Record the Git revision, software release, CDB tag, segment IDs, checksums of inputs and binaries, and actual bin weights. A checkout contains source and key configuration files. Reproduction also requires external data, the matching installations and campaign records.

<a id="plan"></a>
## Next steps

1. Verify merge inputs and exposure for the current vertex selection. Produce a matching analysis snapshot and revisit low-statistics bins and closure failures.
2. Request low-threshold Jet3, Jet5 and Jet8 samples. Use overlapping spectra to validate stitching before adding these samples to the analysis.
3. Reproduce the [sPHENIX TrkEmbedding reference workflow](https://github.com/sPHENIX-Collaboration/analysis/tree/da9d6bfcd9981aaf9417dc6cf37882bd02268a70/TrkEmbedding) for Run 79516. Verify the dead-channel masks, distortion maps, alignment, software and CDB settings. Keep the original calorimeter jet fixed while studying BC0 tracking and V⁰ recovery.
4. Inject the same decay into separate copies of each event, with directions relative to the jet cone and the two perpendicular cones. Run Geant4 for each direction. Check accidental matches, decay-length truncation and angular distributions before combining runs. Joint calorimeter embedding is outside the first phase.
