# Run 28 MC merging, matching and corrections

Run the examples from `/sphenix/user/xyu3/LFJet/analysis`. Open the ROOT sample in section 1, inspect the two K⁰ₛ examples in section 4 and follow the code to the numerators and denominators. All output paths and new commands in this guide apply to MC only.

## 1. Inspect a simulated event

Each of the five samples has a small preview file built from production segments 000000 and 000001, with 2,000 input events per file. The previews live under `match/preview/`. A production scan reads only ROOT files in the top level of `match/` that match the naming convention.

Run the following in a ROOT session with a process-group timeout.

```cpp
auto f = TFile::Open("/sphenix/u/xyu3/hftg01/LFJet/pp_sim_run28/Jet8GeV/match/preview/matched_000000_000001.root");
auto ev = f->Get<TTree>("match_events");
auto v  = f->Get<TTree>("matched_v0");
auto os = f->Get<TTree>("reco_os");

ev->Scan("segment:event:lead_truth_pt:truth_jet_pt:reco_jet_pt:n_matched_v0:n_reco_os",
         "segment==0 && (event==583 || event==624)");
v->Scan("segment:event:mother_id:pdg:truth_region:reco_region:pair:selected:reco_mass",
        "segment==0 && (mother_id==-52454 || mother_id==-108749)");
v->Scan("daughter_id[0]:daughter_id[1]:reco_id[0]:reco_id[1]:truth_dr:reco_dr",
        "segment==0 && event==583 && mother_id==-52454");
os->Scan("segment:event:pdg:id[0]:id[1]:mass:region:selected","segment==0 && event==583");
```

One event can have several V⁰ rows and several reconstructed candidates. The three tree entry numbers do not identify the same event. Read `lfmc_match_sample` from the file first, then join on `run, segment, event`. Add `mother_id` to identify a truth parent. To distinguish mass hypotheses within an event, compare the PDG code and track pair.

## 2. Data flow and source files

```text
pp_sim_run28/<sample>/
  <channel>/*.root              Published files named by segment
  manifests/<segment>.json     Original completion marker with six-digit segment ID
  <segment>/<channel>/*.root    Legacy segment layout
              │
              ├── merge/segments.jsonl    Complete records in segment order
              └── merge/all_<channel>_28.root × 7
                           │
            mc/reader.cc · MergedReader::read
                           │
    truth_jet ─┐           │        ┌─ jettree
    truth_v0 ──┼─ same-event join ───┼─ DecayTree for ππ and pπ
    TrackTruthMatches ─────┘        └─ HepMC and DecayFinder QA
                           │
             matching/mc_event.h · match_event
                           │
              mc/match_io.cc · MatchWriter
                           │
   match/matched_000000_000499.root
        ├── match_events   Event denominator and both reference jets
        ├── matched_v0     Truth parents, origins, track matches and reco results
        └── reco_os        OS candidates independent of truth matching
                           │
          mc/analysis.h · analyze_match
                           │
        mc/summarize.cc · summarize / add_closure
                           │
      Acceptance, tracking, selection, feed-down, response and closure
```

The table follows the suggested reading order. Line numbers refer to the original review. Use the function names if the code has changed.

| Source | Entry point | What to check |
|---|---|---|
| [mc/workflow.sh](../mc/workflow.sh), [mc/main.cc](../mc/main.cc) | `match`, `from-match` | Environment, input mode and output location |
| [mc/reader.cc](../mc/reader.cc) | `MergedReader::read`, `read_segment` | Select the entry range for each segment and check the event origin. |
| [matching/build_mc_matches.cc](build_mc_matches.cc) | `build_blocks` (line 66), `scan_matches` (line 132) | Check 1,000 events per segment, block boundaries, duplicates and readback. |
| [matching/mc_event.h](mc_event.h) | `reference`, `cone`, `match_event` (line 54) | Identify reference jets, JC/PC assignment, track and candidate associations, and retained parents. |
| [tracking_efficiency/matching.h](../tracking_efficiency/matching.h) | `track_pairs` | Enumerate distinct reco IDs that pass the weight threshold for each pair of truth daughters. |
| [selection_efficiency/selection.h](../selection_efficiency/selection.h) | `score`, `select` | Check BC0, silicon hits, mass hypotheses, common parentage and deduplication. |
| [mc/match_io.h](../mc/match_io.h), [mc/match_io.cc](../mc/match_io.cc) | `bind_event`, `bind_v0`, `bind_os`, `read_match` | Verify branches and readback integrity for the compact trees. |
| [mc/analysis.h](../mc/analysis.h) | `analyze_match` (line 59) | Trace input exposure, stitching and the choice of truth or reco bins. |
| [geometric_acceptance/acceptance.h](../geometric_acceptance/acceptance.h), [feed_down/origin.h](../feed_down/origin.h) | `accepted`, `origin` | Review daughter angular acceptance and primary and Ξ source definitions. |
| [mc/run.cc](../mc/run.cc), [mc/summarize.cc](../mc/summarize.cc) | `publish_counts`, `measures`, `add_closure` | Check cross-section weights, numerators, denominators and closure. |
| [closure/fit_mass.C](../closure/fit_mass.C), [ratio/apply_mc.C](../ratio/apply_mc.C) | `fit_mass`, `apply_mc` | Inspect OS mass fits, branching fractions, PC subtraction and the final ratio. |

## 3. Why the merge preserves segment IDs

Event 583 in segment 0 and event 583 in segment 1 can both have `run=28`. Neither `run_id,event_id` in `jettree` nor `runNumber,eventNumber` in `DecayTree` distinguishes them. Concatenating trees would lose the segment identifier carried by the input filename.

In each sample’s `merge/` directory, `run28_merge.cc` validates the production digest, sample, segment, event count, filenames and sizes. `merge_trees.h` copies TTrees in segment order, checking branch structure and entry counts for each tree. The merger adds an `Int_t segment` branch where necessary, checks existing truth branches and writes `LFJetSegments`.

| Metadata | Meaning |
|---|---|
| `LFJetSample`, `LFJetCode` | Sample and production code digest |
| `segment`, `events` | Segment ID and number of input events |
| `first_truth_jet`, `count_truth_jet` | First entry and row count for this segment in `truth_jet` |
| `first_truth_v0`, `count_truth_v0` | Independent range in `truth_v0` |
| `first_DecayTree`, `count_DecayTree` | Range in the corresponding KFParticle channel, possibly empty |

For a segment with 1,000 input events, 791 target truth V⁰s and 9 OS ππ candidates, the three trees advance by 1,000, 791 and 9 rows, respectively. Never use `segment × 1000` as a common starting offset. A missing jet event does not reduce the truth event denominator.

`MergedReader` opens five merged files (`mctruth`, `mc_track_match`, `jet_reco`, `pipi_reco`, `ppi_reco`), reads the index once and accesses segments on demand. The merger also retains the two like-sign files for background studies. The current OS fits do not use them. For channels with no candidates, consult the original success record rather than filtering by file size.

## 4. From a truth parent to a reconstructed candidate

### 4.1 Reference jets and cone assignment

Select reference jets independently at truth and reco level. The functions `pc_reference_jet` and `jet_region` in [include/jet_mass_spectra.h](../include/jet_mass_spectra.h) use the same definitions as the data fits. Require positive energy, pₜ > 5 GeV/c and finite angles. Use calibrated pₜ for reconstructed jets. Select the highest-pₜ eligible jet, then require |ηjet| + 0.4 ≤ 1.1. If either PC lies within 0.8 of another eligible jet, veto the cone set at that level. The truth and reco reference axes can correspond to different jets.

Compute Δη and wrap Δφ to [−π,π) between the parent and the reference axis. Both the jet cone (JC) and the perpendicular cones (PCs) require ΔR < 0.4 from their own centers. Each PC has the reference jet η.

| Code | Region | Azimuthal center |
|---:|---|---|
| 0 | Outside the cones, no valid reference axis or no selected candidate on the reco side | None |
| 1 | JC | φjet |
| 2 | PC+ | φjet + π/2 |
| 3 | PC− | φjet − π/2 |

Both `truth_dr` and `reco_dr` measure distance from the **jet axis**. A particle in a PC can therefore have dr greater than 0.4. Use the region code to identify PC membership. Undefined angles give NaN for dr.

### 4.2 Compact ROOT trees

**`match_events`** contains one row per input event.

| Branch | Purpose |
|---|---|
| `run`, `segment`, `event` | Event identifier within a sample |
| `lead_truth_pt` | Maximum pₜ of all R = 0.4 truth jets before reference selection, or zero without a jet |
| `truth_ref`, `reco_ref` | Whether a reference axis passes the cone requirements |
| `truth_jet_pt/eta/phi`, `reco_jet_pt/eta/phi` | Reference jet kinematics, valid only when the corresponding reference flag is true |
| `has_reco_jets`, `max_raw_pt` | Presence of the reco jet event row and maximum stored uncalibrated pₜ |
| `n_matched_v0`, `n_reco_os` | Event row counts in the other two trees |
| `qa_names`, `qa_counts`, `alternatives` | Statistics before compression and the number of competing candidates |

**`matched_v0`** contains one row per retained truth parent. A row records a matching attempt, including cases without a track or candidate. Keep parents inside the JC or PC on either side, plus rows in the inclusive control acceptance. Apply the truth JC selection before counting the JC denominator.

| Branch | Purpose |
|---|---|
| `mother_id`, `pdg`, `px/py/pz/e` | G4 parent identity and four-momentum. Calculate pₜ with `hypot(px,py)`. |
| `primary_id`, `parent_id`, `parent_pdg`, `xi_origin`, `xi_root` | G4 primary, direct parent and Ξ ancestry |
| `daughter_id[2]`, `daughter_pdg[2]`, `daughter_px/py/pz/e[2]` | Both truth daughters and their four-momenta |
| `covered` | Both daughters have `TrackTruthMatches` records, including explicit unmatched rows. |
| `pair` | At least one pair of distinct reco tracks, each with `match_weight > 15` |
| `selected` | A candidate with the correct mass hypothesis matches both daughters of one parent and passes BC0, silicon and final cuts. |
| `reco_id[2]` | Selected track IDs in truth daughter order. An invalid sentinel indicates no selection. Track ID 0 is valid. |
| `reco_pt`, `reco_eta`, `reco_phi`, `reco_mass` | Selected kinematics and mass, or NaN when no candidate passes |
| `truth_region`, `reco_region` | Region codes used for denominators, numerators and migration tables |

**`reco_os`** contains one row per OS candidate in a reconstructed cone, including mismatches, reflections and combinatorial background. Inspect `pdg, id[2], mass, pt, eta, phi, region, dr, selected`. Here `selected` means the candidate passes the data cuts without requiring a truth match. Fitting only `matched_v0` would artificially reduce the background and invalidate the signal-extraction test.

### 4.3 A worked K⁰ₛ example

In Jet8GeV, segment 0, event 583, the parent has `mother_id = −52454` and PDG = 310. The direct parent has PDG 311 and both `parent_id` and `primary_id` equal 39, satisfying the K⁰ₛ origin requirement.

```text
K0 (G4 ID 39)
  └── Kshort (G4 ID −52454)
        ├── daughter −52689 → reco track 3
        └── daughter −52455 → reco track 8
                                  ↓
                     Mππ = 0.496436 GeV/c²
```

- Truth jet pₜ is 10.0253 GeV/c, truth K⁰ₛ pₜ is 0.85153 GeV/c, parent ΔR is 0.3234 and `truth_region=1`.
- Both tracks match and the candidate passes final selection, giving `pair=1` and `selected=1`.
- Reco jet pₜ is 9.5498 GeV/c, reco K⁰ₛ pₜ is 0.84378 GeV/c and `reco_region=1`.
- The candidate stays in the JC and in the same V⁰ pₜ bin. The jet migrates from >10 to (5,10] GeV/c. This is a same-bin candidate in `pt5_inf` and a migration in the finer jet groups.

Jet8 serves as separate QA and does not enter the nominal stitched sample. The following records also precede stitching.

| Sample | Segment / event | mother_id | Truth → reco | Pair / selected | Interpretation |
|---|---|---:|---|---|---|
| Jet5 | 0 / 9 | −70845 | JC → no candidate | 0 / 0 | Both daughters have records but no qualifying pair. Retain the parent. |
| Jet5 | 0 / 32 | −116658 | JC → no reference | 1 / 1 | The candidate passes but `reco_ref` is false. Distinguish efficiency from region retention. |
| Jet8 | 0 / 624 | −108749 | PC+ → PC+ | 1 / 1 | `truth_dr` is 1.29342. Tracks 10 and 17 give a mass of 0.499651 GeV/c². |
| Jet12 | 1 / 319 | −88857 | Outside → JC | 1 / 1 | `truth_dr` is 2.87974. Saving only parents in truth cones would lose this migration. |
| Jet20 | 0 / 48 | 32 | PC+ → no candidate | 0 / 0 | Keep this unreconstructed Λ̄ with truth jet pₜ = 22.4293 GeV/c. |

The two Jet5 events have leading truth jet pₜ of 5.178 and 5.174 GeV/c. The compact trees retain them, but the [7,14) GeV/c Jet5 stitching interval excludes both later. These examples show when event stitching occurs relative to parent matching.

## 5. Physics selections and denominators

### 5.1 Matching tracks to KFParticle candidates

1. `track_pairs` looks up each daughter G4 ID in `TrackTruthMatches` and combines the two match sets. Require distinct reco IDs and both weights strictly greater than 15. Several pairs can qualify. The association weights describe track contributions and are independent of PYTHIA cross-section weights.
2. `score` checks the parent species, track pair and signed daughter PDGs. KFParticle and truth may store the tracks in opposite order. Selection includes BC0, MVTX and INTT hits on both tracks, KFParticle cuts and the fitted mass window. Use [0.4,0.6) GeV/c² for K⁰ₛ and [1.09,1.14) GeV/c² for Λ and Λ̄.
3. `select` ranks pairs by the sum of their weights. Each reco track and truth parent can count at most once. Break ties by input order and monitor `alternatives`. The full OS spectrum keeps reflections and background without this truth deduplication.

### 5.2 Efficiency and feed-down

[feed_down/origin.h](../feed_down/origin.h) defines the signal. Accept a G4-primary K⁰ₛ or one with a primary K⁰ or anti-K⁰ as direct parent. Separate Λ and Λ̄. A G4 primary with `xi_origin=1` enters the provisional primary denominator. Values 2 and 3 identify charged and neutral Ξ ancestors, respectively. Include decays in the generator and decays of primary Ξ particles in Geant4. Keep other secondaries and ambiguous or unresolved ancestry separate. Check their contributions to the reconstructed peak. This definition does not remove every possible weak decay.

For each species, region and bin, apply stitching and normalization from `mc/run28.tsv` before taking ratios of the following counts.

| Count | Requirement | Bin definition |
|---|---|---|
| T | Fully recorded target final state satisfying the primary definition | Truth |
| A | T with both truth daughters inside the angular acceptance (absolute η below 1.1) and no extra pₜ threshold by default | Truth |
| M | A with a matched pair | Truth |
| K | M with a selected candidate | Truth |
| F | T with a selected candidate, including decays outside the daughter angular acceptance | Truth |
| Same | F in the same region, V⁰ pₜ bin and jet pₜ group after reconstruction | Truth and reco |
| R | Selected primary, including migration into the bin | Reco |
| X | Selected charged or neutral Ξ contribution | Reco |

```
Acceptance                         A / T
Tracking                            M / A
Selection                           K / M
Product of the three efficiencies   K / T
Including outside acceptance        F / T
Same-bin efficiency                 Same / T
Reco Ξ fraction                     X / (R + X)
Bin-by-bin correction               T / (R + X)
```

Check `analyze_match` in `mc/analysis.h` for the counts and `measures` in `mc/summarize.cc` for zero denominators. For each species, multiply the fitted yield by the correction factor and divide by the chosen charged-channel branching fraction. Subtract the underlying event as JC − PC/2, then calculate (Λ + Λ̄)/(2 K⁰ₛ). PC denotes the pooled yield from the two perpendicular cones. The code keeps PC+ and PC− separately for cross-checks.

### 5.3 When to rebuild the match trees

| Change | Rebuild the match trees? |
|---|---|
| Sample normalization or leading truth jet intervals | No. `match_events` retains all input events. N_input counts events before selection. |
| Truth daughter acceptance pₜ threshold, saved source labels or underlying-event yields | No. Read the existing match files. |
| Truth–reco weight threshold, BC0, silicon cuts, jet radius, reference jet or cone definition | Yes. The compact trees do not retain all associations or the complete jet list. |
| Recover a low-momentum daughter missing from G4Hits | Neither merging nor matching can restore it. Verify original truth retention for absolute acceptance. |

`Q,input` in `mc/analysis.h` records event exposure. Use σ/N_input per sample and sum weighted numerators and denominators separately before dividing. Even segments train the correction and odd segments validate it, with separate normalization for each split. Jet8 remains a QA sample. The nominal MB, Jet5, Jet12 and Jet20 intervals are [0,7), [7,14), [14,21) and [21,32) GeV/c, respectively. See the [normalization and correction guide](../mc/README.md).

## 6. Run and verify the workflow

Raw inputs, merged files and match products live under `/sphenix/u/xyu3/hftg01/LFJet/pp_sim_run28/<sample>/`. Data matching ntuples remain in `analysis/out/.../matching/ntuple`. Prepare MC merges separately after validating reconstruction jobs and manifests. Seven channels per sample give 35 merge jobs. See each sample’s `merge/README.md` for the exact configuration. The validation described here did not submit production merges or bulk matching jobs.

Run the following commands in `/sphenix/user/xyu3/LFJet/analysis`. Each command uses the project timeout supervisor. Use compute resources for large scans.

```bash
# Build and check known results.
bash mc/workflow.sh check

# Generate compact trees once the full merged files are available.
bash mc/workflow.sh match Jet5GeV
bash mc/workflow.sh match Jet8GeV
bash mc/workflow.sh match Jet12GeV
bash mc/workflow.sh match Jet20GeV
bash mc/workflow.sh match MB

# Compute corrections once the match files for all samples are ready.
bash mc/workflow.sh from-match out/run28_from_match

# Use existing production blocks for partial-sample QA only.
bash mc/workflow.sh match-preview out/run28_partial
```

- Each file normally covers 500 segments or 500,000 input events. Each jet sample contributes 20 files and MB contributes 40, for 120 files in total. A typical path is `Jet5GeV/match/matched_000000_000499.root`. Separate `match/preview/` files do not count toward this total.
- Use `--first 0 --count 500` for the first complete block. Start the next at 500 and limit the last to the target count. Assign non-overlapping ranges to concurrent workers. The program checks existing files with the same name before skipping them and rejects overlapping ranges.
- `--source segments` supports both flat channel directories and legacy segment directories. It checks one completion marker and the file size for each segment. Frozen merges and match trees live in `merge/final_20261215` and `match/final_20261215_eta11`. Never combine match files with different selections.
- `from-match` opens only the compact trees. For each segment it checks the event count, version, sample, threshold and missing or overlapping blocks. `match-preview` permits incomplete statistics and labels the output as a preview. Do not apply it to data. `workflow.sh merge` combines legacy scan caches. The per-sample Condor ROOT merge operates on the original channel files.
- The current analysis fixes R = 0.4. For any change to selections stored in the match files, use a new output location, update `schema_version` in `mc/match_io.cc` and rebuild the match files. Old match files do not support the new cuts.

## 7. Validation results

Using ROOT 6.32.06 on the server, the test merged seven channels from segments 000000 and 000001 of each sample in a private directory on the node. It checked both the segment directory layout and a temporary flat channel layout. JC and PC columns count parent rows by `truth_region` **before stitching** and before primary or analysis pₜ cuts.

| Sample | match_events | matched_v0 | reco_os | JC | PC+ | PC− |
|---|---:|---:|---:|---:|---:|---:|
| MB | 2000 | 237 | 0 | 0 | 0 | 0 |
| Jet5GeV | 2000 | 1054 | 22 | 186 | 21 | 16 |
| Jet8GeV | 2000 | 1209 | 30 | 193 | 19 | 17 |
| Jet12GeV | 2000 | 1548 | 35 | 254 | 31 | 32 |
| Jet20GeV | 2000 | 1613 | 42 | 338 | 21 | 29 |

The 10,000 input events produced 59,483,462 bytes of merged files and 1,058,546 bytes of match files, about 1.78% of the merged size. This small test includes like-sign merged files that matching does not read. Avoid extrapolating its storage or runtime ratio to the full sample.

Four paths produced byte-identical results. The comparison covered the original and revised direct scans, match trees built from segment files, and match trees built from merged files. The 11 CSV outputs were `weights`, `qa`, `bins`, `factors`, `geometric_acceptance`, `tracking_efficiency`, `selection_efficiency`, `feed_down`, `response`, `mass` and `closure`. The tests also confirmed rejection of missing segments, duplicate intervals and inconsistent thresholds. This establishes file and count consistency. Physical closure still requires full statistics and independent mass fits.

## Run 28 completion markers

When a standalone segment JSON is missing, the raw reader looks up the corresponding record in the sample’s `merge/segments.jsonl`. The validated index starts at segment 0 and stores all fields of each original marker in contiguous segment order. The reader scans line offsets once per sample. A malformed individual marker causes an error. It cannot fall back to a historical entry. Keep the original 60,000-segment merge separate from tests with other configurations.
