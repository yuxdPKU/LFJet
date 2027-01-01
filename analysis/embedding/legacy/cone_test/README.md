# V⁰ tracking embedding in Run 79516 jet events

## Nominal matching for subsequent LFJet embedding tests

Use ACTS propagation of a copy of each BC0 reconstructed track to a perigee surface centered on the injected truth secondary vertex. Compare that momentum with the daughter at production. Require consistent charges, distinct track IDs, wrapped |Δφ| < 0.03 rad, |Δη| < 0.03 and |pT(reco)/pT(truth) − 1| < 0.15. Use the original track parameters for the data reconstruction and KFParticle. The truth vertex enters only the matching diagnostic. Keep propagation failures and ambiguous pairs visible, and retain all eligible injections in the denominator.

For the tracking numerator M, require both matched tracks without a truth-daughter η cut. Report A/T separately for daughter acceptance. For S, require at least one MVTX and one INTT hit per track. For the final candidate, apply the standard LFJet cuts and compare track IDs to the ACTS pair. Keep the independent KFParticle kinematic match as a cross-check and flag differences rather than silently dropping a final candidate. Continue to use the LFJet scaled GL1 trigger OR, fixed original jet axes and analysis selections.

TrackMap-to-decay-point matching without propagation and uniform-field estimates are diagnostic comparisons only. The original pilot results below are historical. See JetSVCheck.h, replay_acts.py and analyse_acts.py. Run 79516, segment 00000, cluster 3091728, out/acts_sv_4c75x_ec/readback_z3eg9gza contains the ACTS readback. The 162 probe copies across 18 hosts give 54 ACTS pairs, 17 silicon pairs and 8 final candidates.

Keep G4Hit association as a future independent validation option. It requires retaining simulated hit provenance, carrying surviving associations to the merged hit keys, handling overlaps with real data, and checking seed and cluster links. It is not part of the nominal calculation.

## First test

We used 18 real background events from segment 00000. Thirteen have a reference calorimeter jet in 5 < pT ≤ 10 GeV/c and five have pT > 10 GeV/c. Nine pass the LFJet trigger OR without bit 12. All V⁰ probes target BC0. No existing V⁰ candidate is required.

For each host we generated one charged decay for each species. Each of these 54 decays appears in three separate reconstructions. We rotated the momenta and the decay displacement about the primary vertex by ±π/2 for the perpendicular cones. The three copies share the parent pT, η, proper lifetime and decay angles relative to the parent. Each copy has independent Geant4 propagation. The 162 copies share 18 host events. They cannot be counted as 162 independent collisions.

**The test ran from generation through hit merging, tracking and KFParticle.** The original calorimeter jet energy and axis stay fixed. No daughter energy was overlaid on calorimeter data. Event selection follows LFJet. The benchmark provides the hit merger, detector inputs and a diagnostic kinematic association window.

| Species | Cone | Trials | Track pairs, direct | Track pairs, field check | KFParticle matches | Final |
|---|---|---:|---:|---:|---:|---:|
| K⁰ₛ | JC | 18 | 4 | 8 | 5 | 1 |
| K⁰ₛ | PC+ | 18 | 5 | 9 | 6 | 3 |
| K⁰ₛ | PC− | 18 | 3 | 6 | 4 | 1 |
| Λ | JC | 18 | 1 | 4 | 2 | 0 |
| Λ | PC+ | 18 | 1 | 4 | 4 | 1 |
| Λ | PC− | 18 | 1 | 4 | 2 | 0 |
| Λ̄ | JC | 18 | 0 | 5 | 4 | 1 |
| Λ̄ | PC+ | 18 | 0 | 6 | 4 | 0 |
| Λ̄ | PC− | 18 | 0 | 6 | 6 | 1 |
| All | All | 162 | 15 | 52 | 37 | 8 |

The two track columns and the KFParticle column use different reference points. Read them as parallel checks. The final column requires the matched KFParticle candidate to pass both-track BC0, the LFJet reconstructed fiducial and pT-bin requirements, at least one MVTX and one INTT cluster on each daughter and ΔR < 0.4 to the original target cone center. We retain the existing LFJet candidate selections, with no extra 0.20 GeV/c daughter threshold or three-MVTX-cluster cut. All 37 matched parents pass the fiducial check and eight pass the silicon check and remain in their assigned cone. Three final copies came from events without bit 12. The eight passing copies come from five host IDs. The sample is too small for a jet-versus-PC efficiency comparison.

## Matching and the decay point

We require distinct tracks with the correct charge and crossing zero, |Δη| and wrapped |Δφ| below 0.03, and |pT(reco)/pT(truth) − 1| below 0.15 for both daughters. KFParticle extrapolates tracks to the secondary vertex. The stored track azimuth has a different reference point.

We checked the 37 KFParticle pairs using exactly the same track IDs. Eight passed with the original track directions. The other 29 all failed the φ window. For a diagnostic, we approximated the field by its value at the grid origin, Bz = 1.38478 T. We compared the track φ with the azimuth of the injected daughter at the transverse point of closest approach to the beam line. For daughter momentum (px, py) in GeV/c at decay point (x, y) in cm, use k = 0.00299792458 q Bz and φ = atan2(py + kx, px − ky). This neglects energy loss, scattering and spatial field variations. It leaves the angular window unchanged.

| Same track IDs | Pairs | Direct | Uniform field check |
|---|---:|---:|---:|
| All KFParticle matches | 37 | 8 | 36 |
| Lxy > 4.5 cm | 27 | 0 | 26 |
| Final selections | 8 | 6 | 8 |

The median of the larger |Δφ| of the two daughters fell from 0.18005 to 0.00866 rad. The remaining mismatch is Λ̄ in PC−, event 937, with |Δφ| = 0.03407 rad and Lxy = 23.38 cm. It has no silicon hits and does not enter the final count. The two final pairs lost by direct TrackMap matching came from event 618 in the Λ̄ JC and PC− copies. All recorded MVTX, INTT and TPC cluster counts agree between the two track representations for the 37 pairs.

The field check found 52 possible pairs across all 162 copies, including 17 pairs with silicon hits on both tracks. The comparison of 36/37 refers only to a subset already matched using KFParticle. Neither quantity establishes physical tracking efficiency. A future G4Hit association could independently test the kinematic labels if real and simulated contributions survive hit merging and clustering.

## Flight distance, detector response and controls

We sampled pT uniformly within each of eight LFJet bins from 0.5 to 5 GeV/c. Each species has two trials per bin plus an extra trial in each of the first two bins. The angular density is uniform in cone area with r = 0.4√u. Decays use isotropic two-body kinematics with an unpolarized Λ and Λ̄ baseline, full exponential proper lifetimes and no cut on daughter η. The sample is not weighted to a physical production spectrum.

Of the 54 generated decays, 32 have Lxy > 4.5 cm. Among the 96 corresponding rotated copies, 33 yield pairs in the field check, 27 yield KFParticle matches, and none pass the silicon requirement. All eight final selections come from the 66 shorter copies. This observation does not bound the physical tail tightly enough to drop it from subsequent tests.

All 162 injections have nonzero hit contributions. Each copy used the recorded event ID, raw entry and GL1 BCO, with the preceding 30 INTT events and the current event. The recorded inactive half-ladder sets agree with the data-only pass for every host. All copies reached the track and primary-vertex outputs. The largest vertex-z shift relative to our paired data-only reconstruction was 0.01391 cm. The largest data-only difference from the stored jet vertex was 0.03591 cm. The no-injection reconstruction gave zero matched daughter pairs and zero matched candidates for these probes. Reuse of the same host events limits this accidental-match check.

The forward map and silicon shifts are from the Run 79516 reference. The TPC mask contains 21,138 pads. Simulation used ana.585. Replay used the LFJet raw-data path with release new.13 and newcdbtag. The original events were selected from the ana.591 seed-based preliminary analysis. A full detector-response comparison remains necessary. The Geant4 log contains an INTT_Hotmap lookup warning as well as a PHG4InttHitReco line loading INTT_HotMap. Confirm which consumers use each entry. The sample does not establish calibration compatibility or provide a jet correction.

## Reproduction

SDCC directory `/sphenix/user/xyu3/LFJet/analysis/embedding/legacy/cone_test`. The fixed output is `../out/jet_cones_i8lzap6e`. TrkEmbedding commit `da9d6bfcd9981aaf9417dc6cf37882bd02268a70` supplies the upstream generator and EmbMerge3. The adapters build private macro copies. They leave the upstream and LFJet production macros unchanged.

- Cluster 3091564 ran nine simulations. Cluster 3091565 ran K⁰ₛ JC and the data-only baseline. Cluster 3091694 ran the other eight combinations. All 19 tasks finished. The corresponding job logs are in simulate, first and rest.
- `plan.py` prepares the geometry and paired sampling. `check_truth.py` verifies charge, energy, momentum and the generated rotations. `embed.py` inserts the ordered event gate, the original INTT history and hit merge, and per-track records into LFJet. `launch.py` handles finite worker limits and checks the queue on exit.
- `audit.py` checks associations, pairs and offline selection. `matching_check.py` compares track IDs and clusters. `transport.py` performs the uniform-field diagnostic. `export.py` checks agreement of both independent readbacks. The audit directories are `audit_1naw1e3u` and `audit_xpeslv17`. The latter contains `probes.csv` and `groups.csv`.
- To read existing files without submitting jobs, run the following on SDCC from the code directory with the experiment environment available. This creates fresh audit directories. Keep the tracking and simulation outputs available.

```bash
guard=../../../../MC/pp_sim_run29_condor/run_guarded.py
directory=../out/jet_cones_i8lzap6e
python3 "$guard" --timeout 240 -- python3 -B check_truth.py "$directory"
python3 "$guard" --timeout 600 -- bash -c 'source /opt/sphenix/core/bin/sphenix_setup.sh -n new.13 >/dev/null || exit 1
python3 -B matching_check.py "$1" && python3 -B transport.py "$1"' read "$directory"
```

For a new production test use fresh output directories. The data-only pass and all injection passes must use the same ordered data segment and stored host table. Validate the detector settings, the reference point for track matching and independent truth attribution before scaling up.
