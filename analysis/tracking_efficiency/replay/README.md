# Run 28 event replay

This diagnostic does not publish a new production. Keep the two replays separate from the frozen V2 simulation.

## Reproduce

Start in LFJet/analysis/tracking_efficiency/replay. Run `bash run_replay.sh Jet12GeV 0 80 nominal` or `bash run_replay.sh Jet12GeV 0 9 triggered`. Each invocation is supervised, verifies the original SHA-256 metadata and input paths from the V2 sample, and writes a fresh private output directory. The first run used a 1,020-second wall-clock limit. The reusable script allows 2,400 seconds to include cold ROOT and detector initialization. The wrapper uses the production new.5 setup and LFJet installation. A timestamped stage is created under `analysis/out/MC/run28_controls/replay`.

The copied production macro adds one observer immediately after the standard truth association writer. Triggered mode changes the global TRACKING::streaming_mode to false for a diagnostic control. It changes multiple tracking settings. Do not attribute the entire difference to a single module. No common random seed was imposed. Do not require exact digitization reproducibility between runs.

ReadHits.C reads the corresponding G4Hits file from g4.list and writes hits.csv for 1,000 events. n_tpc counts G4 hit objects. n_tpc_20layers is not a usable measure of tracking detector layers in this G4 file and should be ignored. The MC truth vertex and G4 hit positions are stored in cm. The tracking window in TpcCrossingFinder is centered at collisionZ=0, with half-width 20 cm. The cut is applied to the fitted TPC z at radius zero for each crossing hypothesis. It is not a truth-level event veto.

ReplayCheck.C takes the original segment 0 TrackTruthMatches ROOT path and the hits.csv path. Run it on copies of completed events.csv and daughters.csv. It verifies each event vertex, unique daughter identity and exact coverage, then writes joined.csv and compared.csv. Empty links count as zero contribution. The cluster-based check adds TPC and silicon contributions per fitted track for each daughter and takes the maximum over tracks. The probe is event-level and uses all recorded charged decays, without JC, momentum or prompt filters.

## Validated 15 December 2026

* All 1,000 Jet12 segment 000000 input events contained TPC G4 hits. Of these, 251 had |truth z| < 20 cm. The other 749 also had nonempty G4 TPC hit containers.
* In the nominal stage Jet12GeV_0_nominal_1797331776358134504, the wall-clock guard stopped the 80-event request after 69 complete event rows. Use only check_1797332863791002286/ for replay comparisons. Do not use the interrupted ROOT outputs. At |z| < 20 cm, 19 of 21 events produced TPC seeds and fitted tracks. At |z| ≥ 20 cm, zero of 48 had TPC seeds or fitted tracks, although eight had silicon seeds. The available containers are the end-of-tracking state. This comparison does not identify the first rejected crossing on a per-track basis.
* All 364 daughter IDs matched the original V2 keys. Association presence agreed for 362, and the maximum weight agreed for 355. Within the replay, independent fitted-cluster contributions agreed with the tracking table for 364 of 364.
* The triggered control Jet12GeV_0_triggered_1797332417461109811/check_1797332872305460754/ used the first nine input events. All five events with |z| ≥ 20 cm regained TPC seeds and tracks, but none had a fitted track with silicon. This small control cannot establish a replacement efficiency or a new production configuration.


New runs use the production marker in `<sample>/manifests/<segment:06d>.json` or its legacy single-segment equivalent. The historical input macro is `config_check/original.C`, verified against the production digest. Existing Jet12 control records remain in `analysis/out/MC/run28_controls/Jet12GeV_000000_20261215/`.

When both individual marker paths are absent, the controls read the selected record from `<sample>/merge/segments.jsonl`. The recorded single-segment identity and code digest are still checked.
