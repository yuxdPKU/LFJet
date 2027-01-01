# Run 79516 reference embedding

This directory runs a small inclusive reproduction of [Zhenyu Ye's TrkEmbedding](https://github.com/sPHENIX-Collaboration/analysis/tree/da9d6bfcd9981aaf9417dc6cf37882bd02268a70/TrkEmbedding). It contains the local runner and readback checks only. No command here submits jobs, modifies the upstream checkout or applies a jet selection.

## Reference configuration

- The expected checkout is `/sphenix/user/xyu3/MyFork/analysis` at commit `da9d6bfcd9981aaf9417dc6cf37882bd02268a70`. Review the adapters and reference files before changing revisions.
- Use the two run-79516 DSTs from `ana581_2026p005_v001` on Lustre. The reference script uses ana.585 for simulation, ana.581 with 2026p005 for hit merging and tracking, and ana.585 for KFParticle and efficiency.
- Use the default charged decay generator with pT in 0.3–6 GeV/c, flat rapidity in −1.1 to 1.1, full azimuth and transverse flight length at most 4.5 cm. The two streams target BC0 and a selected crossing between 1 and 359. Preserve the default 30-event INTT history and the per-event update order.
- The current TPC mask has 21,138 unique pad records. The checksums in the original MD5SUMS file still describe the previous mask. The runner saves the actual hashes for this run. The distortion and silicon shift files come from the same pinned reference tree.
- The job uses Git objects to make a private snapshot below a unique `out/` directory. It redirects hard-coded source and working paths and retains additional logs. `reference.patch` records the exact differences. Each simulation and reconstruction stage uses the upstream algorithms, cuts and random seeds. Never run the original production shell script with its original output paths.
- The chunk index controls **both** the offset (chunk × requested events) and particle species. For segment 0, chunks 0 and 3 generate Kshort, chunks 1 and 4 generate Lambda, and chunk 2 generates Lambda_bar. Do not infer offsets from a different chunk size. A short trial is independent of a full-chunk result and has a shorter INTT history.

## Reproduce a small sample

Run on SDCC after verifying access to the two reference DSTs, CDB, CVMFS and the checkout. Use an isolated session and a finite process-group limit. These are synchronous tests.

```bash
cd /sphenix/user/xyu3/LFJet/analysis/embedding/legacy
guard=../../../MC/pp_sim_run29_condor/run_guarded.py
python3 "$guard" --timeout 2400 -- python3 -B -u run_reference.py --events 8 --segment 0 --chunk 0
python3 "$guard" --timeout 2400 -- python3 -B -u run_reference.py --events 16 --segment 0 --chunk 3
```

The two examples read entries 0–7 and 48–63, respectively. The runner prints the session directory. Set `SESSION` to that directory before checking results. Review the `PASS1`, `PROD`, `KFP`, `EFFEMB` and `EMBJOB END` lines under `products/<tag>/log_<tag>.txt`, plus `console.log` and per-stage files under `work/`. A zero wrapper return code alone is insufficient.

```bash
: "${SESSION:?Set SESSION to the output directory printed by run_reference.py}"
python3 "$guard" --timeout 180 -- bash -c '
  source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.581 >/dev/null || exit 1
  python3 -B audit_reference.py "$1" && python3 -B diagnose_tracks.py "$1"
' check "$SESSION"
```

- `audit_reference.py` checks the event-to-simulation mapping, vertex flags, conservation of momentum, species, decay distance, simulated hitsets, available DST events and KFParticle event numbers. Read `audit.json` and `events.csv`. Only completed sessions produce those files. A pre-check with missing KFParticle outputs writes `pre_*` files.
- `diagnose_tracks.py` checks the charges and kinematic windows for both daughters in the fitted track map. Read `daughter_diagnostics.json`. Counts from the nearest seed and the XY distance of a fitted point to the nearest same-crossing vertex are diagnostic proxies. They do not establish hit provenance or a KFParticle rejection code.
- If the outer timeout interrupts KFParticle after **both** tracking stages have returned zero, inspect the completed Track DST first. Only with no existing postprocessing outputs, run `python3 "$guard" --timeout 600 -- python3 -B -u resume_kfp.py "$SESSION"`. This restarts the unmodified KFParticle and efficiency macros in a fresh subdirectory. Read `resume.json` together with the original `run.json`, then rerun the checks. The upstream completion line will be absent for a resumed job.

## Two independent comparisons to shared outputs

The December 8 tracking report (page 16) identifies the shared samples under `/sphenix/tg/tg01/hf/yezhenyu/Hadronization/SIM/pp/analysis/LightFlavorRatios/hermes_tmp/emb/out/`. We read only the following three blocks from segment 0, with 200 slots per block.

| Tag | Injection | Host entries |
|---|---|---|
| `wK79516_s00000_c0` | Kshort | 0–199 |
| `wL79516_s00000_c1` | Lambda | 200–399 |
| `wA79516_s00000_c2` | Lambda_bar | 400–599 |

The `v2l_79516` directory supplies the original truth and target-vertex files. The `v2lm_79516` directory supplies the masked embedded DST, event map, KFParticle files and reference histograms. Those historical jobs used 16,412 dead pads and a different angular proposal. Keep this readback separate from samples generated by the current code.

```bash
python3 "$guard" --timeout 300 -- python3 -B -u replay_reference.py
python3 "$guard" --timeout 1200 -- python3 -B -u rebuild_kfp.py
```

The first command reads the saved `kfp_*` trees and reruns only the efficiency macro. The second command runs KFParticle from each stored Track DST. Set `REPLAY` and `REBUILT` to the two distinct paths printed above.

```bash
: "${REPLAY:?Set REPLAY to the reference_replay directory}"
: "${REBUILT:?Set REBUILT to the kfp_replay directory}"
python3 "$guard" --timeout 180 -- bash -c '
  source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.585 >/dev/null || exit 1
  python3 -B audit_replay.py "$1" && python3 -B compare_variants.py "$2"
' compare "$REPLAY" "$REBUILT"
```

The default historical output uses the main KFParticle variant. The pinned reconstruction uses no neural-network momentum correction, so compare the rebuilt candidates to `kfpu_*` and their histograms to `eff3t0u_*` and `eff3txu_*`. The preliminary `comparison.json` for the rebuild deliberately shows the default-variant comparison. Use `variant_comparison.json` for the configuration-matched result. The checker compares candidate event numbers, unordered track pairs, mass, pT, eta and phi, and all common histogram axes, entries, contents and errors including flow bins. The current efficiency code omits the archived activity-dependent quantities.

## Interpreting counts

The reference macro fills `den_*` using all generated slots satisfying the truth window, including fallback vertices for invalid targets. The `_vtx` suffix additionally requires a valid data target. The numerator uses reconstructed values and the denominator uses truth values. This convention includes bin migration. `numw_*` imposes the nonzero data crossing window. The BC0 injection label alone does not require two fitted BC0 tracks.

Keep unfilled slots, valid targets, actual merges and missing reco events distinct. The pairs tree stores an entry before the hit merge. Valid-vertex counts still need a check of the merge, especially if the data hit container is missing. The quantities here are a reference check, not a ready-to-use correction for the jet analysis.

All inputs and outputs stay on SDCC. The parent LFJet ignore rules exclude `out/`, including the generated snapshots. Two injection streams share the same backgrounds. Do not count them or overlapping trials as independent events.
