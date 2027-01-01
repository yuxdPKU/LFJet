# Track20 host selection

The approved 43-run manifest is produced by `assemble.py`, `pv.py` and `join.py`, in this order. The scripts use the established server environment in `/sphenix/user/xyu3/LFJet/analysis/embedding/legacy/track20prod/hosts/`. The quota file is a copy of [allocation.csv](allocation.csv). The frozen input trees are `analysis/out/embedding/track20_count_WK9Uu6/hosts_<run>.root` and `hftg01/LFJet/run3pp/merge/run3pp_ana591_track20_20261224/all_vertex_qa_<run>.root`. Never overwrite manifests consumed by running jobs.

## Sampling

The six engineering pilot segments from 79529 are excluded. Each eligible event is indexed by its run and 1,000-event block. A physical segment normally defines one primary sampling unit (PSU). Blocks with fewer than 32 hosts can share a virtual PSU so that every eligible event remains in the sampling frame. Different constituent blocks are always separated for detector processing. The unit ID labels a single block, stage and species cohort. All stages are disjoint in physical segments.

For each run, split each approved stage × cohort quota into slots of at most 32 events. Let m be the total slots for this run and N its eligible population after excluding the earlier pilot. Randomly permute the PSUs. Use integer systematic probability-proportional-to-size (PPS) sampling with random phase to select m different PSUs. A PSU with size M has inclusion probability mM/N, checked to be at most 1. Randomly shuffle the slots independently over the selected PSUs. Within a PSU assigned a slot of size k, sample k distinct events uniformly without replacement. The probability for one event to appear in that particular slot is (mM/N) × (1/m) × (k/M) = k/N. Summing over the slots in a stage × cohort of size n yields marginal inclusion n/N. Neither jet pT above the 5 GeV/c threshold nor V⁰ reconstruction determines the draw. The >10 fraction is diagnostic.

- `pi` and `weight` are n/N and N/n, specific to the run × stage × cohort on each row. `run_pool` gives N.
- `psu` links virtual PSU members and is the cluster ID for sampling uncertainty. `unit` identifies one physical block for processing. `psu_prob` is the first-stage PSU probability only.
- When combining stages or cohorts, recompute the marginal inclusion over their union. E.g. if each eligible K_S host has equal pT assignment probability, pool all applicable `all` and `ks` slots within run. If pT assignments vary by stage/cohort, multiply by conditional pT probabilities before summing the inclusion probabilities over slots.
- Downstream checks must still use real DST event keys, trigger mask and BCO, plus any applicable segment-specific calibration.

## Checkpoints

The first checkpoint uses 14,000 shared three-species backgrounds and 2,000 paired baryon backgrounds. The second uses 14,000 shared backgrounds, 85,100 baryon backgrounds, and 800 K_S-only backgrounds. The 9,600 validation events never enter the first two stages. The 43-run totals are 125,500 hosts and 4,093 segment work units.

## Vertex matching

`pv.py` reads only the event branch to index the selected entries. It then reads only the selected QA vectors. The code requires matching run/event, a passed SvtxOnly decision, BC0, the stored selected SVTX key, finite coordinates, |z| < 10 cm, and |z − z_jet| < 0.0001 cm. Shards partition runs and write separate files atomically. `join.py` combines host and vertex records by run and event, writes per-stage CSVs and validates the totals.

All scripts should run under the project's bounded process-group supervisor, from a fresh production directory. Partition `pv.py` across shards with arguments `shard_index shard_count`. Use the same shard count for all indices starting at zero. The server output root is `/sphenix/u/xyu3/hftg01/LFJet/embedding/track20_combined_01/`.

