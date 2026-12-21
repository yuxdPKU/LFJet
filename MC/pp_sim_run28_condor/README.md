# Run 28 MC output

Each sample under `/sphenix/u/xyu3/hftg01/LFJet/pp_sim_run28` shares the seven channel directories. There are no permanent per-segment directories. A segment contributes up to one ROOT file per channel. A KFP channel with no candidate may have no file. The file inventory in `merge/segments.jsonl` (or `manifests/NNNNNN.json` while a campaign is open) records that case. Its keys are relative to the sample directory.

The worker uses a job-private Fun4All working directory under Condor scratch. After verifying the event count and trees it copies the outputs into the shared `<sample>/<channel>/inReconstruction/` staging directories. Each temporary file has a unique name. It verifies the size and SHA-256, publishes files without replacing an existing name, and publishes the segment manifest last. A retry with identical inputs verifies the recorded files. A different production digest cannot replace an older segment. Check the full manifest before consuming a newly published segment.

From LFJet, use `python3 MC/pp_sim_run28_condor/submit_run28.py Jet5GeV --first 0 --count 5000 --dry-run` to test a range. The same worker handles each segment. Omit --dry-run only when submitting an intended new range. For another code version, supply --output-base with a different absolute campaign directory to keep the frozen sample independent. The present Run 28 production used streaming on. Its original ROOT files must remain separate from streaming-off tests.

The seven merged files and their ordered index are in `<sample>/merge/final_20261215/`. The stable `merge/segments.jsonl` is another name for the same frozen index. Treat it as read-only. A different campaign must have its own index. The 500-segment match blocks live in `match/final_20261215_eta11/`. The raw event key includes the sample, run, segment and event. The existing index retains the original sample and code identities.

The one-time directory migration applied to the completed 60,000 segments only. It used no-overwrite, same-filesystem file moves, checked inode identities and removed empty segment directories. The data content, original ROOT filenames and production digest did not change.

## Consolidated Run 28 records

Each of the five completed samples retains the full original records in the immutable
ordered file `merge/segments.jsonl`. The second name under `merge/final_20261215/`
uses the same inode. Do not edit either file. On retry the worker looks up the segment
in that file when an individual marker is absent. It still checks the original sample,
input names, event count, code digest and ROOT file sizes. Use a separate output root
for new runs. Only compact an inactive campaign after all jobs have finished.

The original five samples can recover their per-segment files from the index using
`python3 run_guarded.py --timeout 1800 -- python3 compact_run28.py restore`
from this directory. The restoration never overwrites a present marker.

The separate MB streaming test is in `campaigns/MB_newtest_20261216`. Its physical
sample stays MB, but the output directory is `pp_sim_run28/MB_newtest`. It uses
temporary individual commits until the entire test is validated. It is not a sixth
contribution to the combined spectrum.
