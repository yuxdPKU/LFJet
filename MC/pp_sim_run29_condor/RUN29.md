# Run 29 MC — LFJet vertex selection, December 2026

This configuration uses the two frozen macros from /sphenix/user/xyu3/LFJet/macro,
the existing LFJetGlobalVertexReco and LFJetVertexSelection modules, and the
sPHENIX new environment. The worker checks the code identity in code.json.
Keep installed libraries and headers unchanged during production.
The output base is /sphenix/u/xyu3/hftg01/LFJet/pp_sim_run29.
Historical output under archive is excluded.

## Node assignments

Each line in nodes.tsv is one independent 5,000-job submission. A job reads
six input files for a single segment and requests 1,000 events.

| Host | Sample | First | Last |
|---|---|---:|---:|
| sphnxuser01 | MB | 000000 | 004999 |
| sphnxuser02 | MB | 005000 | 009999 |
| sphnxuser03 | Jet10GeV | 000000 | 004999 |
| sphnxuser04 | Jet10GeV | 005000 | 009999 |
| sphnxuser05 | Jet12GeV | 000000 | 004999 |
| sphnxuser06 | Jet12GeV | 005000 | 009999 |
| sphnxuser07 | Jet20GeV | 000000 | 004999 |
| sphnxuser08 | Jet20GeV | 005000 | 009999 |

## Inputs and operations

Work from /sphenix/user/xyu3/LFJet/MC/pp_sim_run29_condor.
MB, Jet12GeV and Jet20GeV have input tables. Jet10GeV is pending.
After finalizing list_run29/Jet10GeV, generate the two tables once with

    python3 run_guarded.py --timeout 240 -- python3 -B prepare_inputs.py Jet10GeV

This reads the existing six lists. It does not create or replace user lists.
The historical Jet10 files in prior_Jet10_lists are for reference only.
Each node checks the input and code hashes before accepting a submission.
Use campaign.py status on the assigned host to inspect its own range.

    python3 run_guarded.py --timeout 180 -- python3 -B campaign.py status

Only after deciding to submit, use the following command on each assigned host.

    python3 run_guarded.py --timeout 900 -- python3 -B campaign.py launch

This starts only the host's assigned half. It records the submission under
receipts and refuses ambiguous retries. The two halves are independent.
No merge, analysis or cleanup is launched by this command.
After reconstruction, pipeline.py advance is an explicit merge operation
on the first host for each sample. Keep all prior production files separate.
