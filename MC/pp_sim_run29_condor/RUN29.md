# Run 29 pp, updated KFP cuts and SVTX selection

This is a separate production directory. Previous manifests and ntuples must stay in place.
The job file is run29.job in this directory. Use the frozen macro/ and code.json. The MC tag is MDC2.
The output base is /sphenix/u/xyu3/hftg01/LFJet/pp_sim_run29.
The per-segment validation and publication include VertexQA. Test output in probe/results is excluded.
Each node owns exactly one 5000-job range in nodes.tsv for MB, Jet10GeV, Jet12GeV or Jet20GeV. Do not launch Jet30, Jet40 or Jet50 as part of this plan.
Run the following from this directory on the assigned sphnxuser host to check the preview without submitting.

    python3 run_guarded.py --timeout 360 -- python3 -B campaign.py preview

After explicit authorization to start production, the corresponding launch operation on each assigned host is

    python3 run_guarded.py --timeout 900 -- python3 -B campaign.py launch

Check receipts and the scheduler if interrupted. Do not resubmit on an uncertain response. Use a fresh merge and match workflow that preserves the code digest and VertexQA. Historical scripts with hard-coded output and channel lists require review before reuse.
