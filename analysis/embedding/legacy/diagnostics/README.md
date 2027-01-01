# Jet-cone embedding diagnostics

Run the two readers in the sPHENIX ROOT environment on a completed first-stage production with units1.txt and the original A and B archives. Set PRODUCTION to the campaign root and OUT to a new private directory. Use the LFJet supervisor from the repository root.

```bash
mkdir -p "$OUT"
guard=MC/pp_sim_run29_condor/run_guarded.py
python3 "$guard" --timeout 1800 -- python3 -B analysis/embedding/legacy/diagnostics/read_purity.py "$PRODUCTION" "$OUT/emb.csv.gz"
python3 "$guard" --timeout 2400 -- python3 -B analysis/embedding/legacy/diagnostics/read_selection.py "$PRODUCTION" "$OUT/selected_diag.csv.gz"
python3 "$guard" --timeout 90 -- python3 -B analysis/embedding/legacy/diagnostics/summarize.py "$OUT"
```

The readers never launch production. They read the 552-unit phase-one sample. The mass-window fraction counts opposite-sign candidates with two matched track IDs in the injected channel. Repeated candidates count separately. Only the injected pair has a truth label, so the result depends on the probe density. The statistical bars use candidate-level Wilson intervals. Never apply this number to fitted data yields.

The selection diagnostic counts each injected mother once after silicon matching. It checks all allowable track pairs, the saved decay tree and the final window. The minimum projected daughter distance uses the truth flight vector and straight lines. It diagnoses changes in the population near the DCA threshold. A causal cut study needs intermediate KFParticle decisions. The two-way decomposition is descriptive and intended for populated bins of this sample.
