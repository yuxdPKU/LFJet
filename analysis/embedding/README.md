# LFJet jet-cone embedding

## Reproduce the plots on SDCC

Start in the LFJet checkout. The default is a read-only analysis of 94 per-run ROOT files with no Condor submission. The standard working directory is /sphenix/user/xyu3/LFJet. Use a fresh output name for every replay.

```bash
LF_OUTPUT="$PWD/analysis/out/embedding/jc_replay_01" bash analysis/embedding/run.sh
```

The wrapper uses guard.py with a 900-second deadline. It sets up the sPHENIX release, runs calculate.py (including prepare.py in memory), calls plot.py, checks the ROOT data and plots with check.py, and publishes only validated outputs. It rejects existing output paths. Tested with LF_RELEASE=new, Python, NumPy 2.5.2, uproot 5.7.5, ROOT 6.32.06 and Ghostscript. Do not use Python optimization flags that disable assertions.

| Variable | Default |
|---|---|
| LF_ROOTS | /sphenix/u/xyu3/hftg01/LFJet/embedding/phase2_analysis_20270101/root, directly containing 94 responses_*.root files |
| LF_FITS | analysis/out/data/run3pp_ana591_track50_20261227/run3pp/ratio |
| LF_OUTPUT | analysis/out/embedding/jet_pt_root_20270101 |
| LF_EXPORT_CSV | Unset. Set to 1 only for optional values and differences exports. |

Overrides for paths should be absolute. A fresh checkout needs access to the input datasets. Only the data error comparison uses five external 110-run fit tables at jet_pt_<bin>/R04/in_jet/yield_comparison.csv. The embedding calculation does not read blocks.csv.gz, per-run CSVs, pilot CSVs or previous efficiency results. The TG01 files already include pilot and weights. The old GPFS path is a compatibility link only.

## Generation rules

One run produces one responses_<run>.root, with all five jet intervals in one file. Never write separate high-jet files. Keep all valid trials including misses. Use the same configured releases, definitions and run roster as the frozen campaign. Use a fresh destination for changed inputs. Store per-run inputs on TG01. Store derived plots and efficiency summaries under analysis/out/embedding. Neither dataset belongs in Git.

Run the following only when rebuilding inputs. Choose one route. Rebuild directly from production units into a fresh TG01 directory. The historical --from-root option is for single-tree inputs only. Do not run it on the current three-tree files. The optional --run 80893 selects a smoke test. The default builds all runs.

```bash
source /opt/sphenix/core/bin/sphenix_setup.sh -n new
export D=/sphenix/u/xyu3/hftg01/LFJet/embedding
src="$PWD/analysis/embedding"
dest="$D/phase2_analysis_20270101"
python3 "$src/guard.py" 43200 python3 -B "$src/merge.py" --output "$dest/direct_rebuild"
```

merge.py reads frozen jobs, host manifests and completed response units from lfp2_20261231_r1 and lfp2_20261231_gt20jc under D for a direct rebuild. Both routes use jc1280_20261231_v1 for pilot truth, response and pool records and analysis/out/embedding/lfp2_20261231_{r1,gt20jc} for design.json and prob.json. Keep the pilot compatibility link. Each run is written to a partial file and reopened before publication. The all-run manifest records counts, sizes and SHA-256 checksums. These upstream inputs are needed only for rebuilding per-run ROOT files.

## ROOT schema

The responses TTree has the original 35 columns plus source. Each row represents one probe hypothesis evaluated in one reconstruction. A control reuses the original host and probe truth. It is not an additional injection. Use control==0 for the signal efficiency. Within the formal production the unique key is (run,event,task,control). The separate JC pilot is stored in the pilot tree only.

| Fields | Meaning |
|---|---|
| run, event, segment, unit, slot, batch, psu | Host ID and reconstruction bookkeeping. Preserve the run and physical segment when resampling. |
| source, jetbin, jetpt, gt10 | 0 = r1, 1 = gt20jc. Jet bins 0 through 4 are (5,7], (7,10], (10,15], (15,20], >20 GeV/c. The final bin has JC only. |
| task, control | KS, L or AL combined with JC, PCp or PCm. Control 1 denotes the paired data-only reconstruction. |
| pt, ptbin, eta, dr, Lxy, Pshort | Truth particle momentum, truth bin, pseudorapidity, cone-axis distance, transverse flight in cm and short-flight probability. |
| w | Formal inverse sampling weight. The pooled pilot calculation recomputes wp in the block builder. |
| T, M, S, K | Trial, matched daughter pair, silicon pair, selected matched candidate. K can include reconstructed guards. For central K8 require K==1 and 1<=recobin<=8. |
| recobin, fit_mass, recopt, mass | Preferred linked candidate bin, fit-range flag, reconstructed momentum and mass. Empty numbers are NaN. A bin of -1 indicates missing or outside the stored bins. Check K for final acceptance. |
| KFP, common, amb | Independent KFParticle kinematic reference match, common track pair and ambiguous track matching flags. |
| ids, selected, ref, linked, residuals | Serialized pair lists, candidate links and residuals retained as strings. Use a safe literal parser for pair tuples and JSON for linked and residuals. |

Momentum edges are 0.3, 0.5, 0.8, 1.1, 1.4, 1.8, 2.2, 3, 4, 5, 6. Bins 0 and 9 are guards. Main production has only truth bins 1–8. The file stores matched response summaries, not all mass candidates before cone selection.


- **responses** contains 3,123,840 rows across 94 files, half injected and half control, from 391,520 distinct formal hosts. The original 36 branches are unchanged.
- **pilot** has the same original fields with order in place of source. Keep its original ordering for paired resampling. Of 3,840 pilot injections only 3,072 central JC trials enter the plots. Controls and guards remain available for checks.
- **weights** stores jetbin, ptbin, task, wf and wp. Join on run from the filename and the three bin/task keys. With N eligible hosts, h pilot hosts, n formal hosts and p the marginal task and bin assignment probability, wf = (N-h)/(np). The JC pooled weight wp = N/(np+h/10). For PC the pilot term in the denominator is zero. Use wp once. Do not multiply by w again.

Example from the LFJet checkout in ROOT

```cpp
TChain t("responses");
t.Add("/sphenix/u/xyu3/hftg01/LFJet/embedding/phase2_analysis_20270101/root/responses_*.root");
t.GetEntries("control==0");
t.Draw("pt","control==0 && jetbin==4 && K && recobin>=1 && recobin<=8");
```

This counts probes. Use the weighted analysis for efficiencies.

## Analysis and output

prepare.py validates the three trees, pairs controls and injections and builds weighted sums in memory. calculate.py uses four jet intervals plus JC overflow and eight truth bins. It normalizes the charges separately before averaging. Parent acceptance is unity by generation. The short-flight stages are M/T, S/M and K8/S. Total efficiency is sum(wp Pshort K8)/sum(wp), assuming negligible selected long flights. No branching fraction is applied here. The efficiency ratio uses the kaon total divided by the mean of the two baryon totals.

The 10,000 Poisson replicas use seed 20270101 and share run–segment multipliers. The statistical comparison combines the data and embedding relative errors in quadrature. The >20 jet interval lacks a reliable 1.8–2.2 GeV particle fit. The 288 contrasts against 5–7 GeV use a simultaneous 95% threshold from the maximum absolute centered standardized bootstrap fluctuation.

- efficiencies.root contains efficiencies (40 cells, jetbin 0–4, ptbin 1–8, efficiencies and errors as fractions) and differences (288 rows).
- plot.py reads these TTrees directly. jet_bins.root stores six canvases. JetPt.pdf combines pages 14–18. Each page and the supplemental contrast are available as PNG and vector PDF.
- inputs.json records input checksums and sampling settings. code.sha256 identifies the analysis scripts.

production_v2 contains separate production utilities. Historical scripts remain on the server under archive/embedding/legacy and are deliberately untracked. The out alias points to analysis/out/embedding. The cascade archive and other studies are independent.

## Particle momentum correction

After running the efficiency workflow with its default output directory, use `bash analysis/embedding/run_momentum.sh` from the LFJet checkout. See [matrix conventions and limitations](MOMENTUM.md). Keep the eight-bin full response for JC. Its column sums already include the efficiency. This baseline precedes secondary subtraction. The next step applies the direct Xi correction.

[High-side feed-in](upper_guard/README.md) is a separate systematic study. The formal truth bins stop at 5 GeV/c. The three-tree inputs also retain exploratory pilot probes above 5. They are too sparse to determine the inward response alone. Keep the signed sensitivity variations outside the nominal solve. Neither the observed shift nor its conditional spread is a finalized systematic uncertainty.

## Direct Xi correction and momentum comparison

Run `bash analysis/embedding/run_xi_v1.sh` from the LFJet checkout after the pre-subtraction step. The default reference is `analysis/out/embedding/momentum_20270101`. For another matching snapshot, set LF_MOMENTUM to its absolute path and use the corresponding LF_FITS. Set LF_XI_OUTPUT to a fresh absolute directory for a replay. Example:

```bash
LF_XI_OUTPUT="$PWD/analysis/out/embedding/xi_replay_01" bash analysis/embedding/run_xi_v1.sh
```

The wrapper verifies the frozen XiFeedDown_v1 release and replays the prompt-only solve using the saved response draws. It requires identical baseline yield and response tables. See [the v1 prescription](XI_V1.md) for the diagonal approximation, residual assumptions and conditional covariances. Keep the original momentum results unchanged.

In the Xi output, JC_momentum.png and JC_momentum.pdf show raw, efficiency and branching corrected, unfolded and branching corrected, and direct-Xi-corrected ratios. For each species the efficiency-only and unfolded calculations are alternatives applied to fitted yields. Apply both/hC exactly once to the combined baryon yield after the prompt-only solve. Kaons are unchanged. Form inclusive (5,20] from the four sums of corrected yields, excluding jets above 20. Retain UE. Only three series are shown for >20. No factor is extrapolated to PC. Offsets within a bin are for visibility. Bars are statistical with C held fixed. Read C_given_yields separately from JC_Xi_v1.root or JC_Xi_v1.csv. Do not add it in quadrature without cross-covariance. Momentum.pdf also includes the original conditional migration matrices.
