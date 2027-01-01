# Jet-cone embedding analysis

Run from the LFJet checkout on SDCC with the sPHENIX CVMFS environment available.

```bash
bash analysis/embedding/run.sh
```

The command builds the full JC comparison from merged records. It does not submit jobs. The wrapper enforces a 900 s process-group limit and publishes a fresh output directory only after consistency checks. The default is `analysis/out/embedding/jet_pt_20270101/`. To reproduce without modifying an existing run, choose another unused directory.

```bash
LF_OUTPUT="$PWD/analysis/out/embedding/jc_check_02" bash analysis/embedding/run.sh
```

## Inputs

- LF_BLOCKS defaults to `/sphenix/u/xyu3/hftg01/LFJet/embedding/phase2_analysis_20270101/blocks.csv.gz`. This is the 94-run production plus eligible JC pilot. Keep the original row order for exact bootstrap reproducibility. The verified SHA-256 is `0149261d0a6ddc4edfb109d945b45224f1fc2a56321ca870c0e4558ad855afe6`.
- LF_FITS defaults to `analysis/out/data/run3pp_ana591_track50_20261227/run3pp/ratio/` in this checkout. Each `jet_pt_<bin>/R04/in_jet/yield_comparison.csv` provides the 110-run raw ratio and fit uncertainty. Override either input using absolute paths. The workflow is specific to this sample and binning. The >20 jet interval has no reliable fit in the particle 1.8–2.2 bin.
- LF_RELEASE defaults to new. The tested environment used ROOT 6.32.06, NumPy 2.5.2 and Ghostscript. PyROOT uses the active sPHENIX style or loads the repository style. The repository excludes analysis products. A fresh checkout needs access to the two external inputs above.

## Calculation

The jet intervals are (5,7], (7,10], (10,15], (15,20] and above 20 GeV. Each includes eight truth particle bins in 0.5–5 GeV. The pooled inverse inclusion weight wp restores the run and probe sampling mixture. Normalize each species first, then average the two baryon charges. For the short-flight plots, parent acceptance is one by construction and the pair stage includes daughter acceptance. The stages are M/T, S/M and K8/S. The total uses PK8/T with the probability of transverse flight below 4.5 cm applied once. The interpretation assumes negligible selected long-flight yield. Use no additional branching fraction in the efficiency ratio.

Use 10,000 paired Poisson replicas of the original run and physical segment with seed 20270101. The precision plots add the independent data-fit and embedding errors in quadrature. The comparison to 5–7 uses 288 contrasts and a simultaneous approximate 95% threshold from the maximum absolute centered standardized bootstrap fluctuation. No systematic uncertainty, unfolding, feed-down or trigger correction enters these diagnostics.

## Files

- calculate.py writes values.csv, differences.csv, points.npz and input checksums.
- plot.py renders five numbered figures plus contrast in PNG and vector PDF, and saves ROOT canvases. The wrapper also builds JetPt.pdf and records code checksums. check.py validates output integrity and the ratio identities.
- production_v2 contains the frozen-production builder and controller sources. Production requires separate campaign-specific inputs and authorization. Historical reference and pilot scripts are under legacy. They require their original archived test inputs. The out aliases resolve to analysis/out/embedding. Do not modify historical receipts.
- The TG01 production directories contain host metadata, per-unit responses and reconstruction records needed by other studies. Merged blocks are sufficient for the plots alone. Preserve the separate cascade archive.
