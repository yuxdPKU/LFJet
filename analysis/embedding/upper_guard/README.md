# JC upper-boundary variation only

Keep the 8 by 8 central result from run_momentum.sh. Run from LFJet with the absolute output directory of that analysis. Uses the same 110-run matched data, the 94 embedding ROOT files, and the Run 29 joint_JC.csv prepared by the cone study. Set LF_JOINT to override that last input. The transfer uses only the II (inside both cones) primary entries. No radial correction is made.

```bash
bash analysis/embedding/upper_guard/run.sh "$PWD/analysis/out/embedding/momentum_20270101"
```

For a numerical replay without a new mass scan, set LF_GUARD_INPUTS to the absolute location of the matching k.csv, b.csv and upperrow.csv. Use a consistent snapshot. Outputs go into a new guard_check directory. Never overwrite nominal results.

## Data and response

The 110-run matched-data scan reused the LFJet visitor, reference jet, JC, silicon, BC0 and fit ranges. An unbinned extended Gaussian plus quadratic Bernstein fit gives 353.86 ± 22.10 kaons and 25.65 ± 8.44 combined baryons for reco 5–6 GeV/c (inclusive fit). See tail_fits.csv for the 4–5 replay, 5–6 control and higher ranges. The free fits to several small baryon samples select unphysical narrow peaks even with acceptable fit status. The reference test fixes their signal and background shapes to the inclusive 5–6 fit and refits yields in the first four jet intervals. Results need not sum exactly to the inclusive estimate. See shared.csv. Varying the shape to that from 4–5 reverses the shift. Above 20 GeV/c only one candidate of each species is present in the control. The reference uses a Run 29 external-to-diagonal normalization in that jet slice only. It overpredicts the observed kaon control count. Replacing the fitted control by zero or one for both species gives inclusive ratios 0.16182 and 0.16129. Neither is a confidence bound.

Embedding provides the original central response A and its extra row g for truth in 0.5–5 reconstructed in 5–6. The direct pilot has 384 short-decay injections in 5–6, 17 reconstructed there and zero migrating to 4–5. It lacks the >20 jet interval. This zero is not a migration estimate. The main sample has 13 unweighted upward migrations into 5–6 across the five jet bins.

Run 29 comes from the closure team's joint_JC.csv, stitched MB and Jet10/12/20 on the same reconstructed jet axis. Use primary (source 0), truth and reco inside the cone (II). Bin 9 is 5–6 and bin 10 is above 6. There are 82 + 4 kaons and 7 + 0 baryons migrating from these truth bins into 4–5. Use all recorded higher truth momenta, including rare jumps into lower reco bins. Never add a second outgoing correction. In the weighted incoming baryon sample the effective count is approximately 3.34 using summed cell event variances. Zeros cannot exclude unseen migrations.

## Calculation

For each species let x denote the eight charged-channel truth yields and h the selected signal with truth above 5 and reco 5–6. Let t be the Run 29 selected yield vector from truth above 5 into each central reco bin, divided by the corresponding selected yield in reco 5–6. Calculate t separately by jet interval for kaons. Pool the baryon transfer across jet intervals because 5–7 and 7–10 have no observed baryon migration into 4–5. Transfer of this MC shape to the data is an assumption.

    y_central = A x + t h
    y_control = g x + h

Solve the augmented system and constrain a negative external normalization to zero in stress tests. The last unknown is a control yield, not a ninth truth cross section. Divide by the original charged branching fractions once and sum species yields before the ratio. For the >20 fallback set h proportional to A[8,8] x[8] using the Run 29 selected external control to central diagonal ratio (one-based indices). The reference test predicts 65.47 kaons and 2.33 baryons entering the 4–5 reco bin. The ratio changes from 0.165305 to 0.161186. The shift is −0.004119, about 0.054 times the original statistical error. The 15–20 jet slice is especially sensitive because the 4–5 fitted baryon yield is only 2.03 ± 1.74.

## Uncertainty and limits

sensitivity.csv resamples the upper-edge component only. There are 10,000 draws. Use moment-matched positive gamma fluctuations of nonempty MC cells using the weighted sums and event variances, fixing empty cells at zero. Share the pooled baryon transfer across jet bins. Independently fluctuate kaon control fits and apply candidate-level Poisson weights to the baryon control with fixed shape. Keep the original data and embedding matrices fixed. The resulting conditional standard deviation of 0.01185 excludes shape uncertainty, sparse unseen tails, inter-cell MC covariance, primary-to-inclusive differences, uncertainty in g and detector transfer. It is neither the full measurement uncertainty nor a new systematic assignment. scenarios.csv lists signed changes for 12 cases. The unweighted and all-source alternatives are stress tests only. A dedicated high-truth-momentum embedding sample with usable selected inward counts would be needed before replacing the nominal response.
