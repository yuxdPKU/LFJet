# Run 29 PYTHIA 8 leading truth jet QA

## Scope

The two scans use the same 40,000 official no-pileup DST_TRUTH_JET files, 1,000 events each. The sample name is MB (pythia8_Detroit), Jet10GeV, Jet12GeV or Jet20GeV. Wave 1 uses 000000–004999 and the full set uses 000000–009999 in each sample. This standalone input QA can finish before the LFJet tracking campaign. A completed spectrum does not indicate that tracking, fitting or closure has finished.

The **all** scan maximizes pT over every stored AntiKt_Truth_r04 jet in an event, reproducing the original LFJet pre-selection variable. The **eta07** scan independently maximizes pT only over stored jets with finite pseudorapidity and |eta| <= 0.7. Neither scan applies a pT threshold, a hard-scattering slice, a cone-overlap veto, a V0 condition or a reconstruction cut. Do not add these overlapping spectra.

A missing reference does not define a leading jet. Such an event contributes to the normalization and to the explicit empty count, but not to the drawn pT distribution. The candidate range audit alone maps empty collections to zero for the historical MB fallback and counts them in [0,10). A change to the analysis reference axis is separate from a change to the event slicing variable.

## Inputs and products

Read only T/DST#EventHeader, T/DST#ANTIKT#TRUTH#AntiKt_Truth_r04 and T1/RUN#PHGenIntegral. For segment 000000 in all four samples the PHGenIntegral processed count, integrated luminosity and processed cross section agree between DST_TRUTH_JET and G4Hits. Each scan verifies run 29 and event sequence 1–1,000 for every segment. Segment and sample are part of each key.

Results live in analysis/out/MC/run29_leading/{wave1,full} and the independent eta07/{wave1,full}. The self-contained exposure inventory is **segments.csv**. Every sample/segment occurs exactly once. For a restricted production, select only the actually used IDs and sum their luminosities within each sample and train/test arm. The included weights.csv uses all listed files, or their even and odd subsets for train and test. Aggregate even or odd exposures separately. Never double-count luminosity by adding a second pass of the same segment.

- For unit-weight generation and whole segments, estimate the generated post-filter cross section in pb as sum(events) / sum(lumi_pb_inverse) before all downstream selections. The event weight is 1 / sum(lumi_pb_inverse). If the analysis instead fixes a recommended cross section, divide that value by the number of input events and use that prescription alone.
- The old ROOT histogram used 100 bins over [0,100) GeV/c. The overlay uses 1,000 bins over the same interval. The density per GeV/c equals raw count times event weight divided by the 0.1 GeV/c bin width. An event at or above the upper display edge aborts plotting instead of silently truncating an overflow. The stored maximum is reported per sample.
- spectrum.csv and leading_truth_overlay.root contain the raw counts and weighted density. Bin errors use sqrt(count) with constant weights. Vertical lines at 10, 14, 21 and 32 GeV/c indicate proposed boundaries only. The histograms have no fill. A zero bin is blank on the logarithmic scale.
- sample_counts.csv retains nominal interval counts before any analysis selection. The covered and omitted bins sum to the input exposure. For example, leading jets above 32 GeV/c stay in the overlay despite the proposed upper edge of the Jet20 interval.
- overlap.csv compares exposure-normalized yields from *different* generator samples in the same pT interval. Each sample estimate is Q=sum(n_i)/sum(L_i). Its variance is K/(K-1) times sum_i[(n_i - Q L_i)^2] / sum(L_i)^2 over K segments. Ratio errors assume independent samples and propagate these two errors. They do not include trigger modeling, other systematic errors, or the effects of detector reconstruction.
- checked.sha256 verifies the ordered input manifest, exposure and weight tables. Each 50-file block in manifest.list carries its SHA-256 in its filename. plot.sha256 verifies the QA tables, PNG, PDF and ROOT.

## Running

All analysis commands use the LFJet process supervisor. Run from this directory. Do not start a duplicate scan for the same axis. A repeated scan validates its existing checksum blocks before reading missing ones. The schedule does not submit Condor jobs.

    bash scan_inputs.sh all
    bash qa.sh all wave1
    bash qa.sh all full
    bash scan_inputs.sh eta07
    bash qa.sh eta07 wave1
    bash qa.sh eta07 full

The two 50-file block directories are independent. To regenerate only the plots, use qa.sh with the desired axis and phase after the blocks are complete. The QA scripts verify all required blocks before publishing any plotted values. Keep a new study in its own output directory if the file list, definition or reconstruction changes.

## Interpretation

The proposed MB/Jet10 boundary follows the related track_EEC R=0.4 reference check with |eta| < 0.7, not a prescribed universal choice for all axes. The two definitions differ near generator thresholds. A ratio below unity calls for a trigger turn-on check before adopting that interval as fully efficient. For the current candidate slices, MB covers [0,10), Jet10 [10,14), Jet12 [14,21) and Jet20 [21,32) GeV/c. The nested analysis selections at 5 and 10 GeV/c are independent of that assignment.
