# Same-event daughter associations in Run 28 V2

This study checks if the presence of a truth-to-reco link for one V⁰ predicts the presence of a link for another V⁰ in the same event. A link means at least one daughter has an explicit association to any reco track before applying the cluster threshold. Empty means both daughters have explicit unmatched rows. Neither status measures the size of the fitted-track container.

Run these scripts from the server analysis/tracking_efficiency/event_links directory. Each launches a single supervised foreground process using the LFJet guard, with no batch submissions.

```bash
bash run_events.sh scan_events
bash run_events.sh scan_accepted
bash summarize.sh
```

The five input samples and their 59,978 segments are fixed by preliminary_20261215. Results are under analysis/out/MC/preliminary_20261215/eta11/tracking_efficiency/event_links. Completed sample scans carry checksums and can be reused. An independent rerun of the summary compares all three CSVs against the published ones.

## Full, unsliced event audit

scan_events.cc reads each sample’s merged TrackTruthMatches tree, follows LFJetSegments, and deduplicates by (sample, run, segment, event, truth daughter ID). All target V⁰ decays have two distinct daughter IDs. At least four recorded daughter IDs indicate at least two recorded target mothers. This check includes every such event, regardless of origin, momentum, jet, cone and daughter acceptance. No MC cross-section weight is applied.

summary/event_periodicity.csv contains events with one or more recorded mothers, and the subset multi containing two or more. The four_samples_unsliced group pools counts from MB and Jet5, Jet12, Jet20. Jet8 is separate. Event IDs run from 1 through 1000. Use event_range (1–200 versus 201–1000). The literal 0–199 versus 200–999 split is included only for comparison. The row modulo check uses each event’s first raw association row. The within-segment modulo check uses the ordinal among events with recorded decays. Neither ordinal replaces the event ID.

summary/segment_check.csv shows Pearson correlation at lag one of the no-link fraction in multi-mother events across adjacent segment numbers. Pairs spanning a missing segment are excluded. The zero-positive check counts entire segments in which no recorded daughter has any track link.

## Stitched, accepted-mother audit

scan_accepted.cc joins the same event records with frozen V2 match files. It uses the original leading truth jet slices and prompt charged-decay denominator A. The allowed mother pT bins use the V2 strict edges. Both daughters and the mother satisfy |η| < 1.1. A probe in the JC uses the V2 truth reference jet above 5 GeV/c and the original perpendicular-cone veto. The companion is never required to be in the same cone. All associations are evaluated before the >15 cluster threshold. M is retained separately for cross-checks.

summary/companion_summary.csv counts probes. A single physical event can contribute several probes. Samples are given individually, plus raw counts and cross-section weighted sums for the four nominal samples. Individual Jet8 results are for QA. The two populations of companion probes use different definitions.

- all_recorded includes all other complete charged mothers recorded in the original truth-to-track map.
- other_accepted includes other prompt mothers of any of the three species passing the inclusive A definition in any of the eight pT bins.
- exactly_two_accepted requires exactly two accepted mothers in the event. For the subset accepted,any,all both serve as probes. Each event contributes twice. The off-diagonal counts must be equal and each diagonal count must be even before weighting.

The columns empty_alone and linked_alone denote probes with no eligible companion. They are excluded from the four conditional fractions. The other four columns group probes by their own status (empty, linked) and the status of all companions (other_empty or other_linked for at least one link). No track ID is required to be distinct across different mothers in this link-presence test. The V2 pair selection still requires two distinct IDs within a selected mother.

summarize_events.cc checks 420 reference rows against V2's tracking_efficiency/diagnostics/pair_summary.csv, including A, empty probes and M, for the inclusive and JC regions. Treat the observed association as a same-event diagnostic. It cannot alone distinguish an empty track container from alignment, timing, unavailable cluster links, or a detector or reconstruction selection shared by the two mothers.
