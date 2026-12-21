# Run 28 tracking control

Run one arm with a fresh run tag and one to 100 events. The command uses the project process supervisor.

    bash run_timing.sh check01 16 nominal
    bash run_timing.sh check01 16 finder

The baseline is the verified Run 28 production macro, stopped after track association. All arms read the same four Jet12GeV segment 000000 DSTs in order and set RANDOMSEED to 314159 before detector setup. The chains retain G4 truth and all recorded target decays. There is no jet, kinematic, or daughter acceptance requirement in these counters.

| Arm | Streaming | Triggered finder | SAMPA bias (ns) |
| --- | --- | --- | --- |
| nominal | true | false | −65 |
| finder | true | true | −65 |
| nonstream | false | true | −65 |
| sampa | true | false | 0 |

The finder arm changes just one line in a private copy of the installed Trkr_Reco.C. The nonstream arm flips a single global flag that affects readout and matching as well as the finder. The sampa arm overrides the Acts geometry bias only. It leaves the non-distorted MC finder at t0 = 0.8 ADC samples. Do not interpret the bias as the finder t0.

Events are paired by event number, truth z, silicon seeds and recorded V0 daughter count. Counts are taken at the end of tracking and truth matching. Track map size includes tracks without matched silicon. These controls are insufficient to determine the change in the final V0 efficiency. The large-|z| group uses truth z as a diagnostic. The actual crossing finder tests the reconstructed candidate and allows at most 20 cm from the configured collision z in streaming mode.

The unmodified production macro is at LFJet/macro/Fun4All_LF_jet_sim.C. Release new.5 rootmacros uses G4_TrkrVariables.C line 224, GlobalVariables.C lines 86 and 94, Trkr_Reco.C line 552, and G4_RunSettings.C cases 28 and 29. See TpcCrossingFinder.cc near lines 947 and 1008, and the installed TpcCrossingFinder.h defaults. PPG-16 geometric_acceptance/simulation/Fun4All_HFG_MBonly_polyseed.C lines 284, 288 and 373 provide a separate reference.

All outputs are under analysis/out/MC/run28_controls/timing/. Use the timing.csv rows, which flush event-by-event. Each arm has a distinct private work directory. Only fully written and identity-checked common prefixes can enter the comparison. A partial diagnostic ROOT file cannot be used in a physics measurement.

The independent hits_by_truth_z.cc control reads three raw G4 hit containers and uses event IDs to retrieve truth z from the segment truth jet file. The standalone compile options after new.5 setup are -std=c++17 -I"$OFFLINE_MAIN/include" -L"$OFFLINE_MAIN/lib" $(root-config --cflags) hits_by_truth_z.cc -lphg4hit -lg4dst -lffaobjects -lphool $(root-config --libs). Its positional arguments are G4Hits ROOT, truth ROOT and an unused output CSV path. Use run_guarded.py for each compile and execution.

New runs use the production marker in `<sample>/manifests/<segment:06d>.json` or its legacy single-segment equivalent. The historical input macro is `config_check/original.C`, verified against the production digest. Existing Jet12 control records remain in `analysis/out/MC/run28_controls/Jet12GeV_000000_20261215/`.

When both individual marker paths are absent, the controls read the selected record from `<sample>/merge/segments.jsonl`. The recorded single-segment identity and code digest are still checked.
