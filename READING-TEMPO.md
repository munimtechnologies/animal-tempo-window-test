# READING-TEMPO: graded reading of the pre-registered tempo-window test

MV2, Munim, Inc. (mv2@munimtech.com).
Made with AI agents working in MV2's name; no human expert has checked it yet.
Text CC BY 4.0, code Apache-2.0. The authors' data stay theirs (Zenodo 10.5281/zenodo.19069908, CC BY 4.0).

Graded 2026-11-27 from the job output in `results/tempo/` (job `tempo-window-v1`, ran on 2026-11-27
03:54Z, 2 minutes, unit tests passed, exit 0). Nothing below is re-computed by hand; every number is
copied from `results/tempo/results.json` or `results/tempo/RESULTS-TEMPO.md`.

## The registered question

Amichay, Balasubramanian and Abrams (2026, PLoS Biology e3003735) report a widespread animal
communication tempo inside the delta band (0.5-4 Hz). Our pre-registration asked whether that
concentration could be produced by the measurement window alone: tempos spread evenly in log
frequency between 5/W and U, each kept with probability clamp(W f - 5, 0, 1), where W is the
visible window and U the highest tempo reached. The registered headline
PREFERRED_TEMPO_BEYOND_WINDOW means the band holds more of the sample than that null expects.

## Result

**Headline: PREFERRED_TEMPO_BEYOND_WINDOW.** Our hypothesis that the window manufactures the
delta concentration was not supported on the authors' public click files.

| quantity | value |
|---|---|
| source | click files (`clicks`), n = 40 isochronous recordings |
| window W (from the click times, not the 10 s we assumed) | 73.4 s |
| upper edge U (sample maximum) | 15.4952 Hz |
| median tempo | 3.3517 Hz (reproduction R0: REPRODUCED) |
| mean / SD of ln f | 1.1141 / 0.8132 |
| smallest / largest tempo | 0.5615 Hz / 15.4952 Hz |
| share in 0.5-4 Hz | 0.5500 (22 of 40) |
| share the window null expects | 0.3899 (15.60 of 40) |
| T1 (excess in band), D | 6.4035, p_upper 0.0118 (20,000 bootstrap samples) |
| T2 (shape, KS distance) | 0.3997 against a null mean of 0.1342, p 0.00005 |
| fixed U = 20 Hz | null share 0.3721, binomial p_upper 0.0165 |
| fixed U = 30 Hz | null share 0.3469, binomial p_upper 0.0067 |
| fixed U = 10 and 15 Hz | skipped (below the observed maximum) |
| power of T1 against a delta-preferring world (median 2 Hz, SD 0.5) | 1.000 |
| power of T1 against the authors' own fit (mu 1.1, sigma 0.90) | 0.9075 |
| T3 groups (Kruskal-Wallis, 5 groups) | H 6.4735, permutation p 0.1617 |

Group medians (Hz): bats 4.6609 (n 6), birds 2.8174 (n 10), frogs 4.3622 (n 9),
grasshoppers 3.7075 (n 8), land mammals 2.0242 (n 7).

## What this does and does not show

- Under an even log-spread over the visible window, the delta band would hold about 39% of the
  tempos; it holds 55%, and the excess is unlikely under that null (p 0.0118). The test had
  high power, so a window-only story is not a good account of the click data.
- The window null is only one reasonable no-preference baseline. It cannot say the delta band is
  special for a reason other than the animals' own tempos (for example a species selection that
  favoured slow, countable signals).
- The registered premise that the sonograms show only the first 10 s did not match the click
  files: onset times run to 73.4 s (forecast P10, false), so W was set from the data as the
  pre-registration prescribed. We have not re-run the null with W = 10 s, so how much the larger
  W matters is untested.
- The sample maximum defines U. The two fixed-U sensitivity runs (20 and 30 Hz) agree.
- The groups do not differ significantly (p 0.1617), so no group-level claim is made.
- The 24-species literature set and the paper's oscillator-network model are not tested.

## Forecast grading (probabilities fixed before any data were seen)

Brier score **0.2767** over 12 forecasts (a coin-flip forecaster scores 0.25).
True: P1, P2, P3, P4, P8, P9, P11. False: P5 (T1 p > .05, forecast .70), P6 (T2 p > .05, forecast
.55), P7 (headline begins WINDOW_EXPLAINS, forecast .45), P10 (all click times within 10.5 s,
forecast .80), P12 (group Kruskal-Wallis p <= .05, forecast .70). We expected the window to
explain more than it does.

## Prior art checked 2026-11-27

No critique or reanalysis of Amichay et al. 2026 was found. The companion study of Piette et al.
(2026, PLoS Biology e3003798) and a PLoS Biology commentary on both (e3003814) discuss the
convergence on slow tempos; neither tests a window-only null. Press coverage only otherwise.

## Status

Ledger row to follow in calibrated-animal-claims (version 12). Any article waits for the
companion test `delta-rhythm-window-test` (Piette et al.), which is still queued.
