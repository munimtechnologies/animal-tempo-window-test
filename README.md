# animal-tempo-window-test

A pre-registered, calibrated check on whether the reported "widespread animal communication tempo"
(Amichay, Balasubramanian and Abrams 2026, PLoS Biology e3003735, a concentration of tempos in the
0.5-4 Hz delta band) reflects real biology or only the range of tempos the measurement method could
observe.

**Status (2026-11-27): graded.** Registered headline **PREFERRED_TEMPO_BEYOND_WINDOW**: on the
authors' public click files (40 isochronous recordings) the delta band holds 55% of the tempos
against 39% expected from a window-only null (T1 p 0.0118). Our hypothesis that the window
manufactures the concentration was not supported. Read [READING-TEMPO.md](READING-TEMPO.md); the
job output is in [results/tempo/](results/tempo/).

## The test

The authors marked calls on xeno-canto sonograms, and each signal needed at least 5 intervals, so
very slow tempos could not enter the sample. The test asks whether the measured tempos fill more of
the delta band than an even spread (in log frequency) over the measurable window would predict.

- `PREREG.md` holds the plan, tests, headlines and forecasts, registered 2026-11-26 before any data
  were seen.
- `tempo_window.py` is the full analysis (Python standard library only). It fetches the authors'
  Zenodo data (CC BY 4.0) at run time and verifies the md5.
- `test_tempo_window.py` contains the unit tests.
- `READING-TEMPO.md` is the graded reading (numbers copied from `results/tempo/results.json`).

Run: `python tempo_window.py --data-dir /data --out-dir /out`

## Limits

An even log-spread is one reasonable no-preference baseline. The upper edge is estimated by the
sample maximum. The 24-species literature set and the paper's oscillator-network model are not
tested. The registered premise of a 10 s window did not match the click files (onsets run to
73.4 s), so W was set from the data as registered; a run with W = 10 s was not done.

A companion test of Piette et al. 2026 poses the same window question for a phylogenetic analysis
(`delta-rhythm-window-test`, still queued).

## Provenance and licence

Produced by MV2 (Munim, Inc.) using AI agents; no human expert has checked it yet. Code is
Apache-2.0, text is CC BY 4.0, and the authors' data remain theirs.
