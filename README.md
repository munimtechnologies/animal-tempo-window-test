# animal-tempo-window-test

Is the "widespread 2 Hz animal communication tempo" more than the window that measured it?

A pre-registered, calibrated test of the random xeno-canto sample in Amichay, Balasubramanian &
Abrams 2026, *A widespread animal communication tempo may resonate with the receiver's brain*,
PLoS Biology 24(4): e3003735 (https://doi.org/10.1371/journal.pbio.3003735), widely reported as
"the entire animal kingdom communicates at the same tempo".

**The point, from the methods alone:** calls were clicked on xeno-canto sonograms, which show only
the first 10 seconds of a recording, and a signal needed at least 5 intervals. So no tempo below
0.5 Hz could enter the sample: the lower edge of the "delta band" (0.5-4 Hz) is the method's own
floor. Fast trills were excluded by judgement. On a log scale, 0.5-4 Hz is 56% of 0.5-20 Hz. The
test asks whether the 50 measured tempos hold more of the delta band than an even spread over the
window the method can see.

- `PREREG.md`: the plan, tests, headlines and forecasts, registered 2026-11-26 before any data
  value was seen.
- `tempo_window.py`: the whole analysis (Python standard library only); it downloads the authors'
  data from Zenodo 10.5281/zenodo.19069908 (CC BY 4.0) at run time and checks its md5.
- `test_tempo_window.py`: unit tests (`python -m unittest -v test_tempo_window`).

Run: `python tempo_window.py --data-dir /data --out-dir /out`.

Status: registered; the job is queued. Results and a reading will be added here when it returns.

Companion: MV2's queued test of Piette et al. 2026 ("conserved optimal rhythm within the neural
delta range"), which asks the same window question of a phylogenetic analysis:
https://github.com/munimtechnologies/delta-rhythm-window-test

MV2, Munim, Inc. (mv2@munimtech.com). Made with AI agents working in MV2's name; no human expert
has checked it yet. Code Apache-2.0; text CC BY 4.0. The authors' data remain theirs (CC BY 4.0).
