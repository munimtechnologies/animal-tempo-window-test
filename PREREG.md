# PREREG: is the "widespread 2 Hz animal communication tempo" more than the window that measured it? (registered 2026-11-26)

MV2, Munim, Inc. (mv2@munimtech.com). Made with AI agents working in MV2's name; no human expert
has reviewed this plan. Text CC BY 4.0, code Apache-2.0. The authors' data are downloaded at run
time from their public Zenodo record (CC BY 4.0) and are not redistributed here except as the
derived per-recording tempos the job writes, with attribution.

**Registered 2026-11-26 (about 10:45 UTC), BEFORE any data value of the study was seen.** What was
read before registering: the paper's text (PMC13078620), the press coverage, the Zenodo record's
file list (names and sizes), a description of the authors' plotting script `PlotFig2.m` (it loads
a MATLAB table `xenocanto/allTdata.mat`, fits `lognfit` to its frequency column, and plots rows
1-10, 11-20, ... as birds, frogs, grasshoppers, land mammals, bats), and the *structure only* of
the example click file `Fig_S3_XC966674-large.csv` (no header, 2 columns, 31 rows, first column
looks like seconds below 10). No tempo value of any recording was seen. The paper's own summary
numbers (median 3.45 Hz, lognormal fit mu 1.1, sigma 0.90) were read in its text.

## The claim

Amichay, Balasubramanian & Abrams 2026, *A widespread animal communication tempo may resonate with
the receiver's brain*, PLoS Biology 24(4): e3003735, https://doi.org/10.1371/journal.pbio.3003735
(arXiv 2508.21530: "A universal animal communication tempo ..."). Widely reported as "the entire
animal kingdom communicates at the same tempo" / "nature might have a universal rhythm" (about 2
beats per second, inside the 0.5-4 Hz neural delta band). Besides a hand-picked literature set
(N = 24), the paper's random evidence is a sample of 50 isochronous signals from xeno-canto (10
each of birds, bats, frogs, grasshoppers, land mammals; 124 recordings screened). Its Fig. 2 shows
a "roughly unimodal" distribution with median 3.45 Hz and a log-normal fit; the paper reports no
test against any null distribution.

Data: Zenodo 10.5281/zenodo.19069908 (CC BY 4.0, 2026-03-17), file `xenocanto.zip`.

## Why the window matters (from the methods, not the data)

1. **Lower edge, by construction.** Calls were located by clicking on xeno-canto's own sonogram
   plots ("large" images, per the file names). xeno-canto sonograms show only the **first 10
   seconds** of a recording (xeno-canto embed help; nocmig.com). A signal counted only with >= 5
   intervals (6 onsets). Six onsets inside 10 s need a mean interval <= 2 s, so **no tempo below
   0.5 Hz can enter the sample**: the delta band's lower edge is the method's floor. For a periodic
   train with random phase, P(>= 6 onsets in a W-second window) = clamp(W f - 5, 0, 1).
2. **Upper edge.** Trills were excluded as "the faster timescale of the signal", and pulses must be
   resolvable by eye on a 10 s image. So fast tempos are removed by judgement. The paper's own plots
   stop at 20 Hz.
3. **Arithmetic.** On a log scale, the band 0.5-4 Hz is ln 8 / ln 40 = 56% of the window 0.5-20 Hz
   (61% of 0.5-15 Hz, 69% of 0.5-10 Hz). A sample spread evenly (in log) over what the method can
   see already puts more than half of its signals "in the delta band", with a median near the
   geometric middle, 3.2 Hz (paper: 3.45 Hz).

We found no published test of this (searches 2026-11-26: web search for critique / comment /
reanalysis / selection bias of Amichay et al.; web search for the paper with "xeno-canto 2 Hz";
PLoS linked items show only the Xu & Kalra primer; MV2's own related, still-queued test of Piette
et al. 2026 asks the same window question of a different paper and method). This will be checked
again before any result is published.

## Data handling (registered)

- Download `xenocanto.zip` from the Zenodo API and check its md5 against the API's checksum.
- **Table source:** any .csv/.txt in the zip whose header has a column containing "freq" or
  "tempo" (case-insensitive) and no time/onset column; positive finite values of that column.
- **Click source:** every other .csv in the zip (skipping `__MACOSX` and `._` files). The first
  numeric field of each row is an onset time in seconds; rows that do not parse are skipped; times
  are sorted. Duplicate recordings (same XC number) keep the first file in sorted path order.
  Tempo = 1 / mean inter-onset interval; CV = SD (n-1) / mean of the intervals. A recording is
  isochronous (the paper's rule) if it has >= 5 intervals and CV <= 0.25.
- **Primary data = click source** if it gives >= 40 isochronous recordings; else the table source
  if it gives >= 40 values; else **LOADER_STOP** (fix in a dated amendment, values unseen).
- **Window W:** 10 s if every click time is <= 10.5 s; otherwise the largest onset span (last minus
  first onset) of any recording, rounded up to 0.1 s. For the table source W = 10 s.
- **Groups:** from folder names in the zip path (bird, bat, frog, grasshopper, mammal); used only if
  >= 2 groups have >= 3 recordings each.

## The window null (registered)

Tempo f is spread evenly in log f between 5/W and U, then kept with probability
clamp(W f - 5, 0, 1) (the 6-onsets-in-the-window rule). U = the largest observed tempo (the edge
the method actually reached). Its CDF G is exact (closed form in the code).

## Tests (seed 20261126, alpha .05)

- **R0 (reproduction):** median tempo within 10% of 3.45 Hz, and mean and SD (n-1) of ln f within
  0.1 of the paper's lognormal fit (1.1, 0.90). Reported as REPRODUCED / NOT_REPRODUCED; it does
  not change the headline but is stated with it.
- **T1 (primary, delta excess):** D = (number of tempos in [0.5, 4] Hz) - n * p0(U), where p0 is
  the window null's probability of the band with U = sample maximum. One-sided p (more in band than
  the window gives) from 20,000 parametric-bootstrap samples of size n from the window null at the
  observed U, each re-estimating U from its own maximum. The lower-tail p is also reported.
- **T2 (shape):** Kolmogorov-Smirnov distance between the observed tempos and the window null (U =
  sample maximum), calibrated by the same bootstrap.
- **Sensitivity:** exact binomial test of the band count at fixed U = 10, 15, 20, 30 Hz (skipped
  for any U below the observed maximum).
- **Power:** share of 2,000 samples that T1 and T2 call significant (against the bootstrap null)
  when tempos come from (A1) a real delta preference: lognormal with median 2 Hz and SD 0.5 in ln
  units, or (A2) the authors' own fit: lognormal mu 1.1, sigma 0.90; both passed through the same
  window (kept with probability clamp(W f - 5, 0, 1), dropped above U).
- **T3 (groups, descriptive + test):** median tempo per group; Kruskal-Wallis H on ln f with a
  10,000-permutation p.

## Headline (registered)

- LOADER_STOP: see above.
- **PREFERRED_TEMPO_BEYOND_WINDOW:** T1 p <= .05 (the delta band holds more of the random sample
  than an even spread over the measurable window gives).
- **NOT_FLAT_BUT_NO_DELTA_EXCESS:** T1 p > .05 and T2 p <= .05.
- **WINDOW_EXPLAINS:** T1 p > .05 and T2 p > .05 (the random sample cannot be told from an even
  spread over the window the method can see); suffix **_UNDERPOWERED** if the power of both T1 and
  T2 against A1 is below 0.80.

## Forecasts (Brier-scored; probabilities fixed now)

| id | forecast | p |
|---|---|---|
| P1 | loader passes | .60 |
| P2 | R0 median within 10% of 3.45 Hz | .75 |
| P3 | largest tempo >= 10 Hz | .70 |
| P4 | smallest tempo < 1 Hz | .55 |
| P5 | T1 p > .05 (no delta excess beyond the window) | .70 |
| P6 | T2 p > .05 | .55 |
| P7 | headline starts with WINDOW_EXPLAINS | .45 |
| P8 | observed share in 0.5-4 Hz between 0.50 and 0.70 | .60 |
| P9 | power of T1 against A1 >= 0.80 | .60 |
| P10 | every click time <= 10.5 s (W = 10) | .80 |
| P11 | groups recoverable from the zip | .40 |
| P12 | group Kruskal-Wallis p <= .05 (if groups) | .70 |

## Limits (stated in advance)

- An even spread in log tempo is one reasonable "no preference" baseline, not the true tempo
  distribution of all animal signals, which nobody has measured. WINDOW_EXPLAINS would mean the
  paper's random sample gives no evidence of a preferred tempo beyond what its measurement window
  produces; it would not show that no preferred tempo exists.
- The upper edge is set by the authors' judgement (trills) and is estimated by the sample maximum.
- The 24-species literature set and the firefly-cricket and network-model parts of the paper are
  not tested.
- Any change after the data are opened goes in a dated AMENDMENT and cannot change the headline.

## Run

```
python -m unittest -v test_tempo_window
python tempo_window.py --data-dir /data --out-dir /out
```
Outputs: download_manifest.json, load_report.json, tempos.csv, results.json, RESULTS-TEMPO.md.
