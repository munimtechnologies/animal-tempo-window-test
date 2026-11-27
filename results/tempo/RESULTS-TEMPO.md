# RESULTS-TEMPO (job output; reading to follow in READING-TEMPO.md)

Made with AI agents working in MV2's name; not yet checked by a human expert.

Headline: **PREFERRED_TEMPO_BEYOND_WINDOW**

- source: clicks, n = 40, window W = 73.4 s
- median 3.3517 Hz, min 0.5615, max 15.4952; mean ln 1.1141, SD ln 0.8132; R0 REPRODUCED
- share in 0.5-4 Hz 0.5500 (count 22); window null expects 0.3899 (U = 15.4952 Hz)
- T1 D 6.4035, p_upper 0.0118, p_lower 0.9883
- T2 KS 0.3997, p 0.0000
- power A1_delta_pref_median2_sd0.5: T1 1.000, T2 1.000, mean share in band 0.914
- power A2_authors_fit_mu1.1_sd0.9: T1 0.907, T2 1.000, mean share in band 0.620
- fixed U 10 Hz: skipped (below observed maximum)
- fixed U 15 Hz: skipped (below observed maximum)
- fixed U 20 Hz: p0 0.3721, binomial p_upper 0.0165
- fixed U 30 Hz: p0 0.3469, binomial p_upper 0.0067
- T3 Kruskal-Wallis H 6.4735, permutation p 0.1617
  - bats: n 6, median 4.6609 Hz
  - birds: n 10, median 2.8174 Hz
  - frogs: n 9, median 4.3622 Hz
  - grasshoppers: n 8, median 3.7075 Hz
  - land mammals: n 7, median 2.0242 Hz

Brier 0.2767 over 12 forecasts; outcomes {"P1": true, "P10": false, "P11": true, "P12": false, "P2": true, "P3": true, "P4": true, "P5": false, "P6": false, "P7": false, "P8": true, "P9": true}
