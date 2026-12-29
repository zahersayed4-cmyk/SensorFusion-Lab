| Condition | Fused RMSE (m) | Radar-only | Camera-only | Paired gain vs radar (95% CI) | Gain vs camera | NEES median/p90 (ideal median 3.4) | NIS (ideal 2) | Continuity | False-track | GOSPA fused/radar/camera (m) | ID switches/run | Purity |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Nominal (all scenarios) | 1.86 ± 0.17 | 3.31 | 4.96 | 44% ± 2 (t=33.5) | 63% | 2.0 / 5.5 | 1.94 | 99.9% | 0.8% | 8.1 / 8.4 / 25.9 | 0.00 | 1.000 |
| Clean (no clutter/miss/dropout) | 1.72 ± 0.15 | 3.00 | 4.75 | 42% ± 1 (t=46.1) | 64% | 1.9 / 5.3 | 1.88 | 99.9% | 0.0% | 4.3 / 7.5 / 25.2 | 0.00 | 1.000 |
| Heavy clutter (4/scan) | 1.97 ± 0.31 | 3.25 | 5.06 | 39% ± 2 (t=32.2) | 61% | 2.0 / 5.7 | 2.37 | 99.9% | 4.0% | 17.5 / 8.5 / 29.2 | 0.07 | 1.000 |
| Heavy dropout (35%) | 2.23 ± 0.26 | 4.06 | 5.33 | 45% ± 2 (t=30.8) | 58% | 2.0 / 5.6 | 1.93 | 99.5% | 0.3% | 7.6 / 21.3 / 26.7 | 0.13 | 1.000 |
| Camera delay 0.6 s (retrodiction) | 2.08 ± 0.19 | 3.31 | 14.53 | 37% ± 2 (t=28.3) | 86% | 1.6 / 4.7 | 1.94 | 99.9% | 0.7% | 8.2 / 8.4 / 56.2 | 0.00 | 1.000 |
| Camera delay 1.2 s (retrodiction) | 2.28 ± 0.20 | 3.31 | 20.68 | 31% ± 2 (t=25.2) | 89% | 1.5 / 4.5 | 1.94 | 99.9% | 0.6% | 7.9 / 8.4 / 56.9 | 0.07 | 1.000 |
| Double sensor noise | 3.59 ± 0.65 | 6.18 | 6.77 | 41% ± 3 (t=25.1) | 47% | 2.5 / 7.2 | 1.92 | 99.7% | 12.2% | 33.4 / 17.5 / 41.0 | 0.20 | 1.000 |
| Camera misregistration +8 m x | 6.99 ± 0.59 | 3.31 | 9.15 | -113% ± 6 (t=-44.3) | 24% | 49.4 / 74.8 | 2.39 | 98.7% | 2.2% | 20.4 / 8.4 / 32.3 | 1.20 | 0.998 |

20 seeds × 3 scenarios × 40 s per condition; metrics exclude an 8 s warm-up and are sampled at fixed 2 Hz with one-to-one track-to-truth matching (60 m cutoff). Paired gain is per run (same seed/scenario), 95% CI, paired t.

### Parameter sensitivity (nominal, 10 seeds)

| Variation | Fused RMSE (m) | NEES median | False-track |
|---|---|---|---|
| IMM q-high 1 | 1.83 | 2.5 | 1.2% |
| IMM q-high 3 (default) | 1.87 | 2.0 | 0.9% |
| IMM q-high 10 | 2.09 | 1.6 | 0.9% |
| IMM q-high 30 | 2.36 | 1.5 | 0.7% |
| Gate chi2 5.99 (95%) | 2.01 | 2.1 | 1.0% |
| Gate chi2 9.21 (99%, default) | 1.87 | 2.0 | 0.9% |
| Gate chi2 13.82 (99.9%) | 1.83 | 1.9 | 0.9% |
| Single-model CV q=2.5 (no IMM) | 1.95 | 1.8 | 0.9% |
