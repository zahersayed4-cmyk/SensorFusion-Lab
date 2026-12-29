# SensorFusion Lab

Interactive simulation of **asynchronous radar + camera-derived position
sensor fusion** for multi-target tracking: per-track IMM Kalman filters,
Mahalanobis gating, Hungarian optimal data association, retrodiction for
delayed measurements, and explicit time-based track management — measured
against radar-only and camera-only baselines running the same code, with
reproducible Monte Carlo results.

**Live demo: pending verification.** This repository is published, but the
Pages site and live link are not yet enabled and verified, so no live link
is claimed here yet. Run it locally in under five minutes — see
"Run it" below. CI is configured but has **not yet run**; it will only be
called green after the first push actually passes.

![Illustrative diagram of SensorFusion Lab, crowded scenario (generated, not a browser screenshot)](docs/screenshot.svg)

> Simulation only, and the numbers below are an **optimistic upper bound**:
> synthetic Gaussian sensors, co-located, perfectly registered unless a
> condition says otherwise, hand-chosen parameters. This is a personal
> student project, built on my own initiative beside my Media Technology
> and AI studies at Linköping University. It is not affiliated with Saab
> or any company, uses no real sensor data, contains no machine-learning
> model, and makes no claim about real-world tracking performance,
> clients, or revenue. Nothing in it is designed for weapon guidance or
> targeting.

## Why this project

SimTrack 3D covered one simulated radar; VisionTrack one camera with
motion-blob detection. SensorFusion Lab is the measurable next step: **two
unsynchronised sensors fused into one track picture**, with the fusion gain
quantified against single-sensor baselines instead of asserted.

| Capability | SimTrack 3D | VisionTrack | SensorFusion Lab |
|---|---|---|---|
| Sensors | 1 simulated radar | 1 camera | Radar 2 Hz + camera-derived position 5 Hz, unsynchronised |
| Association | Sweep detections to tracks | Blob to track | Gated Hungarian optimal assignment, both sensors |
| Clutter / false tracks | Misses only | Background blobs | Poisson clutter, false-track rate + GOSPA measured |
| Track management | Basic | Motion proof + expiry | Initiate / confirm (5 hits, ≥2 s) / coast / time-based delete / merge |
| Baseline comparison | None | None | Radar-only and camera-only trackers in parallel, same code |
| Evaluation | None | Synthetic-scene metrics | Seeded Monte Carlo, NEES/NIS, GOSPA, ID switches, paired CI |

## What is implemented (and where)

- **Multiple manoeuvring targets** — 4–8 targets, constant-velocity truth
  with optional sinusoidal perpendicular manoeuvre (`src/sim.js`, `SCENARIOS`).
- **Asynchronous sensors** — radar 2 Hz, camera-derived position 5 Hz, offset
  clocks; tracks predict to every measurement timestamp (`fireSensor`).
- **IMM filtering** — two constant-velocity models (calm q=0.15, manoeuvre
  q=3 m²/s³, self-transition 0.92) mixed per track (`predictTrackTo`,
  `immUpdate`). Added after review showed single-model NEES inconsistency
  (v1: mean NEES 10.6 nominal, 25 clean, 61.7 heavy clutter vs ideal 4).
- **Hungarian association** — gated Mahalanobis costs (χ²=9.21) with dummy
  rows/columns priced at the gate (`hungarian`, `processScanInternal`).
  A step toward JPDA/MHT, not a replacement for them.
- **Retrodiction for delay** — delayed/out-of-order camera scans roll the
  tracker back to a buffered snapshot, insert at their true timestamp and
  re-filter the buffered scans (6 s buffer), instead of covariance
  inflation. NIS stays ≈1.94 at 1.2 s delay (v1 inflation gave 1.14).
- **Time-based track management, equal for every tracker** — confirmation
  needs 5 hits spanning ≥2 s; deletion after 2.5 s (confirmed) or 1.0 s
  (tentative) without an update; tracks leaving the area are deleted.
  Rules in seconds, not scans, so the fused tracker's 7 scans/s cannot
  confirm or delete faster than the 2 scans/s radar baseline (a v1 bias).
- **Clutter and false tracks** — Poisson uniform false measurements;
  initiation inhibited within 25 m of a confirmed track; duplicate merge.
- **Baselines** — radar-only and camera-only tracker instances reusing
  exactly the same association/filtering/management code. The camera-only
  baseline isolates fusion value from update-rate value.

## Model and maths

**Frames and units.** One 2D Cartesian world frame, metres and seconds,
both sensors co-located at the origin, area 1000 × 640 m. Registration
error is zero except in the misregistration condition (+8 m camera bias,
which fusion handles badly — see results; that failure is the point).

**Truth.** Position/velocity per target; manoeuvring targets add
perpendicular sinusoidal acceleration (≤0.7 m/s², 0.35 rad/s).

**Radar (2 Hz).** Range/bearing, σ_ρ=6 m, σ_θ=0.012 rad, converted to
Cartesian with Jacobian covariance R = J diag(σ_ρ², σ_θ²) Jᵀ.

**Camera-derived position (5 Hz).** Cartesian position directly,
anisotropic σ_x=3.2 m, σ_y=5.5 m — i.e. an already-projected ground-plane
position report, not raw image bearings. Blind inside the occlusion
rectangle in the dropout scenario. Clock offset 0.1 s from radar.

**Filter.** IMM over CV models as above; Joseph covariance form,
symmetrisation, new-track velocity σ=30 m/s.

**Metrics.** Sampled at fixed 2 Hz for every tracker after an **8 s
warm-up** (stated beside every headline number), one-to-one
track-to-truth matching within 60 m — one truth never credits two tracks.
A *false track* is a confirmed track matched to no truth at a sample; a
*duplicate* is a second confirmed track near an already-matched truth and
counts as false under one-to-one matching. Reported: RMSE, paired gain
with 95% CI and paired t, continuity, false-track rate, GOSPA (c=60 m,
p=2, α=2; localisation + false + missed in one number), identity switches
per run, track purity, NIS (ideal mean 2) and NEES median/p90 (ideal
median ≈3.4 for 4 dof; the mean is dominated by rare identity/velocity
mismatch samples, so median/p90 are the honest summary).

**Randomness.** Seeded mulberry32; the same seed reproduces the same
metrics on the same JS engine/version. Cross-engine bit-identity is not
claimed.

## Results (reproducible, 8 s warm-up excluded)

Generated by `node scripts/montecarlo.js` running the identical core
headlessly. Diagnostic numbers from a synthetic upper-bound setup — not a
performance claim.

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

Mean step time ≈0.10 ms on the development machine (20 Hz step, three
trackers; machine-dependent, kept out of the generated table).

### Reading the results honestly

- Nominal paired gain vs radar-only is 44% ± 2 (95% CI, t=33.5, 8 s
  warm-up excluded) and 63% vs camera-only, so the gain is not merely the
  camera's higher update rate. Continuity 99.9% is at a lenient 60 m
  matching cutoff; GOSPA is the stricter number and it exposes the cost:
  in heavy clutter and double noise, fused GOSPA (17.5 / 33.4 m) is
  **worse than radar-only** (8.5 / 17.5 m) because false tracks are
  penalised even while matched-track RMSE improves.
- NEES consistency after IMM: median ≈2.0 nominal and clean (ideal median
  3.4), p90 ≈5.5 — mildly conservative now, versus v1's optimistic
  covariance. NIS ≈1.94 (ideal 2), including under 1.2 s delay thanks to
  retrodiction.
- Clean false-track rate is 0.0% at table precision (residual ≈0.04%:
  one boundary sample where a departing target's track is just inside the
  area after the truth has left; v1's 4.3% was coasting departed tracks
  for 14 scans, now deleted on leaving the area). A regression test gates
  clean false rate <0.2% and nominal NEES consistency.
- Camera misregistration (+8 m) breaks fusion: RMSE 6.99 m vs 3.31 m
  radar-only, NEES median 49. There is no registration estimation or
  bias-robust gating yet — the clearest next engineering step.
- Identity switches are near zero except under misregistration
  (1.20/run); purity ≈1.000. Hungarian assignment prices the greedy-NN
  swap risk, but JPDA/MHT remain future work for denser crossings.
- Double noise still produces 12.2% false tracks: confirmation logic is
  hit-count based, not a probabilistic track score.

## Run it

No build step, no dependencies.

```bash
python3 -m http.server 8000   # then http://localhost:8000
node tests/run-tests.js       # 17 tests (Node 18+)
node scripts/montecarlo.js    # regenerate docs/results.md
```

Clone to demo/tests/table: under five minutes. CI (GitHub Actions,
pinned action and Node versions) is configured to run tests + Monte Carlo
and diff the results table on push — **not yet run**, pending first push.

## Code structure

```
index.html            Page shell, controls, honest-scope notes
styles.css            Dark, decluttered UI (no framework)
src/sim.js            Simulation + IMM tracking core (browser and Node)
src/app.js            Canvas rendering and control wiring
tests/run-tests.js    17 tests incl. NEES/clean-false/retrodiction gates
scripts/montecarlo.js Seeded Monte Carlo + sensitivity -> docs/results.md
scripts/snapshot-svg.js Illustrative diagram generator
docs/results.md       Generated results tables
.github/workflows/    CI (configured, not yet run)
LICENSE, package.json MIT, npm scripts
```

## Limits and assumptions

- 2D, co-located sensors, perfect registration/time sync except modelled
  camera delay and the misregistration test condition.
- Gaussian noise; no multipath, correlated errors, or range-dependent
  detection probability. Camera model is projected position, not bearings.
- Hungarian assignment, not JPDA/MHT; IMM-CV, not coordinated-turn.
- Retrodiction buffer is 6 s; longer delays fall back to current-time
  processing.
- Confirmation is hit/time based, not a probabilistic track score;
  false tracks under double noise show the cost.
- Parameters hand-chosen for a readable demo, IMM q-high selected from
  the sensitivity table above; nothing fitted to a real sensor.

## Possible next steps

Registration/bias estimation with robust gating, probabilistic track
scoring, JPDA, coordinated-turn IMM model, a third sensor (AIS-like
identity reports).

## Author

Zaher Alsayed Ahmad — Media Technology and AI student at Linköping
University. Personal project, built on my own initiative beside my studies.
MIT licensed.
