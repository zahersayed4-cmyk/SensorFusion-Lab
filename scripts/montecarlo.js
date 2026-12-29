/*
 * Deterministic Monte Carlo evaluation. Run: node scripts/montecarlo.js
 * Writes docs/results.md and prints the same tables. Fixed seeds; numbers
 * reproduce on the same JS engine (step time is machine-dependent and
 * reported separately). Results are an optimistic upper bound: synthetic
 * Gaussian sensors, co-located, hand-chosen parameters (see README).
 */
'use strict';
const fs = require('fs');
const path = require('path');
const SF = require('../src/sim.js');

const SEEDS = Array.from({ length: 20 }, (_, i) => i + 1);
const DURATION = 40;
const SCENARIOS = ['crossing', 'crowded', 'dropout'];

const CONDITIONS = [
  { name: 'Nominal (all scenarios)', opts: {} },
  { name: 'Clean (no clutter/miss/dropout)', opts: { clutterPerScan: 0, missRate: 0, dropoutRate: 0 } },
  { name: 'Heavy clutter (4/scan)', opts: { clutterPerScan: 4 } },
  { name: 'Heavy dropout (35%)', opts: { dropoutRate: 0.35 } },
  { name: 'Camera delay 0.6 s (retrodiction)', opts: { cameraDelay: 0.6 } },
  { name: 'Camera delay 1.2 s (retrodiction)', opts: { cameraDelay: 1.2 } },
  { name: 'Double sensor noise', opts: { noiseScale: 2 } },
  { name: 'Camera misregistration +8 m x', opts: { cameraBiasX: 8 } }
];

function mean(xs) { return xs.reduce((a, b) => a + b, 0) / xs.length; }
function std(xs) {
  const m = mean(xs);
  return Math.sqrt(mean(xs.map(x => (x - m) * (x - m))));
}

function evaluate(opts, seeds) {
  const runs = [];
  for (const seed of seeds) {
    for (const sc of SCENARIOS) {
      runs.push(SF.runHeadless(
        Object.assign({ scenario: sc, seed }, opts), DURATION).summary);
    }
  }
  const col = k => runs.map(r => r[k]);
  // Paired per-run gain vs radar-only, with 95% CI and paired t statistic.
  const gains = runs.map(r => 100 * (1 - r.rmse / r.baselineRmse));
  const diffs = runs.map(r => r.baselineRmse - r.rmse);
  const gainMean = mean(gains);
  const gainCi = 1.96 * std(gains) / Math.sqrt(gains.length);
  const tStat = mean(diffs) / (std(diffs) / Math.sqrt(diffs.length));
  return {
    rmse: mean(col('rmse')), rmseStd: std(col('rmse')),
    base: mean(col('baselineRmse')), cam: mean(col('cameraRmse')),
    gainMean, gainCi, tStat,
    gainVsCam: 100 * (1 - mean(col('rmse')) / mean(col('cameraRmse'))),
    nees: mean(col('meanNees')), neesMedian: mean(col('medianNees')), neesP90: mean(col('p90Nees')),
    nis: mean(col('meanNis')), cont: mean(col('continuity')),
    false: mean(col('falseTrackRate')), gospa: mean(col('gospa')),
    baseGospa: mean(col('baselineGospa')), camGospa: mean(col('cameraGospa')),
    switches: mean(col('identitySwitches')), purity: mean(col('trackPurity')),
    step: mean(col('avgStepMs'))
  };
}

const f = (v, d) => v.toFixed(d);
let md = '';
md += '| Condition | Fused RMSE (m) | Radar-only | Camera-only | Paired gain vs radar (95% CI) | Gain vs camera | NEES median/p90 (ideal median 3.4) | NIS (ideal 2) | Continuity | False-track | GOSPA fused/radar/camera (m) | ID switches/run | Purity |\n';
md += '|---|---|---|---|---|---|---|---|---|---|---|---|---|\n';
const rows = [];
for (const cond of CONDITIONS) {
  const r = evaluate(cond.opts, SEEDS);
  rows.push(Object.assign({ name: cond.name }, r));
  md += '| ' + cond.name +
    ' | ' + f(r.rmse, 2) + ' ± ' + f(r.rmseStd, 2) +
    ' | ' + f(r.base, 2) +
    ' | ' + f(r.cam, 2) +
    ' | ' + f(r.gainMean, 0) + '% ± ' + f(r.gainCi, 0) + ' (t=' + f(r.tStat, 1) + ')' +
    ' | ' + f(r.gainVsCam, 0) + '%' +
    ' | ' + f(r.neesMedian, 1) + ' / ' + f(r.neesP90, 1) +
    ' | ' + f(r.nis, 2) +
    ' | ' + f(r.cont * 100, 1) + '%' +
    ' | ' + f(r.false * 100, 1) + '%' +
    ' | ' + f(r.gospa, 1) + ' / ' + f(r.baseGospa, 1) + ' / ' + f(r.camGospa, 1) +
    ' | ' + f(r.switches, 2) +
    ' | ' + f(r.purity, 3) + ' |\n';
}
md += '\n' + SEEDS.length + ' seeds × ' + SCENARIOS.length + ' scenarios × ' +
  DURATION + ' s per condition; metrics exclude an 8 s warm-up and are ' +
  'sampled at fixed 2 Hz with one-to-one track-to-truth matching (60 m ' +
  'cutoff). Paired gain is per run (same seed/scenario), 95% CI, paired t.\n';

// Sensitivity (nominal, 10 seeds): one parameter at a time.
md += '\n### Parameter sensitivity (nominal, 10 seeds)\n\n';
md += '| Variation | Fused RMSE (m) | NEES median | False-track |\n|---|---|---|---|\n';
const SENS = [
  ['IMM q-high 1', { immQHigh: 1 }],
  ['IMM q-high 3 (default)', { immQHigh: 3 }],
  ['IMM q-high 10', { immQHigh: 10 }],
  ['IMM q-high 30', { immQHigh: 30 }],
  ['Gate chi2 5.99 (95%)', { gateChi2: 5.99 }],
  ['Gate chi2 9.21 (99%, default)', { gateChi2: 9.21 }],
  ['Gate chi2 13.82 (99.9%)', { gateChi2: 13.82 }],
  ['Single-model CV q=2.5 (no IMM)', { useImm: false }]
];
for (const [name, opts] of SENS) {
  const r = evaluate(opts, SEEDS.slice(0, 10));
  md += '| ' + name + ' | ' + f(r.rmse, 2) + ' | ' + f(r.neesMedian, 1) +
    ' | ' + f(r.false * 100, 1) + '% |\n';
}

const out = path.join(__dirname, '..', 'docs', 'results.md');
fs.mkdirSync(path.dirname(out), { recursive: true });
fs.writeFileSync(out, md);
console.log(md);
console.log('Mean step time on this machine: ' +
  f(mean(rows.map(r => r.step)), 3) + ' ms (20 Hz step, three trackers)');
console.log('Wrote ' + out);
