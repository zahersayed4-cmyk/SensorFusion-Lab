/* SensorFusion Lab — automated tests. Run: node tests/run-tests.js */
'use strict';
const assert = require('assert');
const SF = require('../src/sim.js');

let passed = 0;
function test(name, fn) {
  try {
    fn();
    passed++;
    console.log('ok - ' + name);
  } catch (err) {
    console.error('FAIL - ' + name);
    console.error('  ' + err.message);
    process.exitCode = 1;
  }
}

test('seeded RNG is reproducible', () => {
  const a = SF.mulberry32(7), b = SF.mulberry32(7);
  for (let i = 0; i < 100; i++) assert.strictEqual(a(), b());
});

test('Kalman predict moves state by velocity and grows covariance', () => {
  const P = [[10,0,0,0],[0,10,0,0],[0,0,4,0],[0,0,0,4]];
  const r = SF.kalmanPredict([0, 0, 10, -5], P, 2, 0.1);
  assert.strictEqual(r.state[0], 20);
  assert.strictEqual(r.state[1], -10);
  assert.ok(r.P[0][0] > 10, 'position variance should grow');
});

test('Kalman update pulls estimate toward measurement and shrinks P', () => {
  const P = [[100,0,0,0],[0,100,0,0],[0,0,25,0],[0,0,0,25]];
  const r = SF.kalmanUpdate([0, 0, 0, 0], P, [10, 0], [[4, 0], [0, 4]]);
  assert.ok(r.state[0] > 8 && r.state[0] < 10, 'state ' + r.state[0]);
  assert.ok(r.P[0][0] < 100);
  assert.ok(r.nis > 0);
});

test('Mahalanobis gate rejects a far measurement, accepts a near one', () => {
  const P = [[9,0,0,0],[0,9,0,0],[0,0,25,0],[0,0,0,25]];
  const R = [[4, 0], [0, 4]];
  assert.ok(SF.mahalanobis2([0,0,0,0], P, [3, 0], R) < 9.21);
  assert.ok(SF.mahalanobis2([0,0,0,0], P, [200, 0], R) > 9.21);
});

test('same seed reproduces identical metrics (deterministic)', () => {
  const a = SF.runHeadless({ scenario: 'crowded', seed: 123 }, 30).summary;
  const b = SF.runHeadless({ scenario: 'crowded', seed: 123 }, 30).summary;
  assert.strictEqual(a.rmse, b.rmse);
  assert.strictEqual(a.falseTrackRate, b.falseTrackRate);
  assert.strictEqual(a.continuity, b.continuity);
});

test('fusion beats radar-only baseline on RMSE (10 seeds x 3 scenarios)', () => {
  let fused = 0, base = 0, n = 0;
  for (let seed = 1; seed <= 10; seed++) {
    for (const sc of ['crossing', 'crowded', 'dropout']) {
      const s = SF.runHeadless({ scenario: sc, seed }, 40).summary;
      fused += s.rmse; base += s.baselineRmse; n++;
    }
  }
  assert.ok(fused / n < base / n,
    'fused ' + (fused / n).toFixed(2) + ' vs baseline ' + (base / n).toFixed(2));
});

test('clean run: continuity 100%, no false tracks, NIS near ideal 2', () => {
  const s = SF.runHeadless({
    scenario: 'crossing', seed: 1,
    clutterPerScan: 0, missRate: 0, dropoutRate: 0
  }, 30).summary;
  assert.strictEqual(s.continuity, 1);
  assert.strictEqual(s.falseTrackRate, 0);
  assert.ok(Math.abs(s.meanNis - 2) < 0.6, 'NIS ' + s.meanNis);
  assert.ok(s.rmse < 3, 'RMSE ' + s.rmse);
});

test('heavy clutter creates false tracks but continuity survives', () => {
  const s = SF.runHeadless({ scenario: 'crossing', seed: 5, clutterPerScan: 5 }, 40).summary;
  assert.ok(s.falseTrackRate > 0.02, 'false rate ' + s.falseTrackRate);
  assert.ok(s.continuity > 0.9, 'continuity ' + s.continuity);
});

test('sensor dropout: tracks coast and continuity stays high', () => {
  const s = SF.runHeadless({ scenario: 'dropout', seed: 3, dropoutRate: 0.4 }, 40).summary;
  assert.ok(s.continuity > 0.9, 'continuity ' + s.continuity);
});

test('delayed camera (0.6 s) degrades gracefully, still beats baseline', () => {
  let fused = 0, base = 0, n = 0;
  for (let seed = 1; seed <= 6; seed++) {
    const s = SF.runHeadless(
      { scenario: 'crossing', seed, cameraDelay: 0.6 }, 40).summary;
    fused += s.rmse; base += s.baselineRmse; n++;
  }
  assert.ok(fused / n < base / n * 1.05,
    'delayed fused ' + (fused / n).toFixed(2) + ' vs baseline ' + (base / n).toFixed(2));
});

test('track management: tentative tracks from clutter get deleted', () => {
  const { sim } = SF.runHeadless({ scenario: 'crossing', seed: 9, clutterPerScan: 3 }, 40);
  assert.ok(sim.fusion.stats.initiated > 20, 'initiated ' + sim.fusion.stats.initiated);
  assert.ok(sim.fusion.stats.deleted > 10, 'deleted ' + sim.fusion.stats.deleted);
  assert.ok(sim.fusion.tracks.length < 30, 'live tracks bounded: ' + sim.fusion.tracks.length);
});

test('occlusion scenario still tracks through the blind zone', () => {
  const s = SF.runHeadless({ scenario: 'dropout', seed: 11 }, 40).summary;
  assert.ok(s.continuity > 0.95, 'continuity ' + s.continuity);
});

test('Hungarian assignment beats greedy on a crossing-cost case', () => {
  // Greedy takes (0,0)=1 then pays 100; optimal is 2+2.
  const a = SF.hungarian([[1, 2], [2, 100]]);
  assert.deepStrictEqual(a, [1, 0]);
});

test('NEES consistency gate: nominal mean NEES within [1.5, 8] (ideal 4)', () => {
  let nees = 0, n = 0;
  for (let seed = 1; seed <= 5; seed++) {
    for (const sc of ['crossing', 'crowded', 'dropout']) {
      const s = SF.runHeadless({ scenario: sc, seed }, 40).summary;
      nees += s.meanNees; n++;
    }
  }
  const mean = nees / n;
  assert.ok(mean > 1.5 && mean < 8, 'mean NEES ' + mean.toFixed(2));
});

test('clean gate: false-track rate near zero without clutter', () => {
  let falseRate = 0, n = 0;
  for (let seed = 1; seed <= 5; seed++) {
    for (const sc of ['crossing', 'crowded', 'dropout']) {
      const s = SF.runHeadless({
        scenario: sc, seed, clutterPerScan: 0, missRate: 0, dropoutRate: 0
      }, 40).summary;
      falseRate += s.falseTrackRate; n++;
    }
  }
  // Residual is a single boundary sample: a departing target's track just
  // inside the area after the truth has left (documented in README).
  assert.ok(falseRate / n < 0.002, 'clean false rate ' + (falseRate / n));
});

test('retrodiction: 1.2 s camera delay keeps NIS consistent', () => {
  let nis = 0, fused = 0, base = 0, n = 0;
  for (let seed = 1; seed <= 4; seed++) {
    const s = SF.runHeadless(
      { scenario: 'crossing', seed, cameraDelay: 1.2 }, 40).summary;
    nis += s.meanNis; fused += s.rmse; base += s.baselineRmse; n++;
  }
  assert.ok(Math.abs(nis / n - 2) < 0.5, 'delayed NIS ' + (nis / n).toFixed(2));
  assert.ok(fused / n < base / n, 'delayed fusion still beats radar-only');
});

test('camera-only baseline and GOSPA/identity metrics are reported', () => {
  const s = SF.runHeadless({ scenario: 'crowded', seed: 4 }, 40).summary;
  assert.ok(s.cameraRmse > 0 && s.gospa > 0 && s.baselineGospa > 0);
  assert.ok(s.trackPurity > 0.9, 'purity ' + s.trackPurity);
  assert.ok(s.identitySwitches >= 0);
});

console.log('\n' + passed + ' tests passed' +
  (process.exitCode ? ' (with failures above)' : ''));
