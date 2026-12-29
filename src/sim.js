/*
 * SensorFusion Lab — simulation core.
 *
 * Pure, dependency-free multi-target tracking simulation. The same module
 * runs in the browser (window.SensorFusion) and in Node (module.exports),
 * which is what makes the Monte Carlo results reproducible headlessly.
 *
 * Model summary (full maths in README.md):
 *  - 2D Cartesian world frame, metres and seconds. Sensor at origin.
 *  - Targets: constant-velocity truth with optional sinusoidal manoeuvre.
 *  - Radar: 2 Hz, measures range/bearing with Gaussian noise, converted to
 *    Cartesian with a Jacobian-derived covariance.
 *  - Camera: 5 Hz, measures Cartesian position, anisotropic Gaussian noise,
 *    blind inside an occlusion rectangle (scenario dependent).
 *  - Tracker: per-track IMM over two constant-velocity Kalman models
 *    (calm / manoeuvring process noise), Mahalanobis gating (chi-square,
 *    2 dof), Hungarian optimal data association, explicit track
 *    management (initiate -> tentative -> confirmed -> delete).
 *  - Known limit: sensors are assumed perfectly registered to the world
 *    frame. There is no bias estimation, so a constant camera offset
 *    breaks fusion instead of being absorbed (measured in the results
 *    table, cameraBiasX/Y) — registration is the next step, not a detail.
 *  - Asynchronous sensors: each sensor fires on its own clock; the tracker
 *    predicts to each measurement timestamp before updating.
 *  - Clutter: uniform false measurements; missed detections and whole-sensor
 *    dropouts are configurable; delayed / out-of-order camera measurements
 *    are handled by rollback + re-filtering from a scan buffer
 *    (retrodiction), not by covariance inflation.
 */
(function (global) {
  'use strict';

  // ---------------------------------------------------------------- RNG
  // Seeded PRNG (mulberry32) instead of Math.random: every Monte Carlo
  // number in docs/results.md must be reproducible from its seed alone,
  // in the browser and in Node. Statistical quality only needs to be
  // adequate for Gaussian noise generation, which the polar method below
  // provides; this is not a cryptographic generator and is never used
  // as one.
  function mulberry32(seed) {
    let a = seed >>> 0;
    return function () {
      a |= 0; a = (a + 0x6D2B79F5) | 0;
      let t = Math.imul(a ^ (a >>> 15), 1 | a);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }

  function makeGaussian(rng) {
    let spare = null;
    return function () {
      if (spare !== null) { const v = spare; spare = null; return v; }
      let u = 0, v = 0, s = 0;
      do { u = rng() * 2 - 1; v = rng() * 2 - 1; s = u * u + v * v; }
      while (s >= 1 || s === 0);
      const mul = Math.sqrt(-2 * Math.log(s) / s);
      spare = v * mul;
      return u * mul;
    };
  }

  // ------------------------------------------------------- matrix helpers
  // State is [x, y, vx, vy]; covariance is 4x4 as nested arrays.
  function mat4Identity(scale) {
    return [
      [scale, 0, 0, 0], [0, scale, 0, 0],
      [0, 0, scale, 0], [0, 0, 0, scale]
    ];
  }
  function mat4Mul(A, B) {
    const C = [[0,0,0,0],[0,0,0,0],[0,0,0,0],[0,0,0,0]];
    for (let i = 0; i < 4; i++)
      for (let k = 0; k < 4; k++) {
        const aik = A[i][k];
        if (aik === 0) continue;
        for (let j = 0; j < 4; j++) C[i][j] += aik * B[k][j];
      }
    return C;
  }
  function mat4Transpose(A) {
    return A[0].map((_, j) => A.map(row => row[j]));
  }
  function mat4Add(A, B) {
    return A.map((row, i) => row.map((v, j) => v + B[i][j]));
  }
  function invert2(M) {
    const det = M[0][0] * M[1][1] - M[0][1] * M[1][0];
    if (Math.abs(det) < 1e-12) return null;
    return [
      [ M[1][1] / det, -M[0][1] / det],
      [-M[1][0] / det,  M[0][0] / det]
    ];
  }
  // Invert a symmetric positive-definite 4x4 via Gauss-Jordan (for NEES).
  function invert4(M) {
    const n = 4;
    const A = M.map((row, i) => row.concat([0,0,0,0].map((_, j) => (i === j ? 1 : 0))));
    for (let col = 0; col < n; col++) {
      let pivot = col;
      for (let r = col + 1; r < n; r++)
        if (Math.abs(A[r][col]) > Math.abs(A[pivot][col])) pivot = r;
      if (Math.abs(A[pivot][col]) < 1e-12) return null;
      const tmp = A[col]; A[col] = A[pivot]; A[pivot] = tmp;
      const d = A[col][col];
      for (let j = 0; j < 2 * n; j++) A[col][j] /= d;
      for (let r = 0; r < n; r++) {
        if (r === col) continue;
        const f = A[r][col];
        for (let j = 0; j < 2 * n; j++) A[r][j] -= f * A[col][j];
      }
    }
    return A.map(row => row.slice(n));
  }

  // ------------------------------------------------------------- Kalman
  // Constant-velocity model, continuous white-noise acceleration (CWNA)
  // process noise with spectral density q (m^2/s^3).
  function kalmanPredict(state, P, dt, q) {
    const F = [
      [1, 0, dt, 0], [0, 1, 0, dt],
      [0, 0, 1, 0],  [0, 0, 0, 1]
    ];
    const dt2 = dt * dt, dt3 = dt2 * dt, dt4 = dt2 * dt2;
    const Q = [
      [dt4 / 4, 0, dt3 / 2, 0],
      [0, dt4 / 4, 0, dt3 / 2],
      [dt3 / 2, 0, dt2, 0],
      [0, dt3 / 2, 0, dt2]
    ].map(row => row.map(v => v * q));
    const x = [
      state[0] + dt * state[2],
      state[1] + dt * state[3],
      state[2], state[3]
    ];
    const Pn = mat4Add(mat4Mul(mat4Mul(F, P), mat4Transpose(F)), Q);
    return { state: x, P: Pn };
  }

  // Position measurement z = [x, y] with covariance R (2x2).
  // Returns updated state/P plus innovation and its covariance (for NIS).
  function kalmanUpdate(state, P, z, R) {
    const S = [
      [P[0][0] + R[0][0], P[0][1] + R[0][1]],
      [P[1][0] + R[1][0], P[1][1] + R[1][1]]
    ];
    const Sinv = invert2(S);
    if (!Sinv) return null;
    const innov = [z[0] - state[0], z[1] - state[1]];
    // K = P H^T S^-1, H picks position rows.
    const K = [];
    for (let i = 0; i < 4; i++) {
      K.push([
        P[i][0] * Sinv[0][0] + P[i][1] * Sinv[1][0],
        P[i][0] * Sinv[0][1] + P[i][1] * Sinv[1][1]
      ]);
    }
    const x = state.map((v, i) => v + K[i][0] * innov[0] + K[i][1] * innov[1]);
    // Joseph-form covariance update for numerical symmetry.
    const IKH = mat4Identity(1);
    for (let i = 0; i < 4; i++) { IKH[i][0] -= K[i][0]; IKH[i][1] -= K[i][1]; }
    let Pn = mat4Mul(mat4Mul(IKH, P), mat4Transpose(IKH));
    const KRKt = [[0,0,0,0],[0,0,0,0],[0,0,0,0],[0,0,0,0]];
    for (let i = 0; i < 4; i++)
      for (let j = 0; j < 4; j++)
        KRKt[i][j] =
          K[i][0] * (R[0][0] * K[j][0] + R[0][1] * K[j][1]) +
          K[i][1] * (R[1][0] * K[j][0] + R[1][1] * K[j][1]);
    Pn = mat4Add(Pn, KRKt);
    // Symmetrise to kill accumulated round-off.
    for (let i = 0; i < 4; i++)
      for (let j = i + 1; j < 4; j++) {
        const v = 0.5 * (Pn[i][j] + Pn[j][i]);
        Pn[i][j] = v; Pn[j][i] = v;
      }
    const nis =
      innov[0] * (Sinv[0][0] * innov[0] + Sinv[0][1] * innov[1]) +
      innov[1] * (Sinv[1][0] * innov[0] + Sinv[1][1] * innov[1]);
    return { state: x, P: Pn, innov, S, nis };
  }

  function mahalanobis2(state, P, z, R) {
    const S = [
      [P[0][0] + R[0][0], P[0][1] + R[0][1]],
      [P[1][0] + R[1][0], P[1][1] + R[1][1]]
    ];
    const Sinv = invert2(S);
    if (!Sinv) return Infinity;
    const dx = z[0] - state[0], dy = z[1] - state[1];
    return dx * (Sinv[0][0] * dx + Sinv[0][1] * dy) +
           dy * (Sinv[1][0] * dx + Sinv[1][1] * dy);
  }

  // ------------------------------------------------------------ scenarios
  // World extent in metres; targets fly across it.
  const WORLD = { minX: -500, maxX: 500, minY: -320, maxY: 320 };

  const SCENARIOS = {
    crossing: {
      label: 'Crossing targets',
      occlusion: null,
      targets: [
        { x: -420, y: -180, vx: 26, vy: 11, manoeuvre: 0 },
        { x: -420, y: 190, vx: 24, vy: -12, manoeuvre: 0 },
        { x: 430, y: -40, vx: -27, vy: 4, manoeuvre: 0.6 },
        { x: 60, y: -290, vx: 3, vy: 22, manoeuvre: 0 }
      ]
    },
    crowded: {
      label: 'Crowded airspace',
      occlusion: null,
      targets: [
        { x: -440, y: -220, vx: 28, vy: 9, manoeuvre: 0.4 },
        { x: -440, y: -60, vx: 25, vy: 3, manoeuvre: 0 },
        { x: -440, y: 120, vx: 27, vy: -6, manoeuvre: 0.5 },
        { x: 440, y: 210, vx: -26, vy: -10, manoeuvre: 0 },
        { x: 440, y: 30, vx: -29, vy: -2, manoeuvre: 0.7 },
        { x: 440, y: -190, vx: -24, vy: 8, manoeuvre: 0 },
        { x: -120, y: -290, vx: 8, vy: 24, manoeuvre: 0.3 },
        { x: 180, y: 290, vx: -6, vy: -23, manoeuvre: 0 }
      ]
    },
    dropout: {
      label: 'Sensor dropout + occlusion',
      // Camera blind rectangle (e.g. building / cloud bank).
      occlusion: { minX: -140, maxX: 160, minY: -150, maxY: 150 },
      targets: [
        { x: -440, y: -90, vx: 27, vy: 5, manoeuvre: 0 },
        { x: -440, y: 140, vx: 24, vy: -7, manoeuvre: 0.5 },
        { x: 440, y: -160, vx: -26, vy: 6, manoeuvre: 0 },
        { x: 440, y: 90, vx: -25, vy: -4, manoeuvre: 0.4 }
      ]
    }
  };

  const DEFAULTS = {
    scenario: 'crossing',
    seed: 42,
    noiseScale: 1,          // multiplies all sensor noise sigmas
    dropoutRate: 0.08,      // per-scan whole-sensor dropout probability
    missRate: 0.05,         // per-target missed detection probability
    clutterPerScan: 1.2,    // mean false measurements per sensor scan
    cameraDelay: 0,         // seconds; >0 makes camera measurements late
    gateChi2: 9.21,         // chi-square 99%, 2 dof
    processNoise: 2.5,      // legacy single-model q (kept for sensitivity runs)
    // IMM bank: q spans ~20x so the calm model keeps covariance tight in
    // straight flight (NEES near nominal) while the manoeuvre model can
    // still follow turns; one fixed q cannot do both (that was v1's NEES
    // failure). stay=0.92 at 2-7 scans/s gives a mean model dwell of
    // ~12 scans: long enough to identify a regime, short enough to switch
    // within a turn. Values picked from the sensitivity table, not tuned
    // per scenario.
    immQLow: 0.15,         // IMM calm model q, m^2/s^3
    immQHigh: 3,           // IMM manoeuvre model q, m^2/s^3
    immStayProb: 0.92,      // IMM model self-transition probability
    useImm: true,
    confirmHits: 5,         // hits needed to confirm a track
    confirmMinAgeSec: 2.0,  // time-based confirmation (equal for both trackers)
    deleteConfirmedSec: 2.5,// seconds without update before deletion
    deleteTentativeSec: 1.0,
    cameraBiasX: 0,         // camera registration error test (m)
    cameraBiasY: 0,
    radarHz: 2,
    cameraHz: 5,
    radarRangeSigma: 6,     // m
    radarBearingSigma: 0.012, // rad (~0.69 deg)
    cameraSigmaX: 3.2,      // m
    cameraSigmaY: 5.5       // m (anisotropic: worse in depth axis)
  };

  // ----------------------------------------------------------- simulation
  function createSimulation(userOpts) {
    const opts = Object.assign({}, DEFAULTS, userOpts || {});
    const scenario = SCENARIOS[opts.scenario] || SCENARIOS.crossing;
    const rng = mulberry32(opts.seed);
    const gauss = makeGaussian(rng);

    const targets = scenario.targets.map((t, i) => ({
      id: i + 1,
      x: t.x, y: t.y, vx: t.vx, vy: t.vy,
      manoeuvre: t.manoeuvre || 0,
      phase: rng() * Math.PI * 2,
      alive: true
    }));

    const sim = {
      opts,
      scenario,
      time: 0,
      targets,
      fusion: createTracker(opts, ['radar', 'camera']),
      baseline: createTracker(opts, ['radar']), // radar-only baseline
      cameraBaseline: createTracker(opts, ['camera']), // camera-only baseline
      lastMeasurements: [],     // for rendering, most recent scan per sensor
      sensorStatus: { radar: 'ok', camera: 'ok' },
      delayedQueue: [],         // camera measurements waiting out their delay
      metrics: {
        errSqSum: 0, errCount: 0,
        baseErrSqSum: 0, baseErrCount: 0,
        camErrSqSum: 0, camErrCount: 0,
        gospaSqSum: 0, gospaCount: 0,
        baseGospaSqSum: 0, camGospaSqSum: 0,
        identity: { last: {}, counts: {}, switches: 0, matched: 0 },
        neesSum: 0, neesCount: 0, neesValues: [],
        falseTrackScans: 0, confirmedTrackScans: 0,
        continuitySum: 0, continuityCount: 0,
        processMs: 0, steps: 0
      },
      nextRadar: 0,
      nextCamera: 0.1, // offset clocks: sensors are not synchronised
      step(dt) { stepSimulation(sim, dt, rng, gauss); },
      snapshot() { return snapshot(sim); }
    };
    return sim;
  }

  function truthAt(target, t) {
    // Manoeuvre: perpendicular sinusoidal acceleration, integrated in step().
    return { x: target.x, y: target.y, vx: target.vx, vy: target.vy };
  }

  function stepSimulation(sim, dt, rng, gauss) {
    const o = sim.opts;
    const t0 = (typeof performance !== 'undefined' ? performance.now() : Date.now());
    sim.time += dt;

    // Advance truth.
    for (const tg of sim.targets) {
      if (!tg.alive) continue;
      if (tg.manoeuvre > 0) {
        const speed = Math.hypot(tg.vx, tg.vy) || 1;
        const ax = (-tg.vy / speed) * tg.manoeuvre * Math.sin(0.35 * sim.time + tg.phase);
        const ay = (tg.vx / speed) * tg.manoeuvre * Math.sin(0.35 * sim.time + tg.phase);
        tg.vx += ax * dt; tg.vy += ay * dt;
      }
      tg.x += tg.vx * dt; tg.y += tg.vy * dt;
      if (tg.x < WORLD.minX || tg.x > WORLD.maxX ||
          tg.y < WORLD.minY || tg.y > WORLD.maxY) tg.alive = false;
    }

    // Fire sensors on their own clocks.
    if (sim.time >= sim.nextRadar) {
      sim.nextRadar += 1 / o.radarHz;
      fireSensor(sim, 'radar', rng, gauss);
    }
    if (sim.time >= sim.nextCamera) {
      sim.nextCamera += 1 / o.cameraHz;
      fireSensor(sim, 'camera', rng, gauss);
    }
    // Release delayed camera measurements whose delay has elapsed. They may
    // arrive out of order relative to newer radar scans.
    if (sim.delayedQueue.length) {
      const ready = [];
      sim.delayedQueue = sim.delayedQueue.filter(m => {
        if (m.releaseAt <= sim.time) { ready.push(m); return false; }
        return true;
      });
      if (ready.length) {
        // Process each original scan separately, oldest first, so one
        // target never contributes two measurements to the same update.
        ready.sort((a, b) => a.t - b.t);
        let group = [ready[0]];
        const flush = () => {
          sim.fusion.processScan(group, sim.time);
          sim.cameraBaseline.processScan(group, sim.time);
          sim.lastMeasurements = group;
        };
        for (let i = 1; i < ready.length; i++) {
          if (Math.abs(ready[i].t - group[0].t) < 1e-9) group.push(ready[i]);
          else { flush(); group = [ready[i]]; }
        }
        flush();
      }
    }

    sim.metrics.processMs +=
      (typeof performance !== 'undefined' ? performance.now() : Date.now()) - t0;
    sim.metrics.steps++;
  }

  function fireSensor(sim, sensor, rng, gauss) {
    const o = sim.opts;
    // Whole-sensor dropout for this scan.
    if (rng() < o.dropoutRate) {
      sim.sensorStatus[sensor] = 'dropout';
      // Trackers still age: process an empty scan so misses accumulate.
      if (sensor === 'radar') {
        sim.fusion.processScan([], sim.time);
        sim.baseline.processScan([], sim.time);
        accumulateMetrics(sim);
      } else if (o.cameraDelay === 0) {
        sim.fusion.processScan([], sim.time);
        sim.cameraBaseline.processScan([], sim.time);
      }
      return;
    }
    sim.sensorStatus[sensor] = 'ok';
    const measurements = [];

    for (const tg of sim.targets) {
      if (!tg.alive) continue;
      if (rng() < o.missRate) continue; // missed detection
      if (sensor === 'camera' && sim.scenario.occlusion) {
        const occ = sim.scenario.occlusion;
        if (tg.x >= occ.minX && tg.x <= occ.maxX &&
            tg.y >= occ.minY && tg.y <= occ.maxY) continue; // occluded
      }
      measurements.push(measure(sim, sensor, tg, gauss));
    }
    // Clutter: Poisson-ish count via Knuth for small means.
    const nClutter = poisson(rng, o.clutterPerScan);
    for (let i = 0; i < nClutter; i++) {
      const cx = WORLD.minX + rng() * (WORLD.maxX - WORLD.minX);
      const cy = WORLD.minY + rng() * (WORLD.maxY - WORLD.minY);
      measurements.push(clutterMeasurement(sim, sensor, cx, cy));
    }

    if (sensor === 'camera' && o.cameraDelay > 0) {
      for (const m of measurements) {
        m.releaseAt = sim.time + o.cameraDelay;
        sim.delayedQueue.push(m);
      }
      return;
    }
    sim.fusion.processScan(measurements, sim.time);
    if (sensor === 'radar') {
      sim.baseline.processScan(measurements, sim.time);
      accumulateMetrics(sim); // fixed 2 Hz metric sampling for all trackers
    } else {
      sim.cameraBaseline.processScan(measurements, sim.time);
    }
    sim.lastMeasurements = measurements;
  }

  function measure(sim, sensor, tg, gauss) {
    const o = sim.opts;
    const s = o.noiseScale;
    if (sensor === 'radar') {
      const range = Math.hypot(tg.x, tg.y);
      const bearing = Math.atan2(tg.y, tg.x);
      const rMeas = range + gauss() * o.radarRangeSigma * s;
      const bMeas = bearing + gauss() * o.radarBearingSigma * s;
      const z = [rMeas * Math.cos(bMeas), rMeas * Math.sin(bMeas)];
      // Jacobian of (x,y) w.r.t. (range,bearing) at the measured point.
      const cb = Math.cos(bMeas), sb = Math.sin(bMeas);
      const sr2 = Math.pow(o.radarRangeSigma * s, 2);
      const sb2 = Math.pow(o.radarBearingSigma * s, 2) * rMeas * rMeas;
      const R = [
        [cb * cb * sr2 + sb * sb * sb2, cb * sb * (sr2 - sb2)],
        [cb * sb * (sr2 - sb2), sb * sb * sr2 + cb * cb * sb2]
      ];
      // truthId is carried for scoring/rendering only; the tracker never
      // reads it, so association cannot leak ground truth.
      return { z, R, sensor, t: sim.time, truthId: tg.id };
    }
    const sx = o.cameraSigmaX * s, sy = o.cameraSigmaY * s;
    return {
      z: [tg.x + o.cameraBiasX + gauss() * sx, tg.y + o.cameraBiasY + gauss() * sy],
      R: [[sx * sx, 0], [0, sy * sy]],
      sensor, t: sim.time, truthId: tg.id
    };
  }

  function clutterMeasurement(sim, sensor, cx, cy) {
    const o = sim.opts, s = o.noiseScale;
    if (sensor === 'radar') {
      const range = Math.max(1, Math.hypot(cx, cy));
      const b = Math.atan2(cy, cx), cb = Math.cos(b), sb = Math.sin(b);
      const sr2 = Math.pow(o.radarRangeSigma * s, 2);
      const sb2 = Math.pow(o.radarBearingSigma * s, 2) * range * range;
      return {
        z: [cx, cy],
        R: [
          [cb * cb * sr2 + sb * sb * sb2, cb * sb * (sr2 - sb2)],
          [cb * sb * (sr2 - sb2), sb * sb * sr2 + cb * cb * sb2]
        ],
        sensor, t: sim.time, truthId: null
      };
    }
    const sx = o.cameraSigmaX * s, sy = o.cameraSigmaY * s;
    return { z: [cx + o.cameraBiasX, cy + o.cameraBiasY], R: [[sx * sx, 0], [0, sy * sy]], sensor, t: sim.time, truthId: null };
  }

  function poisson(rng, mean) {
    if (mean <= 0) return 0;
    const L = Math.exp(-mean);
    let k = 0, p = 1;
    do { k++; p *= rng(); } while (p > L);
    return k - 1;
  }

  const api = {
    WORLD, SCENARIOS, DEFAULTS, mulberry32, makeGaussian, kalmanPredict, kalmanUpdate, mahalanobis2, createSimulation
  };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  global.SensorFusion = api;
})(typeof window !== 'undefined' ? window : globalThis);
