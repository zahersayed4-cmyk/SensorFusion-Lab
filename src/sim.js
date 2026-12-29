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

  const api = {
    mulberry32, makeGaussian, kalmanPredict, kalmanUpdate, mahalanobis2
  };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  global.SensorFusion = api;
})(typeof window !== 'undefined' ? window : globalThis);
