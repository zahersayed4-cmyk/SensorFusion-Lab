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

  // -------------------------------------------------------------- tracker
  function createTrack(id, z, R, time, sensor) {
    return {
      id,
      state: [z[0], z[1], 0, 0],
      P: [
        [R[0][0] + 25, R[0][1], 0, 0],
        [R[1][0], R[1][1] + 25, 0, 0],
        [0, 0, 900, 0],   // velocity unknown: sigma 30 m/s
        [0, 0, 0, 900]
      ],
      time,
      models: null, // filled below: IMM model bank
      hits: 1,
      misses: 0,
      lastHitTime: time,
      confirmed: false,
      bornAt: time,
      lastSensor: sensor,
      history: [{ x: z[0], y: z[1], t: time }]
    };
  }

  function initModels(track) {
    track.models = [0, 1].map(() => ({
      state: track.state.slice(),
      P: track.P.map(r => r.slice()),
      mu: 0.5
    }));
    return track;
  }

  // Combine IMM models into track.state / track.P (moment matching).
  function combineModels(track) {
    const x = [0, 0, 0, 0];
    for (const m of track.models)
      for (let i = 0; i < 4; i++) x[i] += m.mu * m.state[i];
    const P = [[0,0,0,0],[0,0,0,0],[0,0,0,0],[0,0,0,0]];
    for (const m of track.models) {
      const d = m.state.map((v, i) => v - x[i]);
      for (let i = 0; i < 4; i++)
        for (let j = 0; j < 4; j++)
          P[i][j] += m.mu * (m.P[i][j] + d[i] * d[j]);
    }
    track.state = x; track.P = P;
  }

  function cloneTracks(tracks) {
    return tracks.map(tr => Object.assign({}, tr, {
      state: tr.state.slice(),
      P: tr.P.map(r => r.slice()),
      models: tr.models ? tr.models.map(m => ({
        state: m.state.slice(), P: m.P.map(r => r.slice()), mu: m.mu
      })) : null,
      history: tr.history.slice()
    }));
  }

  // Hungarian assignment (O(n^3), potentials form) for a square cost matrix.
  // Returns assignment[row] = col.
  function hungarian(cost) {
    const n = cost.length;
    if (n === 0) return [];
    const u = new Array(n + 1).fill(0), v = new Array(n + 1).fill(0);
    const p = new Array(n + 1).fill(0), way = new Array(n + 1).fill(0);
    for (let i = 1; i <= n; i++) {
      p[0] = i;
      let j0 = 0;
      const minv = new Array(n + 1).fill(Infinity);
      const used = new Array(n + 1).fill(false);
      do {
        used[j0] = true;
        const i0 = p[j0];
        let delta = Infinity, j1 = -1;
        for (let j = 1; j <= n; j++) {
          if (used[j]) continue;
          const cur = cost[i0 - 1][j - 1] - u[i0] - v[j];
          if (cur < minv[j]) { minv[j] = cur; way[j] = j0; }
          if (minv[j] < delta) { delta = minv[j]; j1 = j; }
        }
        for (let j = 0; j <= n; j++) {
          if (used[j]) { u[p[j]] += delta; v[j] -= delta; }
          else minv[j] -= delta;
        }
        j0 = j1;
      } while (p[j0] !== 0);
      do {
        const j1 = way[j0];
        p[j0] = p[j1];
        j0 = j1;
      } while (j0);
    }
    const assignment = new Array(n).fill(-1);
    for (let j = 1; j <= n; j++) if (p[j] > 0) assignment[p[j] - 1] = j - 1;
    return assignment;
  }

  function predictTrackTo(track, time, opts) {
    const dt = time - track.time;
    if (dt <= 0) return;
    if (!track.models) initModels(track);
    if (!opts.useImm) {
      const r = kalmanPredict(track.state, track.P, dt, opts.processNoise);
      track.state = r.state; track.P = r.P; track.time = time;
      for (const m of track.models) { m.state = r.state.slice(); m.P = r.P.map(x => x.slice()); }
      return;
    }
    // IMM mixing: transition matrix [[stay, 1-stay],[1-stay, stay]].
    const stay = opts.immStayProb, sw = 1 - stay;
    const mu = track.models.map(m => m.mu);
    const cbar = [stay * mu[0] + sw * mu[1], sw * mu[0] + stay * mu[1]];
    const mix = [
      [stay * mu[0] / cbar[0], sw * mu[1] / cbar[0]],
      [sw * mu[0] / cbar[1], stay * mu[1] / cbar[1]]
    ];
    const qs = [opts.immQLow, opts.immQHigh];
    const mixed = track.models.map((m, j) => {
      const x = [0, 0, 0, 0];
      for (let i = 0; i < 2; i++)
        for (let k = 0; k < 4; k++) x[k] += mix[j][i] * track.models[i].state[k];
      const P = [[0,0,0,0],[0,0,0,0],[0,0,0,0],[0,0,0,0]];
      for (let i = 0; i < 2; i++) {
        const d = track.models[i].state.map((val, k) => val - x[k]);
        for (let a = 0; a < 4; a++)
          for (let b = 0; b < 4; b++)
            P[a][b] += mix[j][i] * (track.models[i].P[a][b] + d[a] * d[b]);
      }
      return { state: x, P, mu: cbar[j] };
    });
    track.models = mixed.map((m, j) => {
      const r = kalmanPredict(m.state, m.P, dt, qs[j]);
      return { state: r.state, P: r.P, mu: m.mu };
    });
    track.time = time;
    combineModels(track);
  }

  // IMM update with one position measurement; returns combined NIS.
  function immUpdate(track, z, R, opts) {
    if (!opts.useImm) {
      const upd = kalmanUpdate(track.state, track.P, z, R);
      if (!upd) return null;
      track.state = upd.state; track.P = upd.P;
      for (const m of track.models) { m.state = upd.state.slice(); m.P = upd.P.map(x => x.slice()); }
      return upd.nis;
    }
    const results = track.models.map(m => kalmanUpdate(m.state, m.P, z, R));
    if (results.some(r => !r)) return null;
    // Model likelihoods include the 1/sqrt(det S) normalisation: without
    // it the high-q model, whose innovation covariance is larger, would
    // win on NIS alone even when it explains the data no better.
    const likes = results.map(r => {
      const detS = r.S[0][0] * r.S[1][1] - r.S[0][1] * r.S[1][0];
      return Math.exp(-0.5 * r.nis) / Math.sqrt(Math.max(detS, 1e-12));
    });
    let norm = 0;
    track.models.forEach((m, j) => { m.mu *= likes[j]; norm += m.mu; });
    if (norm <= 0 || !isFinite(norm)) {
      track.models.forEach(m => { m.mu = 0.5; });
    } else {
      track.models.forEach(m => { m.mu /= norm; });
    }
    track.models.forEach((m, j) => { m.state = results[j].state; m.P = results[j].P; });
    const nis = results.reduce((acc, r, j) => acc + track.models[j].mu * r.nis, 0);
    combineModels(track);
    return nis;
  }

  /*
   * One tracker instance. `sensors` lists which sensor names it consumes,
   * which is how the radar-only baseline reuses exactly the same code.
   */
  function createTracker(opts, sensors) {
    const tracker = {
      opts,
      sensors,
      tracks: [],
      nextId: 1,
      stats: { initiated: 0, confirmed: 0, deleted: 0, nisSum: 0, nisCount: 0 },
      log: [], // {time, measurements, snapshot} for retrodiction replay
      processScan(measurements, scanTime) {
        // Out-of-sequence (delayed) scan: roll back to the snapshot taken
        // before the first scan after the measurement timestamp, insert
        // this scan at its true time, then re-filter the buffered scans.
        const measTime = measurements.length
          ? Math.min.apply(null, measurements.map(m => m.t)) : scanTime;
        // 0.25 s threshold: below one radar period, treating a scan as
        // current costs less error than a rollback; above it, updating at
        // the wrong time would corrupt velocity and NIS.
        if (measurements.length && scanTime - measTime > 0.25 && this.log.length) {
          const idx = this.log.findIndex(e => e.time > measTime + 1e-9);
          if (idx >= 0) {
            const later = this.log.slice(idx);
            const snap = this.log[idx].snapshot;
            this.tracks = cloneTracks(snap.tracks);
            this.nextId = snap.nextId;
            this.stats = Object.assign({}, snap.stats);
            this.log = this.log.slice(0, idx);
            this.processScanInternal(measurements, measTime);
            for (const e of later) this.processScanInternal(e.measurements, e.time);
            return;
          }
        }
        this.processScanInternal(measurements, scanTime);
      },
      processScanInternal(measurements, scanTime) {
        const o = this.opts;
        if (o.cameraDelay > 0) this.log.push({
          time: scanTime,
          measurements,
          snapshot: {
            tracks: cloneTracks(this.tracks),
            nextId: this.nextId,
            stats: Object.assign({}, this.stats)
          }
        });
        // Keep a 6 s retrodiction buffer: bounds memory and replay cost,
        // and caps supported delay at 6 s — a later scan is applied at
        // arrival time instead of rolled back (documented limit).
        while (this.log.length > 2 && scanTime - this.log[0].time > 6) this.log.shift();

        for (const tr of this.tracks) predictTrackTo(tr, scanTime, o);

        // Gated cost matrix, Hungarian optimal assignment. Dummy
        // rows/columns are priced exactly at the gate, so leaving a track
        // or measurement unmatched costs the same as the worst admissible
        // pairing: the optimiser only pairs when pairing is genuinely
        // cheaper than declaring a miss / new track. Hungarian (global
        // optimum) replaces greedy NN, which can steal a measurement from
        // a track that has no alternative; JPDA/MHT would price the
        // ambiguity itself and remain future work.
        const T = this.tracks.length, M = measurements.length;
        const usedT = new Set(), usedM = new Set();
        if (T > 0 && M > 0) {
          const N = T + M, BIG = 1e9;
          const cost = Array.from({ length: N }, () => new Array(N).fill(BIG));
          for (let ti = 0; ti < T; ti++) {
            const tr = this.tracks[ti];
            for (let mi = 0; mi < M; mi++) {
              const d2 = mahalanobis2(tr.state, tr.P, measurements[mi].z, measurements[mi].R);
              if (d2 <= o.gateChi2) cost[ti][mi] = d2;
            }
            for (let d = 0; d < T; d++) cost[ti][M + d] = o.gateChi2;
          }
          for (let d = 0; d < M; d++) {
            for (let mi = 0; mi < M; mi++) cost[T + d][mi] = o.gateChi2;
            for (let dd = 0; dd < T; dd++) cost[T + d][M + dd] = 0;
          }
          const assignment = hungarian(cost);
          for (let ti = 0; ti < T; ti++) {
            const mi = assignment[ti];
            if (mi < 0 || mi >= M || cost[ti][mi] >= BIG) continue;
            usedT.add(ti); usedM.add(mi);
            const tr = this.tracks[ti];
            const nis = immUpdate(tr, measurements[mi].z, measurements[mi].R, o);
            if (nis !== null) { this.stats.nisSum += nis; this.stats.nisCount++; }
            tr.hits++; tr.misses = 0; tr.lastSensor = measurements[mi].sensor;
            tr.lastHitTime = scanTime;
          }
        }
        // Time-based confirmation/deletion: identical rules in seconds for
        // the fused tracker (7 scans/s) and the radar-only baseline (2/s),
        // so scan rate cannot bias the comparison.
        const survivors = [];
        for (let ti = 0; ti < this.tracks.length; ti++) {
          const tr = this.tracks[ti];
          if (!usedT.has(ti)) tr.misses++;
          if (!tr.confirmed && tr.hits >= o.confirmHits &&
              scanTime - tr.bornAt >= o.confirmMinAgeSec) {
            tr.confirmed = true; this.stats.confirmed++;
          }
          const sinceHit = scanTime - tr.lastHitTime;
          const limit = tr.confirmed ? o.deleteConfirmedSec : o.deleteTentativeSec;
          const outside = tr.state[0] < WORLD.minX || tr.state[0] > WORLD.maxX ||
                          tr.state[1] < WORLD.minY || tr.state[1] > WORLD.maxY;
          if (sinceHit > limit || outside) {
            this.stats.deleted++; continue;
          }
          survivors.push(tr);
        }
        this.tracks = survivors;
        // Initiate from unmatched measurements (inhibited near confirmed
        // tracks so a gated-out detection cannot spawn a duplicate).
        for (let mi = 0; mi < M; mi++) {
          if (usedM.has(mi)) continue;
          const m = measurements[mi];
          // 25 m inhibition ~ 4x radar range sigma: closer than that, an
          // unmatched detection is far more likely a gated-out hit of the
          // confirmed track than a new target, and initiating would
          // create the duplicate the metrics then count as false.
          const nearConfirmed = this.tracks.some(tr => tr.confirmed &&
            Math.hypot(tr.state[0] - m.z[0], tr.state[1] - m.z[1]) < 25);
          if (nearConfirmed) continue;
          const tr = initModels(createTrack(this.nextId++, m.z, m.R, scanTime, m.sensor));
          this.tracks.push(tr);
          this.stats.initiated++;
        }
        // Duplicate merge: confirmed tracks <15 m apart with similar
        // velocity are one target tracked twice (e.g. re-acquired after
        // occlusion while the coasted track survived); keep the older.
        // The velocity condition protects genuinely crossing targets,
        // which are close in position but not in velocity.
        const merged = [];
        for (const tr of this.tracks) {
          const dup = tr.confirmed && merged.some(k => k.confirmed &&
            Math.hypot(k.state[0] - tr.state[0], k.state[1] - tr.state[1]) < 15 &&
            Math.hypot(k.state[2] - tr.state[2], k.state[3] - tr.state[3]) < 6);
          if (dup) { this.stats.deleted++; continue; }
          merged.push(tr);
        }
        this.tracks = merged;
        for (const tr of this.tracks) {
          if (tr.confirmed) {
            tr.history.push({ x: tr.state[0], y: tr.state[1], t: scanTime });
            if (tr.history.length > 240) tr.history.shift();
          }
        }
      }
    };
    return tracker;
  }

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

  // Metrics sampled at fixed 2 Hz (radar scans) for every tracker, so the
  // fused tracker's higher scan rate cannot weight its scores differently.
  // Track-to-truth matching is one-to-one (greedy by ascending distance,
  // 60 m cutoff): one truth can never credit two tracks. GOSPA (c=60 m,
  // p=2, alpha=2) penalises localisation, false tracks and missed targets
  // in one number; identity switches and track purity price association
  // errors directly. A "false track" is a confirmed track matched to no
  // truth at a sample; a "duplicate" is a second confirmed track near an
  // already-matched truth, which one-to-one matching counts as false.
  function accumulateMetrics(sim) {
    if (sim.time < 8) return; // warm-up excluded (stated beside headline numbers)
    const m = sim.metrics;
    const alive = sim.targets.filter(t => t.alive);
    const CUTOFF = 60;
    const score = (tracker, kind) => {
      const confirmed = tracker.tracks.filter(tr => tr.confirmed);
      const pairs = [];
      confirmed.forEach((tr, ti) => {
        alive.forEach((tg, gi) => {
          const dx = tr.state[0] - tg.x, dy = tr.state[1] - tg.y;
          const d2 = dx * dx + dy * dy;
          if (d2 <= CUTOFF * CUTOFF) pairs.push({ ti, gi, d2 });
        });
      });
      pairs.sort((a, b) => a.d2 - b.d2);
      const usedT = new Set(), usedG = new Set(), matches = [];
      for (const pr of pairs) {
        if (usedT.has(pr.ti) || usedG.has(pr.gi)) continue;
        usedT.add(pr.ti); usedG.add(pr.gi); matches.push(pr);
      }
      let gospaSq = 0;
      for (const pr of matches) {
        const tr = confirmed[pr.ti], tg = alive[pr.gi];
        gospaSq += pr.d2;
        if (kind === 'fusion') {
          m.errSqSum += pr.d2; m.errCount++;
          const Pinv = invert4(tr.P);
          if (Pinv) {
            const e = [tr.state[0] - tg.x, tr.state[1] - tg.y,
                       tr.state[2] - tg.vx, tr.state[3] - tg.vy];
            let nees = 0;
            for (let i = 0; i < 4; i++)
              for (let j = 0; j < 4; j++) nees += e[i] * Pinv[i][j] * e[j];
            if (isFinite(nees) && nees < 1e6) { m.neesSum += nees; m.neesCount++; m.neesValues.push(nees); }
          }
          const idn = m.identity;
          if (idn.last[tr.id] !== undefined && idn.last[tr.id] !== tg.id) idn.switches++;
          idn.last[tr.id] = tg.id;
          idn.counts[tr.id] = idn.counts[tr.id] || {};
          idn.counts[tr.id][tg.id] = (idn.counts[tr.id][tg.id] || 0) + 1;
          idn.matched++;
        } else if (kind === 'radar') {
          m.baseErrSqSum += pr.d2; m.baseErrCount++;
        } else {
          m.camErrSqSum += pr.d2; m.camErrCount++;
        }
      }
      const falseCount = confirmed.length - matches.length;
      const missedCount = alive.length - matches.length;
      gospaSq += (CUTOFF * CUTOFF / 2) * (falseCount + missedCount);
      if (kind === 'fusion') {
        m.gospaSqSum += gospaSq; m.gospaCount++;
        m.falseTrackScans += falseCount;
        m.confirmedTrackScans += confirmed.length;
      } else if (kind === 'radar') m.baseGospaSqSum += gospaSq;
      else m.camGospaSqSum += gospaSq;
      return matches.length;
    };
    score(sim.baseline, 'radar');
    score(sim.cameraBaseline, 'camera');
    const matched = score(sim.fusion, 'fusion');
    if (alive.length > 0) {
      m.continuitySum += Math.min(1, matched / alive.length);
      m.continuityCount++;
    }
  }

  function summarise(sim) {
    const m = sim.metrics;
    const rmse = m.errCount ? Math.sqrt(m.errSqSum / m.errCount) : null;
    const baseRmse = m.baseErrCount ? Math.sqrt(m.baseErrSqSum / m.baseErrCount) : null;
    return {
      time: sim.time,
      rmse,
      baselineRmse: baseRmse,
      improvementPct: (rmse !== null && baseRmse)
        ? 100 * (1 - rmse / baseRmse) : null,
      meanNees: m.neesCount ? m.neesSum / m.neesCount : null,
      medianNees: m.neesValues.length
        ? m.neesValues.slice().sort((a, b) => a - b)[Math.floor(m.neesValues.length / 2)]
        : null,
      p90Nees: m.neesValues.length
        ? m.neesValues.slice().sort((a, b) => a - b)[Math.floor(m.neesValues.length * 0.9)]
        : null,
      meanNis: sim.fusion.stats.nisCount
        ? sim.fusion.stats.nisSum / sim.fusion.stats.nisCount : null,
      continuity: m.continuityCount ? m.continuitySum / m.continuityCount : null,
      falseTrackRate: m.confirmedTrackScans
        ? m.falseTrackScans / m.confirmedTrackScans : 0,
      cameraRmse: m.camErrCount ? Math.sqrt(m.camErrSqSum / m.camErrCount) : null,
      gospa: m.gospaCount ? Math.sqrt(m.gospaSqSum / m.gospaCount) : null,
      baselineGospa: m.gospaCount ? Math.sqrt(m.baseGospaSqSum / m.gospaCount) : null,
      cameraGospa: m.gospaCount ? Math.sqrt(m.camGospaSqSum / m.gospaCount) : null,
      identitySwitches: m.identity.switches,
      trackPurity: (() => {
        let dom = 0;
        for (const id in m.identity.counts)
          dom += Math.max.apply(null, Object.values(m.identity.counts[id]));
        return m.identity.matched ? dom / m.identity.matched : null;
      })(),
      confirmedTracks: sim.fusion.tracks.filter(t => t.confirmed).length,
      tentativeTracks: sim.fusion.tracks.filter(t => !t.confirmed).length,
      deletedTracks: sim.fusion.stats.deleted,
      avgStepMs: m.steps ? m.processMs / m.steps : 0
    };
  }

  function snapshot(sim) {
    return {
      time: sim.time,
      targets: sim.targets.filter(t => t.alive)
        .map(t => ({ id: t.id, x: t.x, y: t.y, vx: t.vx, vy: t.vy })),
      measurements: sim.lastMeasurements.map(m => ({
        x: m.z[0], y: m.z[1], sensor: m.sensor, clutter: m.truthId === null
      })),
      tracks: sim.fusion.tracks.map(tr => ({
        id: tr.id, x: tr.state[0], y: tr.state[1],
        vx: tr.state[2], vy: tr.state[3],
        confirmed: tr.confirmed, hits: tr.hits, misses: tr.misses,
        lastSensor: tr.lastSensor,
        // 2-sigma position ellipse from the covariance block.
        ellipse: ellipseFromCov(tr.P),
        history: tr.history.slice()
      })),
      sensorStatus: Object.assign({}, sim.sensorStatus),
      occlusion: sim.scenario.occlusion,
      summary: summarise(sim)
    };
  }

  function ellipseFromCov(P) {
    const a = P[0][0], b = P[0][1], c = P[1][1];
    const trace = a + c;
    const det = a * c - b * b;
    const disc = Math.sqrt(Math.max(0, trace * trace / 4 - det));
    const l1 = trace / 2 + disc, l2 = Math.max(0, trace / 2 - disc);
    const angle = 0.5 * Math.atan2(2 * b, a - c);
    return { rx: 2 * Math.sqrt(Math.max(0, l1)), ry: 2 * Math.sqrt(l2), angle };
  }

  // Headless run used by Monte Carlo and tests: fixed 20 Hz truth step.
  function runHeadless(userOpts, durationSec) {
    const sim = createSimulation(userOpts);
    const dt = 0.05;
    const steps = Math.round((durationSec || 40) / dt);
    for (let i = 0; i < steps; i++) sim.step(dt);
    return { summary: summarise(sim), sim };
  }

  const api = {
    WORLD, SCENARIOS, DEFAULTS,
    mulberry32, makeGaussian,
    kalmanPredict, kalmanUpdate, mahalanobis2, hungarian,
    createTracker, createSimulation, runHeadless, summarise
  };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  global.SensorFusion = api;
})(typeof window !== 'undefined' ? window : globalThis);
