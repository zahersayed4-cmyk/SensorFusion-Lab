/* SensorFusion Lab — browser UI. All tracking logic lives in sim.js. */
(function () {
  'use strict';
  var SF = window.SensorFusion;
  var canvas = document.getElementById('scene');
  var ctx = canvas.getContext('2d');
  var W = SF.WORLD;

  var els = {};
  ['ctl-scenario', 'ctl-seed', 'ctl-play', 'ctl-reset', 'ctl-noise',
   'ctl-dropout', 'ctl-clutter', 'ctl-delay', 'ctl-speed',
   'v-noise', 'v-dropout', 'v-clutter', 'v-delay', 'v-speed',
   'tgl-truth', 'tgl-meas', 'tgl-ellipse', 'tgl-trails',
   'm-rmse', 'm-base', 'm-improve', 'm-tracks', 'm-cont', 'm-false',
   'm-nis', 'm-step', 'status-radar', 'status-camera', 'clock'
  ].forEach(function (id) { els[id] = document.getElementById(id); });

  var sim = null;
  var playing = true;
  var speed = 1;
  var measFade = []; // recent measurements with age, for a fading render

  function readOpts() {
    return {
      scenario: els['ctl-scenario'].value,
      seed: parseInt(els['ctl-seed'].value, 10) || 42,
      noiseScale: parseFloat(els['ctl-noise'].value),
      dropoutRate: parseFloat(els['ctl-dropout'].value),
      clutterPerScan: parseFloat(els['ctl-clutter'].value),
      cameraDelay: parseFloat(els['ctl-delay'].value)
    };
  }

  function reset() {
    sim = SF.createSimulation(readOpts());
    measFade = [];
    updateLabels();
  }

  function updateLabels() {
    els['v-noise'].textContent = parseFloat(els['ctl-noise'].value).toFixed(1);
    els['v-dropout'].textContent =
      Math.round(parseFloat(els['ctl-dropout'].value) * 100) + '%';
    els['v-clutter'].textContent = parseFloat(els['ctl-clutter'].value).toFixed(1);
    els['v-delay'].textContent = parseFloat(els['ctl-delay'].value).toFixed(1);
    els['v-speed'].textContent = speed;
  }

  // World (metres) -> canvas pixels.
  function px(x) { return (x - W.minX) / (W.maxX - W.minX) * canvas.width; }
  function py(y) { return canvas.height - (y - W.minY) / (W.maxY - W.minY) * canvas.height; }
  function scaleX(m) { return m / (W.maxX - W.minX) * canvas.width; }

  function draw(snap) {
    ctx.clearRect(0, 0, canvas.width, canvas.height);

    // Grid every 100 m.
    ctx.strokeStyle = 'rgba(255,255,255,0.05)';
    ctx.lineWidth = 1;
    ctx.beginPath();
    for (var gx = W.minX; gx <= W.maxX; gx += 100) {
      ctx.moveTo(px(gx), 0); ctx.lineTo(px(gx), canvas.height);
    }
    for (var gy = W.minY; gy <= W.maxY; gy += 100) {
      ctx.moveTo(0, py(gy)); ctx.lineTo(canvas.width, py(gy));
    }
    ctx.stroke();

    // Occlusion zone.
    if (snap.occlusion) {
      var o = snap.occlusion;
      ctx.fillStyle = 'rgba(224,101,90,0.08)';
      ctx.strokeStyle = 'rgba(224,101,90,0.45)';
      ctx.setLineDash([6, 5]);
      ctx.fillRect(px(o.minX), py(o.maxY), px(o.maxX) - px(o.minX), py(o.minY) - py(o.maxY));
      ctx.strokeRect(px(o.minX), py(o.maxY), px(o.maxX) - px(o.minX), py(o.minY) - py(o.maxY));
      ctx.setLineDash([]);
      ctx.fillStyle = 'rgba(224,101,90,0.85)';
      ctx.font = '13px system-ui, sans-serif';
      ctx.fillText('camera occlusion', px(o.minX) + 8, py(o.maxY) + 18);
    }

    // Sensor at origin.
    ctx.fillStyle = '#e8e6e1';
    ctx.beginPath();
    ctx.moveTo(px(0), py(0) - 8); ctx.lineTo(px(0) - 6, py(0) + 6); ctx.lineTo(px(0) + 6, py(0) + 6);
    ctx.closePath(); ctx.fill();
    ctx.font = '12px system-ui, sans-serif';
    ctx.fillStyle = 'rgba(232,230,225,0.7)';
    ctx.fillText('sensors', px(0) + 10, py(0) + 4);

    // Measurements (fading).
    if (els['tgl-meas'].checked) {
      for (var i = 0; i < measFade.length; i++) {
        var m = measFade[i];
        var alpha = Math.max(0, 0.9 - m.age * 1.4);
        if (alpha <= 0) continue;
        if (m.sensor === 'radar') {
          ctx.fillStyle = 'rgba(224,164,88,' + alpha + ')';
          ctx.fillRect(px(m.x) - 3, py(m.y) - 3, 6, 6);
        } else {
          ctx.fillStyle = 'rgba(79,178,134,' + alpha + ')';
          ctx.beginPath(); ctx.arc(px(m.x), py(m.y), 3.5, 0, Math.PI * 2); ctx.fill();
        }
      }
    }

    // Ground truth.
    if (els['tgl-truth'].checked) {
      ctx.fillStyle = '#f2f0ea';
      snap.targets.forEach(function (t) {
        ctx.beginPath(); ctx.arc(px(t.x), py(t.y), 4.5, 0, Math.PI * 2); ctx.fill();
      });
    }

    // Tracks.
    snap.tracks.forEach(function (tr) {
      if (els['tgl-trails'].checked && tr.history.length > 1) {
        ctx.strokeStyle = tr.confirmed
          ? 'rgba(224,101,90,0.55)' : 'rgba(224,101,90,0.18)';
        ctx.lineWidth = 1.6;
        ctx.beginPath();
        tr.history.forEach(function (h, idx) {
          if (idx === 0) ctx.moveTo(px(h.x), py(h.y));
          else ctx.lineTo(px(h.x), py(h.y));
        });
        ctx.stroke();
      }
      if (els['tgl-ellipse'].checked && tr.confirmed) {
        ctx.strokeStyle = 'rgba(224,101,90,0.5)';
        ctx.lineWidth = 1.2;
        ctx.beginPath();
        ctx.ellipse(px(tr.x), py(tr.y),
          Math.max(2, scaleX(tr.ellipse.rx)), Math.max(2, scaleX(tr.ellipse.ry)),
          -tr.ellipse.angle, 0, Math.PI * 2);
        ctx.stroke();
      }
      // Velocity vector.
      ctx.strokeStyle = 'rgba(224,101,90,0.8)';
      ctx.lineWidth = 1.6;
      ctx.beginPath();
      ctx.moveTo(px(tr.x), py(tr.y));
      ctx.lineTo(px(tr.x + tr.vx * 2.2), py(tr.y + tr.vy * 2.2));
      ctx.stroke();
      // Track marker + id.
      ctx.fillStyle = tr.confirmed ? '#e0655a' : 'rgba(224,101,90,0.35)';
      ctx.beginPath(); ctx.arc(px(tr.x), py(tr.y), tr.confirmed ? 5 : 3.5, 0, Math.PI * 2); ctx.fill();
      if (tr.confirmed) {
        ctx.fillStyle = 'rgba(232,230,225,0.9)';
        ctx.font = '12px system-ui, sans-serif';
        ctx.fillText('T' + tr.id, px(tr.x) + 8, py(tr.y) - 8);
      }
    });
  }

  function fmt(v, digits) {
    return (v === null || v === undefined || !isFinite(v)) ? '–' : v.toFixed(digits);
  }

  function updatePanels(snap) {
    var s = snap.summary;
    els['m-rmse'].textContent = fmt(s.rmse, 1);
    els['m-base'].textContent = fmt(s.baselineRmse, 1);
    els['m-improve'].textContent =
      s.improvementPct === null ? '–' : Math.round(s.improvementPct) + '%';
    els['m-tracks'].textContent = s.confirmedTracks +
      (s.tentativeTracks ? ' (+' + s.tentativeTracks + ' tentative)' : '');
    els['m-cont'].textContent =
      s.continuity === null ? '–' : Math.round(s.continuity * 100) + '%';
    els['m-false'].textContent = Math.round(s.falseTrackRate * 100) + '%';
    els['m-nis'].textContent = fmt(s.meanNis, 2);
    els['m-step'].textContent = fmt(s.avgStepMs, 2);
    els['clock'].textContent = 't = ' + snap.time.toFixed(1) + ' s';
    ['radar', 'camera'].forEach(function (name) {
      var el = els['status-' + name];
      var ok = snap.sensorStatus[name] === 'ok';
      el.textContent = (name === 'radar' ? 'Radar' : 'Camera') + (ok ? ' OK' : ' DROPOUT');
      el.className = 'pill ' + (ok ? 'ok' : 'bad');
    });
  }

  var lastTs = null;
  var lastMeasTime = -1;
  var accumulator = 0;
  function frame(ts) {
    requestAnimationFrame(frame);
    if (lastTs === null) lastTs = ts;
    var wallDt = Math.min(0.1, (ts - lastTs) / 1000);
    lastTs = ts;
    if (playing) {
      // Fixed 20 Hz simulation steps via a time accumulator, so speed 1
      // is real time regardless of display refresh rate.
      accumulator += wallDt * speed;
      var steps = Math.floor(accumulator / 0.05);
      accumulator -= steps * 0.05;
      for (var i = 0; i < steps; i++) sim.step(0.05);
      var snap0 = sim.snapshot();
      if (snap0.time !== lastMeasTime) {
        lastMeasTime = snap0.time;
        snap0.measurements.forEach(function (m) {
          measFade.push({ x: m.x, y: m.y, sensor: m.sensor, age: 0 });
        });
      }
      measFade.forEach(function (m) { m.age += wallDt; });
      measFade = measFade.filter(function (m) { return m.age < 0.7; });
      draw(snap0);
      updatePanels(snap0);
    }
  }

  els['ctl-play'].addEventListener('click', function () {
    playing = !playing;
    els['ctl-play'].textContent = playing ? 'Pause' : 'Play';
  });
  els['ctl-reset'].addEventListener('click', reset);
  els['ctl-scenario'].addEventListener('change', reset);
  els['ctl-seed'].addEventListener('change', reset);
  ['ctl-noise', 'ctl-dropout', 'ctl-clutter', 'ctl-delay'].forEach(function (id) {
    els[id].addEventListener('input', updateLabels);
    els[id].addEventListener('change', reset);
  });
  els['ctl-speed'].addEventListener('input', function () {
    speed = parseFloat(els['ctl-speed'].value);
    updateLabels();
  });
  ['tgl-truth', 'tgl-meas', 'tgl-ellipse', 'tgl-trails'].forEach(function (id) {
    els[id].addEventListener('change', function () { draw(sim.snapshot()); });
  });

  // Exposed for automated browser tests.
  window.__sensorFusionLab = {
    getSim: function () { return sim; },
    reset: reset,
    snapshot: function () { return sim.snapshot(); }
  };

  reset();
  requestAnimationFrame(frame);
})();
