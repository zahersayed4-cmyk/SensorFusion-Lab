/*
 * Generates docs/screenshot.svg: a deterministic illustrative diagram (not a browser screenshot) of the crowded
 * scenario at t = 18 s (seed 42), rendered from the simulation core.
 * Run: node scripts/snapshot-svg.js
 */
'use strict';
const fs = require('fs');
const path = require('path');
const SF = require('../src/sim.js');

const sim = SF.createSimulation({ scenario: 'crowded', seed: 42 });
for (let i = 0; i < 18 / 0.05; i++) sim.step(0.05);
const snap = sim.snapshot();
const W = SF.WORLD;
const width = 1000, height = 640;
const px = x => ((x - W.minX) / (W.maxX - W.minX) * width).toFixed(1);
const py = y => (height - (y - W.minY) / (W.maxY - W.minY) * height).toFixed(1);

let svg = '';
svg += '<svg xmlns="http://www.w3.org/2000/svg" width="' + width +
  '" height="' + height + '" viewBox="0 0 ' + width + ' ' + height + '">\n';
svg += '<rect width="100%" height="100%" fill="#0c0e10"/>\n';
for (let gx = W.minX; gx <= W.maxX; gx += 100) {
  svg += '<line x1="' + px(gx) + '" y1="0" x2="' + px(gx) + '" y2="' + height +
    '" stroke="rgba(255,255,255,0.05)"/>\n';
}
for (let gy = W.minY; gy <= W.maxY; gy += 100) {
  svg += '<line x1="0" y1="' + py(gy) + '" x2="' + width + '" y2="' + py(gy) +
    '" stroke="rgba(255,255,255,0.05)"/>\n';
}
svg += '<text x="18" y="34" fill="#e8e6e1" font-family="system-ui,sans-serif" ' +
  'font-size="22" font-weight="650">SensorFusion Lab — crowded scenario, t = 18 s</text>\n';
for (const tr of snap.tracks) {
  if (!tr.confirmed || tr.history.length < 2) continue;
  const pts = tr.history.map(h => px(h.x) + ',' + py(h.y)).join(' ');
  svg += '<polyline points="' + pts +
    '" fill="none" stroke="rgba(224,101,90,0.55)" stroke-width="1.6"/>\n';
}
for (const m of snap.measurements) {
  svg += m.sensor === 'radar'
    ? '<rect x="' + (px(m.x) - 3) + '" y="' + (py(m.y) - 3) +
      '" width="6" height="6" fill="#e0a458"/>\n'
    : '<circle cx="' + px(m.x) + '" cy="' + py(m.y) + '" r="3.5" fill="#4fb286"/>\n';
}
for (const t of snap.targets) {
  svg += '<circle cx="' + px(t.x) + '" cy="' + py(t.y) + '" r="4.5" fill="#f2f0ea"/>\n';
}
for (const tr of snap.tracks) {
  if (!tr.confirmed) continue;
  svg += '<circle cx="' + px(tr.x) + '" cy="' + py(tr.y) + '" r="5" fill="#e0655a"/>\n';
  svg += '<text x="' + (Number(px(tr.x)) + 8) + '" y="' + (Number(py(tr.y)) - 8) +
    '" fill="#e8e6e1" font-family="system-ui,sans-serif" font-size="12">T' +
    tr.id + '</text>\n';
}
svg += '<text x="18" y="' + (height - 16) + '" fill="#a7a49c" ' +
  'font-family="system-ui,sans-serif" font-size="13">' +
  'White: ground truth · Amber squares: radar · Green: camera · Red: fused tracks' +
  '</text>\n</svg>\n';

const out = path.join(__dirname, '..', 'docs', 'screenshot.svg');
fs.writeFileSync(out, svg);
console.log('Wrote ' + out);
