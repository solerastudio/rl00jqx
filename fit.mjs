// fit.mjs — distance from a short arc: straight-line heliocentric motion (gravity moves a TNO <0.5" in a month)
// seen from a moving Earth. For each trial geocentric distance D, Gauss-Newton fits ra0, dec0 and velocity (3);
// the RMS-vs-D curve is the answer: Earth's parallax over the arc is what pins D. Bound check: |v| vs escape speed.
// usage: node fit.mjs <id> <couch month> [more months…]    |   node fit.mjs --ed138 <mjdFrom> <mjdTo>   (control)
import fs from 'node:fs';
const d2r = Math.PI / 180, eps = 23.4392911 * d2r, GM = 2.959122e-4; // au^3/day^2
const earthEq = mjd => { // heliocentric Earth, equatorial J2000 (au), low-precision
  const n = mjd - 51544.5, L = (280.460 + 0.9856474 * n) * d2r, g = (357.528 + 0.9856003 * n) * d2r;
  const lam = L + (1.915 * Math.sin(g) + 0.020 * Math.sin(2 * g)) * d2r, R = 1.00014 - 0.01671 * Math.cos(g) - 0.00014 * Math.cos(2 * g);
  const x = -R * Math.cos(lam), y = -R * Math.sin(lam);
  return [x, y * Math.cos(eps), y * Math.sin(eps)];
};
const unit = (ra, dec) => [Math.cos(dec * d2r) * Math.cos(ra * d2r), Math.cos(dec * d2r) * Math.sin(ra * d2r), Math.sin(dec * d2r)];

let obs, label;
const a = process.argv.slice(2).filter((x, i, all) => (x === '--ed138' || !x.startsWith('--')) && all[i - 1] !== '--extra');
if (a[0] === '--ed138') {
  const j = JSON.parse(fs.readFileSync('data/ed138-mpc-obs-2026-10-30.json'))[0].ADES_DF;
  obs = j.filter(o => o.stn === 'X05').map(o => ({ t: Date.parse(o.obstime) / 864e5 + 40587, ra: +o.ra, dec: +o.dec }))
    .filter(o => o.t >= +a[1] && o.t <= +a[2]); label = `ED138 X05 ${a[1]}-${a[2]}`;
} else {
  const ids = a[0].split('+'); // id1+id2 joins tracklets the MPC left apart (same object, different nights)
  obs = a.slice(1).flatMap(m => JSON.parse(fs.readFileSync(`data/couch-${m.includes('-') ? m : '2026-' + m}.json`)).filter(x => ids.includes(x.id)).flatMap(x => x.obs));
  label = a[0];
}
// --extra <json> (2026-10-31, narrow-track test rule B): add positions measured elsewhere, [{t, ra, dec}], equal weight.
const xi = process.argv.indexOf('--extra');
if (xi > 0) { const ex = JSON.parse(fs.readFileSync(process.argv[xi + 1])); obs.push(...ex); label += '+' + ex.length + 'extra'; }
obs.sort((p, q) => p.t - q.t);
const t0 = obs[0].t, E = obs.map(o => earthEq(o.t)), E0 = earthEq(t0);

// --tangent: velocity only across the line of sight (Bernstein & Khushalani's gamma-dot = 0); a short arc cannot
// see radial motion, and leaving it free lets it trade against D (first runs went unbound, v > v_esc).
const TAN = process.argv.includes('--tangent');
const vel = p => { if (!TAN) return [p[2], p[3], p[4]];
  const r = p[0] * d2r, d = p[1] * d2r, eA = [-Math.sin(r), Math.cos(r), 0], eD = [-Math.sin(d) * Math.cos(r), -Math.sin(d) * Math.sin(r), Math.cos(d)];
  return [0, 1, 2].map(i => p[2] * eA[i] + p[3] * eD[i]); };
const model = (p, D) => obs.map((o, k) => { // p = [ra0, dec0, vx, vy, vz] or [ra0, dec0, vA, vD] with --tangent
  const u = unit(p[0], p[1]), dt = o.t - t0, V = vel(p);
  const P = [0, 1, 2].map(i => E0[i] + D * u[i] + V[i] * dt);
  const v = P.map((x, i) => x - E[k][i]), r = Math.hypot(...v);
  return [Math.atan2(v[1], v[0]) / d2r, Math.asin(v[2] / r) / d2r];
});
const resid = (p, D) => model(p, D).flatMap(([ra, dec], k) => {
  let dra = ra - obs[k].ra; dra -= 360 * Math.round(dra / 360);
  return [dra * Math.cos(obs[k].dec * d2r) * 3600, (dec - obs[k].dec) * 3600];
});
const solve = (A, b) => { // small dense normal equations
  const n = b.length; A = A.map((r, i) => [...r, b[i]]);
  for (let i = 0; i < n; i++) { let m = i; for (let k = i + 1; k < n; k++) if (Math.abs(A[k][i]) > Math.abs(A[m][i])) m = k;
    [A[i], A[m]] = [A[m], A[i]]; for (let k = i + 1; k < n; k++) { const f = A[k][i] / A[i][i]; for (let j = i; j <= n; j++) A[k][j] -= f * A[i][j]; } }
  const x = Array(n).fill(0); for (let i = n - 1; i >= 0; i--) { let s = A[i][n]; for (let j = i + 1; j < n; j++) s -= A[i][j] * x[j]; x[i] = s / A[i][i]; } return x;
};
const fitAt = D => {
  let p = TAN ? [obs[0].ra, obs[0].dec, 0, 0] : [obs[0].ra, obs[0].dec, 0, 0, 0];
  const h = TAN ? [1e-6, 1e-6, 1e-7, 1e-7] : [1e-6, 1e-6, 1e-7, 1e-7, 1e-7];
  for (let it = 0; it < 30; it++) {
    const r = resid(p, D), J = h.map((hh, j) => { const q = [...p]; q[j] += hh; return resid(q, D).map((x, k) => (x - r[k]) / hh); });
    const JTJ = J.map(a => J.map(b => a.reduce((s, x, k) => s + x * b[k], 0))), JTr = J.map(a => a.reduce((s, x, k) => s + x * r[k], 0));
    const dp = solve(JTJ, JTr.map(x => -x)); p = p.map((x, j) => x + dp[j]);
    if (Math.max(...dp.map((x, j) => Math.abs(x / h[j]))) < 1e-3) break;
  }
  const r = resid(p, D), rms = Math.sqrt(r.reduce((s, x) => s + x * x, 0) / r.length);
  const u = unit(p[0], p[1]), rh = Math.hypot(...[0, 1, 2].map(i => E0[i] + D * u[i]));
  return { D, rms, rh, vRatio: Math.hypot(...vel(p)) / Math.sqrt(2 * GM / rh), P0: [0, 1, 2].map(i => E0[i] + D * unit(p[0], p[1])[i]), V: vel(p) };
};

const nights = new Set(obs.map(o => Math.floor(o.t))).size;
console.log(`${label}: ${obs.length} obs, ${nights} nights, arc ${(obs.at(-1).t - t0).toFixed(1)} d`);
const grid = []; for (let D = 5; D <= 120; D *= 1.01) grid.push(fitAt(D));
const best = grid.reduce((m, g) => g.rms < m.rms ? g : m);
console.log(`best D ${best.D.toFixed(1)} au (r ${best.rh.toFixed(1)}), rms ${best.rms.toFixed(3)}", |v|/v_esc ${best.vRatio.toFixed(2)}`);
const ok = grid.filter(g => g.rms <= best.rms * 1.1 + 0.02);
console.log(`D where rms within 10% (+0.02") of best: ${ok[0].D.toFixed(1)}–${ok.at(-1).D.toFixed(1)} au; bound (v<v_esc) part: ${(() => { const b = ok.filter(g => g.vRatio < 1); return b.length ? b[0].D.toFixed(1) + '–' + b.at(-1).D.toFixed(1) : 'none'; })()}`);
// --save: the heliocentric states (P0 at t0, V) for every bound D inside the ok range → data/fit-<label>.json, for predict.mjs
if (process.argv.includes('--save')) {
  const keep = ok.filter(g => g.vRatio < 1);
  fs.writeFileSync(`data/fit-${label.replace(/\W+/g, '_')}.json`, JSON.stringify({ label, t0, n: obs.length, best: { D: best.D, P0: best.P0, V: best.V },
    states: keep.map(g => ({ D: g.D, rms: g.rms, P0: g.P0, V: g.V })), obsT: obs.map(o => o.t) }));
  console.log(`saved ${keep.length} states → data/fit-${label.replace(/\W+/g, '_')}.json`);
}
for (const g of grid.filter((_, i) => i % 8 === 0)) console.log(`  D ${g.D.toFixed(1).padStart(5)}  rms ${g.rms.toFixed(3)}"  v/vesc ${g.vRatio.toFixed(2)}`);
