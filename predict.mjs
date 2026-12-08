// predict.mjs — one pass over the whole MPC Isolated Tracklet File (every station, every date) looking for other
// sightings of fitted candidates. Each fit state (fit.mjs --save) is moved in a straight line (gravity <3" over
// 120 days at 40+ au) and seen from Earth's centre (parallax of a station <0.2" at these distances).
// An ITF obs is a HIT when it falls inside tol(t) of the nearest state's prediction; then hits are grouped by
// tracklet and kept only if the tracklet's own rate matches the prediction's.
// usage: node predict.mjs <maxDays=150> <fit json…>
import zlib from 'node:zlib';
import fs from 'node:fs';
import readline from 'node:readline';

const MAXD = +process.argv[2];
const fits = process.argv.slice(3).map(f => JSON.parse(fs.readFileSync(f)));
const d2r = Math.PI / 180, eps = 23.4392911 * d2r;
const earthEq = mjd => {
  const n = mjd - 51544.5, L = (280.460 + 0.9856474 * n) * d2r, g = (357.528 + 0.9856003 * n) * d2r;
  const lam = L + (1.915 * Math.sin(g) + 0.020 * Math.sin(2 * g)) * d2r, R = 1.00014 - 0.01671 * Math.cos(g) - 0.00014 * Math.cos(2 * g);
  const x = -R * Math.cos(lam), y = -R * Math.sin(lam); return [x, y * Math.cos(eps), y * Math.sin(eps)];
};
const pred = (s, t0, t) => { const E = earthEq(t), v = [0, 1, 2].map(i => s.P0[i] + s.V[i] * (t - t0) - E[i]), r = Math.hypot(...v);
  return [(Math.atan2(v[1], v[0]) / d2r + 360) % 360, Math.asin(v[2] / r) / d2r]; };
const sepArcmin = (a1, d1, a2, d2) => 60 * Math.acos(Math.min(1, Math.sin(d1 * d2r) * Math.sin(d2 * d2r) + Math.cos(d1 * d2r) * Math.cos(d2 * d2r) * Math.cos((a1 - a2) * d2r))) / d2r;
// tolerance: 2' floor + spread of the fit states at t + 1' per 10 days outside the fitted arc (unseen radial motion)
const tol = (f, t, ps) => { const lo = f.obsT[0], hi = f.obsT.at(-1), out = t < lo ? lo - t : t > hi ? t - hi : 0;
  let spread = 0; for (const p of ps) spread = Math.max(spread, sepArcmin(p[0], p[1], ps[0][0], ps[0][1]));
  return 2 + spread + out / 10; };

const ra = s => { const [h, m, x] = s.trim().split(/\s+/).map(Number); return 15 * (h + m / 60 + x / 3600); };
const dec = s => { const sg = s[0] === '-' ? -1 : 1; const [d, m, x] = s.slice(1).trim().split(/\s+/).map(Number); return sg * (d + m / 60 + x / 3600); };
const mjd = (y, mo, d) => { const a = Math.floor((14 - mo) / 12), yy = y + 4800 - a, mm = mo + 12 * a - 3;
  return Math.floor(d) + Math.floor((153 * mm + 2) / 5) + 365 * yy + Math.floor(yy / 4) - Math.floor(yy / 100) + Math.floor(yy / 400) - 32045 - 2400001 + (d - Math.floor(d)); };

const hits = fits.map(() => new Map()); // tracklet id → obs[]
const own = new Set(['RL00jqX', 'RL021Rb', 'RL00jyK']);
const rl = readline.createInterface({ input: fs.createReadStream((process.env.MPC_ITF ?? 'itf.txt.gz')).pipe(zlib.createGunzip()) });
let n = 0;
for await (const l of rl) {
  if (l.length < 80) continue; n++;
  const y = +l.slice(15, 19); if (y < 2024) continue;
  const t = mjd(y, +l.slice(20, 22), +l.slice(23, 32));
  for (let k = 0; k < fits.length; k++) {
    const f = fits[k]; if (Math.abs(t - f.t0) > MAXD) continue;
    const o = { t, ra: ra(l.slice(32, 44)), dec: dec(l.slice(44, 56)) }; if (!Number.isFinite(o.ra + o.dec + t)) continue;
    const p0 = pred(f.best, f.t0, t); if (sepArcmin(o.ra, o.dec, p0[0], p0[1]) > 120) continue; // cheap reject
    const ps = [p0, ...f.states.map(s => pred(s, f.t0, t))];
    const best = Math.min(...ps.map(p => sepArcmin(o.ra, o.dec, p[0], p[1])));
    if (best > tol(f, t, ps)) continue;
    const id = l.slice(5, 12).trim(); if (own.has(id) && id === f.label) continue;
    if (!hits[k].has(id)) hits[k].set(id, []);
    hits[k].get(id).push({ ...o, stn: l.slice(77, 80), mag: l.slice(65, 71).trim(), sep: +best.toFixed(2), line: l });
  }
}
console.log(`ITF lines scanned ${n.toLocaleString()} (2024+ only, ±${MAXD} d of each fit)`);
fits.forEach((f, k) => {
  console.log(`\n== ${f.label} (t0 MJD ${f.t0.toFixed(2)}, best D ${f.best.D.toFixed(1)} au): ${hits[k].size} tracklet(s) with obs inside tolerance`);
  const rows = [...hits[k]].map(([id, obs]) => {
    obs.sort((a, b) => a.t - b.t); const a = obs[0], b = obs.at(-1), dt = b.t - a.t;
    const pa = pred(f.best, f.t0, a.t), pb = pred(f.best, f.t0, b.t || a.t + 1e-3);
    const cd = Math.cos(a.dec * d2r);
    const obsRate = dt > 0 ? [(b.ra - a.ra) * cd / dt, (b.dec - a.dec) / dt] : null;
    const prRate = dt > 0 ? [(pb[0] - pa[0]) * cd / dt, (pb[1] - pa[1]) / dt] : null;
    const rateErr = obsRate ? 3600 / 24 * Math.hypot(obsRate[0] - prRate[0], obsRate[1] - prRate[1]) : null; // "/hr
    return { id, n: obs.length, stns: [...new Set(obs.map(o => o.stn))].join(','), t: a.t.toFixed(3), dtHr: (dt * 24).toFixed(2), minSep: Math.min(...obs.map(o => o.sep)), rateErr: rateErr == null ? null : +rateErr.toFixed(2), mag: a.mag, obs };
  }).sort((p, q) => (p.rateErr ?? 99) - (q.rateErr ?? 99));
  for (const r of rows.slice(0, 15)) console.log(`  ${r.id} n=${r.n} stn ${r.stns} first MJD ${r.t} span ${r.dtHr}h  closest ${r.minSep}'  rate-miss ${r.rateErr ?? 'n/a (1 obs)'}"/hr  mag ${r.mag}`);
  fs.writeFileSync(`data/predict-${f.label}.json`, JSON.stringify(rows));
});

