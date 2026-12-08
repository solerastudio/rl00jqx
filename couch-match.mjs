// couch-match.mjs — match EVERY tracklet of a couch month against the full MPC orbit catalogue.
// Per night: propagate all ~1.5M orbits once (two-body, low-precision Earth; ED138 control 0.47'), keep those
// within 1.5 deg of any tracklet that night, then re-propagate those at each tracklet's exact time.
// MATCH = predicted within POS' AND predicted rate within RATE"/hr of the tracklet's own rate.
// usage: node couch-match.mjs <YYYY-MM> [POS=10] [RATE=5]
import fs from 'node:fs';
import zlib from 'node:zlib';
const [YM, POS = 10, RATE = 5] = [process.argv[2], +(process.argv[3] ?? 10), +(process.argv[4] ?? 5)];
const d2r = Math.PI / 180, eps = 23.4392911 * d2r, ce = Math.cos(eps), se = Math.sin(eps);

const unpack = c => (c >= '0' && c <= '9') ? +c : c.charCodeAt(0) - 55;
const epochMJD = p => { const y = { I: 1800, J: 1900, K: 2000 }[p[0]] + +p.slice(1, 3), m = unpack(p[3]), d = unpack(p[4]);
  const a = Math.floor((14 - m) / 12), yy = y + 4800 - a, mm = m + 12 * a - 3;
  return d + Math.floor((153 * mm + 2) / 5) + 365 * yy + Math.floor(yy / 4) - Math.floor(yy / 100) + Math.floor(yy / 400) - 32045 - 2400001; };
const earth = mjd => { const n = mjd - 51544.5, L = (280.460 + 0.9856474 * n) * d2r, g = (357.528 + 0.9856003 * n) * d2r;
  const lam = L + (1.915 * Math.sin(g) + 0.020 * Math.sin(2 * g)) * d2r, R = 1.00014 - 0.01671 * Math.cos(g) - 0.00014 * Math.cos(2 * g);
  return [-R * Math.cos(lam), -R * Math.sin(lam), 0]; };

// orbits → typed arrays
const txt = zlib.gunzipSync(fs.readFileSync((process.env.MPC_ORBITS ?? 'MPCORB.DAT.gz'))).toString('latin1').split('\n');
const N0 = txt.length, EP = new Float64Array(N0), M0 = new Float64Array(N0), Nn = new Float64Array(N0), A = new Float64Array(N0), Ec = new Float64Array(N0);
const PX = new Float64Array(N0 * 3), QX = new Float64Array(N0 * 3), names = []; let N = 0;
for (const l of txt) {
  if (l.length < 103 || !/^[IJK]\d\d[1-9A-C][1-9A-V]$/.test(l.slice(20, 25))) continue;
  const a = +l.slice(92, 103), e = +l.slice(70, 79); if (!(a > 0) || !(e < 1)) continue;
  const w = +l.slice(37, 46) * d2r, O = +l.slice(48, 57) * d2r, i = +l.slice(59, 68) * d2r;
  const cw = Math.cos(w), sw = Math.sin(w), cO = Math.cos(O), sO = Math.sin(O), ci = Math.cos(i), si = Math.sin(i);
  EP[N] = epochMJD(l.slice(20, 25)); M0[N] = +l.slice(26, 35) * d2r; Nn[N] = +l.slice(80, 91) * d2r; A[N] = a; Ec[N] = e;
  PX.set([cO * cw - sO * sw * ci, sO * cw + cO * sw * ci, sw * si], N * 3); QX.set([-cO * sw - sO * cw * ci, -sO * sw + cO * cw * ci, cw * si], N * 3);
  names.push(l.slice(166, 194).trim()); N++;
}
console.log(`orbits loaded ${N.toLocaleString()}`);
const radec = (k, mjd) => { const E = earth(mjd); let t = mjd, v;
  for (let it = 0; it < 2; it++) { const M = M0[k] + Nn[k] * (t - EP[k]), e = Ec[k]; let Ea = M;
    for (let j = 0; j < 30; j++) { const dE = (Ea - e * Math.sin(Ea) - M) / (1 - e * Math.cos(Ea)); Ea -= dE; if (Math.abs(dE) < 1e-10) break; }
    const x = A[k] * (Math.cos(Ea) - e), y = A[k] * Math.sqrt(1 - e * e) * Math.sin(Ea), b = k * 3;
    v = [PX[b] * x + QX[b] * y - E[0], PX[b + 1] * x + QX[b + 1] * y - E[1], PX[b + 2] * x + QX[b + 2] * y - E[2]]; t = mjd - Math.hypot(...v) * 0.0057755; }
  const X = v[0], Y = v[1] * ce - v[2] * se, Z = v[1] * se + v[2] * ce, r = Math.hypot(X, Y, Z);
  return [(Math.atan2(Y, X) / d2r + 360) % 360, Math.asin(Z / r) / d2r, r]; };
const sepAm = (a1, d1, a2, d2) => 60 * Math.acos(Math.min(1, Math.sin(d1 * d2r) * Math.sin(d2 * d2r) + Math.cos(d1 * d2r) * Math.cos(d2 * d2r) * Math.cos((a1 - a2) * d2r))) / d2r;

const tracks = JSON.parse(fs.readFileSync(`data/couch-${YM}.json`));
for (const tr of tracks) { // rate from the first night's obs if it has 2+, else whole span
  const n0 = Math.floor(tr.obs[0].t), first = tr.obs.filter(o => Math.floor(o.t) === n0), u = first.length > 1 ? first : tr.obs;
  const a = u[0], b = u.at(-1), dt = b.t - a.t, cd = Math.cos(a.dec * d2r);
  tr.r = dt > 0 ? [(b.ra - a.ra) * cd / dt, (b.dec - a.dec) / dt] : null; tr.o = a; tr.night = n0;
}
const byNight = new Map(); for (const tr of tracks) { if (!byNight.has(tr.night)) byNight.set(tr.night, []); byNight.get(tr.night).push(tr); }
const out = [];
for (const [night, trs] of [...byNight].sort((p, q) => p[0] - q[0])) {
  const tm = trs.reduce((s, t) => s + t.o.t, 0) / trs.length, cand = [];
  for (let k = 0; k < N; k++) { const [ra, dec] = radec(k, tm);
    for (const t of trs) if (Math.abs(dec - t.o.dec) < 2 && sepAm(ra, dec, t.o.ra, t.o.dec) < 150) { cand.push(k); break; } }
  for (const t of trs) {
    let best = null;
    for (const k of cand) { const [ra, dec, D] = radec(k, t.o.t), s = sepAm(ra, dec, t.o.ra, t.o.dec); if (s > 60) continue;
      const [ra2, dec2] = radec(k, t.o.t + 0.05), cd = Math.cos(dec * d2r), pr = [(ra2 - ra) * cd / 0.05, (dec2 - dec) / 0.05];
      const rm = t.r ? 150 * Math.hypot(pr[0] - t.r[0], pr[1] - t.r[1]) : null; // deg/day → "/hr
      const score = s + (rm ?? 0); if (!best || score < best.score) best = { name: names[k], sep: s, rateMiss: rm, D, score }; }
    const match = best && best.sep < POS && (best.rateMiss == null || best.rateMiss < RATE);
    out.push({ id: t.id, n: t.n, night, rate: t.rate, mag: t.mag, match, best: best && { name: best.name, sepAm: +best.sep.toFixed(2), rateMiss: best.rateMiss == null ? null : +best.rateMiss.toFixed(2), D: +best.D.toFixed(2) } });
  }
  console.log(`night ${night}: ${trs.length} tracklets, ${cand.length} candidate orbits, matched ${out.filter(o => o.night === night && o.match).length}`);
}
fs.writeFileSync(`data/couch-match-${YM}.json`, JSON.stringify(out));
const m = out.filter(o => o.match), u = out.filter(o => !o.match);
console.log(`\n${YM}: ${out.length} tracklets · MATCHED ${m.length} · UNMATCHED ${u.length} (pos < ${POS}', rate miss < ${RATE}"/hr)`);
const bins = [[0, 5], [5, 10], [10, 30], [30, 100], [100, 1e9]];
for (const [lo, hi] of bins) { const s = out.filter(o => o.rate >= lo && o.rate < hi); console.log(`  rate ${lo}-${hi}"/hr: ${s.length} tracklets, matched ${s.filter(o => o.match).length}`); }
console.log('matched sep (arcmin) quartiles:', [0.25, 0.5, 0.75].map(q => m.map(o => o.best.sepAm).sort((a, b) => a - b)[Math.floor(q * m.length)] ?? '-').join(' / '));
console.log('unmatched, slowest first:'); u.sort((a, b) => (a.rate ?? 1e9) - (b.rate ?? 1e9)).slice(0, 25).forEach(o => console.log(`  ${o.id} n=${o.n} ${o.rate}"/hr mag ${o.mag} nearest ${o.best?.name ?? '-'} ${o.best?.sepAm ?? '-'}' rateMiss ${o.best?.rateMiss ?? '-'}`));
