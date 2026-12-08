// known-near.mjs — which KNOWN distant objects (MPC Distant.txt) sit near a given sky spot at a given time?
// Two-body propagation from the MPCORB elements + low-precision Earth; good to arcminutes for TNOs over months.
// Done locally so a lookup does not cost a public server (JPL sb_ident 504'd on 2026-10-30).
// usage: node known-near.mjs <MJD> <raDeg> <decDeg> [radiusDeg=1] [orbitFile, .gz ok]
import fs from 'node:fs';
import zlib from 'node:zlib';
const [MJD, RA0, DEC0, RAD = 1] = process.argv.slice(2, 6).map(Number);
const SRC = process.argv[6] ?? (process.env.MPC_DISTANT ?? 'Distant.txt');
const d2r = Math.PI / 180, eps = 23.4392911 * d2r;

const unpack = c => (c >= '0' && c <= '9') ? +c : c.charCodeAt(0) - 55; // A=10 …
const epochMJD = p => { // packed K2669 → MJD
  const y = { I: 1800, J: 1900, K: 2000 }[p[0]] + +p.slice(1, 3), m = unpack(p[3]), d = unpack(p[4]);
  const a = Math.floor((14 - m) / 12), yy = y + 4800 - a, mm = m + 12 * a - 3;
  return d + Math.floor((153 * mm + 2) / 5) + 365 * yy + Math.floor(yy / 4) - Math.floor(yy / 100) + Math.floor(yy / 400) - 32045 - 2400001;
};
const earth = mjd => { // heliocentric Earth, ecliptic J2000 (au), from the Almanac's low-precision Sun
  const n = mjd - 51544.5, L = (280.460 + 0.9856474 * n) * d2r, g = (357.528 + 0.9856003 * n) * d2r;
  const lam = L + (1.915 * Math.sin(g) + 0.020 * Math.sin(2 * g)) * d2r, R = 1.00014 - 0.01671 * Math.cos(g) - 0.00014 * Math.cos(2 * g);
  return [-R * Math.cos(lam), -R * Math.sin(lam), 0];
};
const helio = (el, mjd) => { // ecliptic J2000 heliocentric position (au)
  const M = (el.M + el.n * (mjd - el.ep)) * d2r; let E = M;
  for (let i = 0; i < 50; i++) E -= (E - el.e * Math.sin(E) - M) / (1 - el.e * Math.cos(E));
  const x = el.a * (Math.cos(E) - el.e), y = el.a * Math.sqrt(1 - el.e ** 2) * Math.sin(E);
  const [w, O, i] = [el.w * d2r, el.O * d2r, el.i * d2r];
  const cw = Math.cos(w), sw = Math.sin(w), cO = Math.cos(O), sO = Math.sin(O), ci = Math.cos(i), si = Math.sin(i);
  return [(cO * cw - sO * sw * ci) * x + (-cO * sw - sO * cw * ci) * y,
          (sO * cw + cO * sw * ci) * x + (-sO * sw + cO * cw * ci) * y,
          (sw * si) * x + (cw * si) * y];
};
const radec = (el, mjd) => {
  const E = earth(mjd); let t = mjd, v;
  for (let k = 0; k < 2; k++) { const P = helio(el, t); v = P.map((p, j) => p - E[j]); t = mjd - Math.hypot(...v) * 0.0057755; } // light time
  const [x, y, z] = [v[0], v[1] * Math.cos(eps) - v[2] * Math.sin(eps), v[1] * Math.sin(eps) + v[2] * Math.cos(eps)];
  return { ra: (Math.atan2(y, x) / d2r + 360) % 360, dec: Math.asin(z / Math.hypot(x, y, z)) / d2r, delta: Math.hypot(x, y, z) };
};
const sep = (a1, d1, a2, d2) => Math.acos(Math.min(1, Math.sin(d1 * d2r) * Math.sin(d2 * d2r) + Math.cos(d1 * d2r) * Math.cos(d2 * d2r) * Math.cos((a1 - a2) * d2r))) / d2r;

const out = [];
const raw = fs.readFileSync(SRC);
for (const l of (SRC.endsWith('.gz') ? zlib.gunzipSync(raw) : raw).toString('latin1').split('\n')) {
  if (l.length < 103 || !/^[IJK]/.test(l.slice(20, 25))) continue;
  const el = { ep: epochMJD(l.slice(20, 25)), M: +l.slice(26, 35), w: +l.slice(37, 46), O: +l.slice(48, 57), i: +l.slice(59, 68),
    e: +l.slice(70, 79), n: +l.slice(80, 91), a: +l.slice(92, 103), H: +l.slice(8, 13), name: l.slice(166, 194).trim() };
  if (!(el.a > 0) || el.e >= 1) continue;
  const p = radec(el, MJD), s = sep(p.ra, p.dec, RA0, DEC0);
  if (s < RAD) { const q = radec(el, MJD + 1); out.push({ name: el.name, sepArcmin: +(s * 60).toFixed(2), ra: +p.ra.toFixed(4), dec: +p.dec.toFixed(4),
    delta: +p.delta.toFixed(1), H: el.H, dRA_day: +(q.ra - p.ra).toFixed(5), dDec_day: +(q.dec - p.dec).toFixed(5) }); }
}
out.sort((a, b) => a.sepArcmin - b.sepArcmin);
console.log(`known distant objects within ${RAD}° of ${RA0},${DEC0} at MJD ${MJD}: ${out.length}`);
out.forEach(o => console.log(' ', JSON.stringify(o)));
