// couch.mjs — step 4 of the strange hunt: pull Rubin (X05) tracklets out of the MPC Isolated Tracklet File
// for one month, and rank them by rate of motion. Slow movers are the distant ones (a TNO at 40 au near
// opposition moves ~3"/hr; main-belt ~30"/hr+). Local file only — no network.
// usage: node couch.mjs [YYYY MM]   (default 2026 02)
import zlib from 'node:zlib';
import fs from 'node:fs';
import readline from 'node:readline';

const [Y, M] = [process.argv[2] ?? '2026', (process.argv[3] ?? '02').padStart(2, '0')];
const SRC = (process.env.MPC_ITF ?? 'itf.txt.gz');
const OUT = `data/couch-${Y}-${M}.json`;

const ra = s => { const [h, m, x] = s.trim().split(/\s+/).map(Number); return 15 * (h + m / 60 + x / 3600); };
const dec = s => { const sg = s[0] === '-' ? -1 : 1; const [d, m, x] = s.slice(1).trim().split(/\s+/).map(Number); return sg * (d + m / 60 + x / 3600); };
const mjd = (y, mo, d) => { // calendar date (fractional day) → MJD
  const a = Math.floor((14 - mo) / 12), yy = y + 4800 - a, mm = mo + 12 * a - 3;
  const jdn = Math.floor(d) + Math.floor((153 * mm + 2) / 5) + 365 * yy + Math.floor(yy / 4) - Math.floor(yy / 100) + Math.floor(yy / 400) - 32045;
  return jdn - 2400001 + (d - Math.floor(d));
};

const tr = new Map(); let lines = 0, kept = 0;
const rl = readline.createInterface({ input: fs.createReadStream(SRC).pipe(zlib.createGunzip()) });
for await (const l of rl) {
  lines++;
  if (l.length < 80 || l.slice(77, 80) !== 'X05' || l.slice(15, 19) !== Y || l.slice(20, 22) !== M) continue;
  if (l[14] !== 'C' && l[14] !== ' ') continue; // CCD astrometry only
  const id = l.slice(5, 12).trim();
  const o = { t: mjd(+Y, +M, +l.slice(23, 32)), ra: ra(l.slice(32, 44)), dec: dec(l.slice(44, 56)), mag: +l.slice(65, 70) || null, band: l[70] };
  if (!tr.has(id)) tr.set(id, []);
  tr.get(id).push(o); kept++;
}

const rows = [];
for (const [id, obs] of tr) {
  obs.sort((a, b) => a.t - b.t);
  const f = obs[0], g = obs.at(-1), dtHr = (g.t - f.t) * 24;
  const cd = Math.cos((f.dec + g.dec) / 2 * Math.PI / 180);
  const sep = 3600 * Math.hypot((g.ra - f.ra) * cd, g.dec - f.dec); // arcsec
  rows.push({ id, n: obs.length, t0: +f.t.toFixed(5), dtHr: +dtHr.toFixed(3), ra: +f.ra.toFixed(5), dec: +f.dec.toFixed(5),
    rate: dtHr > 0 ? +(sep / dtHr).toFixed(2) : null, mag: Math.min(...obs.map(o => o.mag ?? 99)), obs });
}
rows.sort((a, b) => (a.rate ?? 1e9) - (b.rate ?? 1e9));
fs.writeFileSync(OUT, JSON.stringify(rows));

const bins = [1, 2, 5, 10, 30, 100, Infinity], cnt = bins.map(() => 0); let noRate = 0;
for (const r of rows) { if (r.rate == null) { noRate++; continue; } cnt[bins.findIndex(b => r.rate < b)]++; }
console.log(`lines read ${lines.toLocaleString()} · X05 ${Y}-${M} obs kept ${kept.toLocaleString()} · tracklets ${rows.length.toLocaleString()} (no time span: ${noRate})`);
bins.forEach((b, i) => console.log(`  rate < ${b}"/hr: ${cnt[i]}`));
console.log('slowest 10:'); rows.filter(r => r.rate != null).slice(0, 10).forEach(r => console.log(`  ${r.id} n=${r.n} span ${r.dtHr}h rate ${r.rate}"/hr mag ${r.mag} at ${r.ra},${r.dec}`));
console.log('→', OUT);
