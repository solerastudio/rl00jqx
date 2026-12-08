// decam-cover.mjs — did a PUBLIC DECam exposure catch RL00jqX? (2026-10-31: confirm it with a source other than
// Rubin's"). One archive query for the date range; per exposure, the dot's predicted position (fit states, predict.mjs's
// straight-line model) and its distance from the exposure centre. DECam's field is ~1.1° in radius; < 0.95° is called IN.
// Polite: ONE request.   node decam-cover.mjs [fromISO] [toISO]
import fs from 'node:fs';
const f = JSON.parse(fs.readFileSync(new URL('./data/fit-RL00jqX.json', import.meta.url)));
const d2r = Math.PI / 180, eps = 23.4392911 * d2r;
const earthEq = mjd => {
  const n = mjd - 51544.5, L = (280.460 + 0.9856474 * n) * d2r, g = (357.528 + 0.9856003 * n) * d2r;
  const lam = L + (1.915 * Math.sin(g) + 0.020 * Math.sin(2 * g)) * d2r, R = 1.00014 - 0.01671 * Math.cos(g) - 0.00014 * Math.cos(2 * g);
  const x = -R * Math.cos(lam), y = -R * Math.sin(lam); return [x, y * Math.cos(eps), y * Math.sin(eps)];
};
const pred = (s, t0, t) => { const E = earthEq(t), v = [0, 1, 2].map(i => s.P0[i] + s.V[i] * (t - t0) - E[i]), r = Math.hypot(...v);
  return [(Math.atan2(v[1], v[0]) / d2r + 360) % 360, Math.asin(v[2] / r) / d2r]; };
const sepDeg = (a1, d1, a2, d2) => Math.acos(Math.min(1, Math.sin(d1 * d2r) * Math.sin(d2 * d2r) + Math.cos(d1 * d2r) * Math.cos(d2 * d2r) * Math.cos((a1 - a2) * d2r))) / d2r;
const toMjd = iso => Date.parse(iso) / 864e5 + 40587;
const [from, to] = [process.argv[2] ?? '2026-01-15', process.argv[3] ?? '2026-04-15'];
const body = { outfields: ['md5sum', 'dateobs_center', 'ra_center', 'dec_center', 'exposure', 'ifilter', 'proposal', 'release_date', 'archive_filename'],
  search: [['instrument', 'decam'], ['obs_type', 'object'], ['proc_type', 'instcal'], ['prod_type', 'image'], ['ra_center', 182, 189], ['dec_center', 5, 12], ['dateobs_center', from, to]] };
const r = await fetch('https://astroarchive.noirlab.edu/api/adv_search/find/?limit=5000&rectype=file', { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(body) });
const rows = (await r.json()).slice(1); const now = new Date().toISOString();
const hits = [];
for (const x of rows) {
  const t = toMjd(x.dateobs_center), ps = f.states.map(s => pred(s, f.t0, t)), [ra, dec] = pred(f.best, f.t0, t);
  const spread = Math.max(...ps.map(p => sepDeg(p[0], p[1], ra, dec))) * 60;
  const off = sepDeg(ra, dec, x.ra_center, x.dec_center);
  if (off < 0.95) hits.push({ date: x.dateobs_center.slice(0, 16), days: +(t - f.t0).toFixed(1), off: +off.toFixed(2), spreadAm: +spread.toFixed(1),
    filt: String(x.ifilter).slice(0, 1), exp: x.exposure, prop: x.proposal, pub: x.release_date <= now, md5: x.md5sum });
}
hits.sort((a, b) => a.date.localeCompare(b.date));
fs.writeFileSync(new URL('./data/decam-cover-RL00jqX.json', import.meta.url), JSON.stringify(hits, null, 1));
console.log(`queried ${rows.length} instcal images ${from}..${to}; predicted position inside the field (<0.95°): ${hits.length}, public ${hits.filter(h => h.pub).length}`);
for (const h of hits) console.log(`${h.date} day ${String(h.days).padStart(5)} off ${h.off}° spread ${h.spreadAm}' ${h.filt} ${h.exp}s ${h.prop} ${h.pub ? 'PUBLIC' : 'proprietary'}`);
