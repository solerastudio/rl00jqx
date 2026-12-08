// decam-chip.mjs — fetch the ONE DECam chip of a public exposure that holds a sky position, and print the dot's predicted
// position for that exposure. Polite: 2 requests (header, chip), 2 s apart. Uses header MJD-OBS (not the archive's local date).
//   node decam-chip.mjs <md5> <label> [ra dec]     (no ra/dec: the position is RL00jqX's prediction at that exposure)
import fs from 'node:fs';
const [md5, label, raArg, decArg] = process.argv.slice(2);
const f = JSON.parse(fs.readFileSync(new URL('./data/fit-RL00jqX.json', import.meta.url)));
const d2r = Math.PI / 180, eps = 23.4392911 * d2r;
const earthEq = mjd => { const n = mjd - 51544.5, L = (280.460 + 0.9856474 * n) * d2r, g = (357.528 + 0.9856003 * n) * d2r;
  const lam = L + (1.915 * Math.sin(g) + 0.020 * Math.sin(2 * g)) * d2r, R = 1.00014 - 0.01671 * Math.cos(g) - 0.00014 * Math.cos(2 * g);
  const x = -R * Math.cos(lam), y = -R * Math.sin(lam); return [x, y * Math.cos(eps), y * Math.sin(eps)]; };
const pred = (s, t0, t) => { const E = earthEq(t), v = [0, 1, 2].map(i => s.P0[i] + s.V[i] * (t - t0) - E[i]), r = Math.hypot(...v);
  return [(Math.atan2(v[1], v[0]) / d2r + 360) % 360, Math.asin(v[2] / r) / d2r]; };
const sleep = ms => new Promise(r => setTimeout(r, ms));
const H = await (await fetch(`https://astroarchive.noirlab.edu/api/header/${md5}/?format=json`)).json();
const t = H[0]['MJD-OBS'] + H[0].EXPTIME / 2 / 86400;
const [ra, dec] = raArg ? [+raArg, +decArg] : pred(f.best, f.t0, t);
const ps = f.states.map(s => pred(s, f.t0, t));
const spread = Math.max(...ps.map(q => Math.hypot((q[0] - ra) * Math.cos(dec * d2r), q[1] - dec) * 3600));
let hit = null;
for (let i = 1; i < H.length; i++) { const h = H[i]; if (!h.CRVAL1) continue;
  const a = ra * d2r, d = dec * d2r, a0 = h.CRVAL1 * d2r, d0 = h.CRVAL2 * d2r;
  const cosc = Math.sin(d0) * Math.sin(d) + Math.cos(d0) * Math.cos(d) * Math.cos(a - a0);
  const xi = Math.cos(d) * Math.sin(a - a0) / cosc / d2r, eta = (Math.cos(d0) * Math.sin(d) - Math.sin(d0) * Math.cos(d) * Math.cos(a - a0)) / cosc / d2r;
  const det = h.CD1_1 * h.CD2_2 - h.CD1_2 * h.CD2_1;
  const x = (h.CD2_2 * xi - h.CD1_2 * eta) / det + h.CRPIX1, y = (-h.CD2_1 * xi + h.CD1_1 * eta) / det + h.CRPIX2;
  if (x > 70 && x < 2046 - 70 && y > 70 && y < 4094 - 70) { hit = { i, name: h.EXTNAME, x, y }; break; } }
const line = `${label} ${md5} MJD ${t.toFixed(5)} days ${(t - f.t0).toFixed(2)} filter ${H[0].FILTER} pos ${ra.toFixed(6)} ${dec.toFixed(6)} spread ${spread.toFixed(1)}" seeing ${H[0].SEEING}`;
if (!hit) { console.log(line + ' NO CHIP (gap or edge)'); process.exit(0); }
await sleep(2000);
const r = await fetch(`https://astroarchive.noirlab.edu/api/retrieve/${md5}/?hdus=0,${hit.i}`);
if (!r.ok || !String(r.headers.get('content-type')).includes('fits')) { console.log(line + ` FETCH FAIL ${r.status} ${r.headers.get('content-type')}`); process.exit(1); }
fs.mkdirSync(new URL('./data/decam/', import.meta.url), { recursive: true });
fs.writeFileSync(new URL(`./data/decam/${label}-${hit.name}.fits.fz`, import.meta.url), Buffer.from(await r.arrayBuffer()));
console.log(`${line} chip ${hit.name} x ${hit.x.toFixed(0)} y ${hit.y.toFixed(0)} -> data/decam/${label}-${hit.name}.fits.fz`);
