// antares-track.mjs — walk a fitted candidate's predicted path through ANTARES in 5-day segments and list loci whose
// newest alert falls in the segment AND sits within tolerance of the prediction at that alert's time.
// Polite by construction (free public service): 1 request in flight, 1.2 s apart,
// stop after 5 failures. A locus is a fixed sky position, so a moving TNO leaves a fresh locus each night.
// usage: node antares-track.mjs <fit json> <daysBefore> <daysAfter>
import fs from 'node:fs';
const [FIT, BEFORE, AFTER] = [process.argv[2], +process.argv[3], +process.argv[4]];
const f = JSON.parse(fs.readFileSync(FIT));
const d2r = Math.PI / 180, eps = 23.4392911 * d2r;
const earthEq = mjd => {
  const n = mjd - 51544.5, L = (280.460 + 0.9856474 * n) * d2r, g = (357.528 + 0.9856003 * n) * d2r;
  const lam = L + (1.915 * Math.sin(g) + 0.020 * Math.sin(2 * g)) * d2r, R = 1.00014 - 0.01671 * Math.cos(g) - 0.00014 * Math.cos(2 * g);
  const x = -R * Math.cos(lam), y = -R * Math.sin(lam); return [x, y * Math.cos(eps), y * Math.sin(eps)];
};
const pred = (s, t) => { const E = earthEq(t), v = [0, 1, 2].map(i => s.P0[i] + s.V[i] * (t - f.t0) - E[i]), r = Math.hypot(...v);
  return [(Math.atan2(v[1], v[0]) / d2r + 360) % 360, Math.asin(v[2] / r) / d2r]; };
const sepAm = (a1, d1, a2, d2) => 60 * Math.acos(Math.min(1, Math.sin(d1 * d2r) * Math.sin(d2 * d2r) + Math.cos(d1 * d2r) * Math.cos(d2 * d2r) * Math.cos((a1 - a2) * d2r))) / d2r;
const states = [f.best, ...f.states];
const tolAm = t => { const lo = f.obsT[0], hi = f.obsT.at(-1), out = t < lo ? lo - t : t > hi ? t - hi : 0;
  const ps = states.map(s => pred(s, t)); let spread = 0; for (const p of ps) spread = Math.max(spread, sepAm(...p, ...ps[0]));
  return 1 + spread + out / 10; };
const sleep = ms => new Promise(r => setTimeout(r, ms));

let fails = 0, reqs = 0; const found = [];
for (let t = f.t0 - BEFORE; t < f.t0 + AFTER && fails < 5; t += 5) {
  const ts = [t, t + 2.5, t + 5], tol = Math.max(...ts.map(tolAm)) / 60;
  const ps = ts.flatMap(x => states.map(s => pred(s, x)));
  const ras = ps.map(p => p[0]), decs = ps.map(p => p[1]), cd = Math.cos(decs[0] * d2r);
  const q = { query: { bool: { filter: [
    { range: { ra: { gte: Math.min(...ras) - tol / cd, lte: Math.max(...ras) + tol / cd } } },
    { range: { dec: { gte: Math.min(...decs) - tol, lte: Math.max(...decs) + tol } } },
    { range: { 'properties.newest_alert_observation_time': { gte: t, lt: t + 5 } } } ] } } };
  const u = new URL('https://api.antares.noirlab.edu/v1/loci');
  u.searchParams.set('elasticsearch_query[locus_listing]', JSON.stringify(q)); u.searchParams.set('page[limit]', 250);
  await sleep(1200); reqs++;
  let j; try { const r = await fetch(u, { signal: AbortSignal.timeout(60000) }); if (!r.ok) throw new Error('HTTP ' + r.status); j = await r.json(); fails = 0; }
  catch (e) { fails++; console.log(`  MJD ${t.toFixed(0)}: FAIL ${e.message}`); continue; }
  let kept = 0;
  for (const d of j.data) { const a = d.attributes, p = a.properties, tt = p.newest_alert_observation_time;
    const pr = pred(f.best, tt), s = Math.min(...states.map(st => sepAm(a.ra, a.dec, ...pred(st, tt))));
    if (s > tolAm(tt)) continue; kept++;
    found.push({ id: d.id, mjd: +tt.toFixed(4), ra: a.ra, dec: a.dec, sepAm: +s.toFixed(3), offBestAm: +sepAm(a.ra, a.dec, ...pr).toFixed(3),
      n: p.num_alerts, mag: +(p.newest_alert_magnitude ?? NaN).toFixed(2), cats: a.catalogs.join('|'), ss: p.survey?.lsst?.ss_object_id ?? null }); }
  console.log(`  MJD ${t.toFixed(0)}-${(t + 5).toFixed(0)}: box ${(tol * 60).toFixed(1)}' tol, loci ${j.meta?.count ?? j.data.length}${(j.meta?.count ?? 0) > 250 ? ' (TRUNCATED at 250)' : ''}, on-track ${kept}`);
}
found.sort((a, b) => a.mjd - b.mjd);
fs.writeFileSync(FIT.replace('fit-', 'antares-'), JSON.stringify(found, null, 1));
console.log(`\n${f.label}: ${reqs} requests; on-track loci ${found.length}`);
for (const x of found) console.log(`  ${x.id} MJD ${x.mjd} ${x.ra.toFixed(5)} ${x.dec.toFixed(5)} off-best ${x.offBestAm}' n ${x.n} mag ${x.mag} ss ${x.ss} cats ${x.cats || '-'}`);
