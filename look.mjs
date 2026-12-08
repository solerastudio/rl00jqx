// look.mjs — fetch Rubin's sci/ref/diff cutouts for one alert per given ANTARES locus, politely (1 in flight, 1.2 s).
// route: /v1/loci/<id>/alerts → alert id → /v1/alerts/<alert>/thumbnails → image URLs.
// usage: node look.mjs <outDir> <locusId> [locusId…]
import fs from 'node:fs';
const [OUT, ...LOCI] = process.argv.slice(2); fs.mkdirSync(OUT, { recursive: true });
const sleep = ms => new Promise(r => setTimeout(r, ms));
let fails = 0;
const get = async (u, bin) => { await sleep(1200);
  const r = await fetch(u, { signal: AbortSignal.timeout(60000) }); if (!r.ok) throw new Error(r.status + ' ' + u);
  return bin ? Buffer.from(await r.arrayBuffer()) : r.json(); };
for (const [k, id] of LOCI.entries()) {
  if (fails >= 5) { console.log('stopping: 5 failures'); break; }
  try {
    const al = await get(`https://api.antares.noirlab.edu/v1/loci/${id}/alerts`);
    const a = al.data.find(d => d.attributes.properties?.lsst_diaSource_reliability !== undefined) || al.data[0];
    const th = await get(`https://api.antares.noirlab.edu/v1/alerts/${a.id}/thumbnails`);
    const mjd = a.attributes.mjd ?? a.attributes.properties?.ant_mjd;
    for (const t of th.data) {
      const type = t.attributes.thumbnail_type, src = t.attributes.src ?? t.links?.self;
      const buf = await get(src, true); const ext = (t.attributes.file_name ?? src).split('.').pop().split('?')[0] || 'png';
      fs.writeFileSync(`${OUT}/${String(k).padStart(2, '0')}-${type}.${ext}`, buf);
    }
    console.log(`${k} ${id} alert ${a.id} mjd ${mjd} → ${th.data.map(t => t.attributes.thumbnail_type).join(',')}`); fails = 0;
  } catch (e) { fails++; console.log(`${k} ${id} FAIL ${e.message}`); }
}
