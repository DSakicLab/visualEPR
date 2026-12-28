/* Fits the benchmark with visualEPR.   node benchmark/run.js results.csv [IV]      finished spectra are skipped, and a series can be named */
const fs = require('fs'), path = require('path'), E = require('../docs/eprfit.js'), [, , out, only] = process.argv; if (!out) { console.log('usage: node benchmark/run.js results.csv [series]'); process.exit(1); }
const T = new Map(fs.readFileSync(path.join(__dirname, 'truth.jsonl'), 'utf8').trim().split('\n').map(l => { const t = JSON.parse(l); return [t.id, t]; })), comp = R => R.map(r => r.nuclei.map(q => q.n + q.el).sort().join('+')).sort().join(' / ');
if (!fs.existsSync(out)) fs.writeFileSync(out, 'id,composition,r2,residual_to_noise,phase_deg\n'); const done = new Set(fs.readFileSync(out, 'utf8').split('\n').map(l => l.split(',')[0]));
for (const l of fs.readFileSync(path.join(__dirname, 'spectra.jsonl'), 'utf8').trim().split('\n')) {
  const s = JSON.parse(l), t = T.get(s.id); if (done.has(s.id) || (only && t.series !== only)) continue; const n = s.points, x = Array.from({ length: n }, (_, i) => s.field_start_G + (s.field_end_G - s.field_start_G) * i / (n - 1));
  /* the answers are used only for the limit of Series III, which is part of the task */
  const o = { regime: 'solution', elements: ['H', 'N'], modG: 0, maxRadicals: 3 }; if (t.series === 'III') Object.assign(o, { maxRadicals: t.radicals.length, maxNuclei: 2, maxEquiv: 3 });
  const r = E.autoFit(x, s.intensity.map(v => v / 20000), s.frequency_GHz * 1e9, o), c = comp(r.radicals); fs.appendFileSync(out, [s.id, c, r.r2.toFixed(6), r.excess.toFixed(4), (r.phase || 0).toFixed(2)].join(',') + '\n'); console.log(s.id, c);
}
