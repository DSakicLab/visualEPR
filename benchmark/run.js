/* node benchmark/run.js series.json results.jsonl   fits every spectrum of a series and scores the composition; finished cases are skipped */
const fs = require('fs'), path = require('path'), E = require('../docs/eprfit.js'), [, , inp, out] = process.argv;
const comp = R => R.map(r => r.nuclei.map(q => q.n + q.el).sort().join('+')).sort().join(' / ');
const done = new Set(fs.existsSync(out) ? fs.readFileSync(out, 'utf8').trim().split('\n').filter(Boolean).map(l => { const q = JSON.parse(l); return q.s + q.id; }) : []);
JSON.parse(fs.readFileSync(inp)).forEach(d => {
  if (done.has(d.s + d.id)) return;
  const r = E.autoFit(d.x, d.y, d.freq, d.opt), t = comp(d.truth), f = comp(r.radicals);
  fs.appendFileSync(out, JSON.stringify({ s: d.s, id: d.id, snr: d.snr, truth: t, found: f, ok: t === f, r2: r.r2, phase: r.phase, truePhase: d.phaseTrue || 0, misfitOverNoise: r.excess, ms: r.ms }) + '\n');
  console.log(d.s, d.id, t === f ? 'correct' : 'WRONG  ' + t + '  ->  ' + f);
});
