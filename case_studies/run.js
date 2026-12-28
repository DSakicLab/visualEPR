/* Repeats the case studies.   node case_studies/run.js [folder ...] */
const fs = require('fs'), path = require('path'), E = require('../docs/eprfit.js'), all = fs.readdirSync(__dirname).filter(f => fs.existsSync(path.join(__dirname, f, 'settings.json'))), L = process.argv.length > 2 ? process.argv.slice(2) : all; let bad = 0;
const key = R => R.map(r => (r.couplings_G || r.nuclei.map(u => ({ element: u.el, n: u.n }))).map(u => u.n + u.element).sort().join('+')).sort().join(' / ');
for (const n of L) {
  const d = path.join(__dirname, n), D = fs.readFileSync(path.join(d, 'spectrum.csv'), 'utf8').trim().split('\n').slice(1).map(l => l.split(',').map(Number)), s = JSON.parse(fs.readFileSync(path.join(d, 'settings.json'))), e = JSON.parse(fs.readFileSync(path.join(d, 'expected.json')));
  const r = E.autoFit(D.map(q => q[0]), D.map(q => q[1]), s.frequency_GHz * 1e9, s.options), ok = key(r.radicals) === key(e.radicals) && Math.abs(r.r2 - e.r2) < 2e-4; if (!ok) bad++;
  console.log((ok ? 'ok    ' : 'DIFF  ') + n + '   ' + key(r.radicals) + '   R2 ' + r.r2.toFixed(4) + ' (expected ' + e.r2.toFixed(4) + ')'); r.radicals.forEach(q => console.log('      ' + q.amount.toFixed(1) + '%  ' + q.nuclei.map(u => (u.n > 1 ? u.n + ' x ' : '') + u.el + ' ' + u.A[0].toFixed(3)).join(', ')));
}
process.exit(bad ? 1 : 0);
