/* Scores a table of compositions against the known answers.
   node benchmark/score.js my_results.csv      the table needs the columns id and composition, for example: IV-001,1N+1H / 1N */
const fs = require('fs'), path = require('path'), file = process.argv[2]; if (!file) { console.log('usage: node benchmark/score.js my_results.csv'); process.exit(1); }
const norm = s => String(s).split(/[\/|]/).map(r => r.split('+').map(q => { q = q.trim(); const m = /^(\d*)\s*([A-Z][a-z]?)$/.exec(q); if (q && !m) throw new Error('cannot read "' + q + '" in "' + s + '"'); return q ? (m[1] || '1') + m[2] : ''; }).filter(Boolean).sort().join('+')).sort().join(' / ');
const L = fs.readFileSync(file, 'utf8').replace(/^\uFEFF/, '').trim().split(/\r?\n/).map(l => l.split(',').map(c => c.trim().replace(/^"|"$/g, ''))), h = L[0].map(c => c.toLowerCase()), a = h.indexOf('id'), b = h.indexOf('composition'); if (a < 0 || b < 0) throw new Error('the table needs the columns id and composition');
const G = new Map(L.slice(1).map(l => [l[a], l[b]])), T = fs.readFileSync(path.join(__dirname, 'truth.jsonl'), 'utf8').trim().split('\n').map(JSON.parse), S = {}, count = s => norm(s).split(' / ').length;
const wilson = (k, n) => { const z = 1.959964, p = k / n, d = 1 + z * z / n, c = p + z * z / 2 / n, w = z * Math.sqrt(p * (1 - p) / n + z * z / 4 / n / n); return (100 * (c - w) / d).toFixed(0) + '-' + (100 * (c + w) / d).toFixed(0); };
let missing = 0; for (const t of T) { const g = G.get(t.id), r = {}; if (g === undefined) missing++; else { r.n = count(g) === count(t.composition); r.c = norm(g) === norm(t.composition); }
  for (const s of [t.series, /^(I|II|III)$/.test(t.series) ? 'I-III (development)' : 'IV-VI (test)', 'all']) { const q = S[s] = S[s] || { n: 0, r: 0, c: 0 }; q.n++; q.r += !!r.n; q.c += !!r.c; } }
console.log('series               spectra  radicals  composition      %   95% interval');
for (const s of ['I', 'II', 'III', 'IV', 'V', 'VIa', 'VIb', 'VIc', 'I-III (development)', 'IV-VI (test)', 'all']) { const q = S[s]; console.log(s.padEnd(20) + String(q.n).padStart(8) + String(q.r).padStart(10) + String(q.c).padStart(13) + (100 * q.c / q.n).toFixed(1).padStart(7) + wilson(q.c, q.n).padStart(15)); }
if (missing) console.log(missing + ' spectra are missing in the table and count as wrong');
