/* Tests of the series fit. Run with: node tests/test_series.js   (Node.js 20 or later, no packages, under a minute) */
const path = require('path'), R = (...p) => path.join(__dirname, '..', ...p), E = require(R('docs', 'eprfit.js')), L = require(R('docs', 'epr-series.js'));
let bad = 0; const ok = (name, c, info) => { console.log((c ? 'ok    ' : 'FAIL  ') + name + (info ? '   ' + info : '')); if (!c) bad++; };
(async () => {
  /* a simulated reaction: A disappears while B is formed */
  let s = 7; const U = () => { s = Math.imul(s ^ s >>> 15, 2246822519) + 0x6D2B79F5 | 0; return ((s ^ s >>> 13) >>> 0) / 4294967296; }, G = () => Math.sqrt(-2 * Math.log(U() + 1e-12)) * Math.cos(2 * Math.PI * U());
  const f = 9.86e9, N = 512, T = 16, x = Array.from({ length: N }, (_, i) => 3480 + 60 * i / (N - 1)), t = Array.from({ length: T }, (_, i) => i * 200), n = (el, a) => ({ el, n: 1, A: [a] });
  const rad = [{ g: [2.0064], w: .6, nuclei: [n('N', 14.4), n('H', 4.2)] }, { g: [2.0068], w: .6, nuclei: [n('N', 8)] }], c = [t.map(v => Math.exp(-v / 900)), t.map(v => .8 * (1 - Math.exp(-v / 900)))], P = rad.map(r => E.simulate(x, f, [Object.assign({ amount: 1, lor: 50 }, r)], { modG: .1 })), top = Math.max(...P[0]);
  const Y = t.map((_, k) => Float64Array.from(x, (_, i) => (c[0][k] * P[0][i] + c[1][k] * P[1][i]) / top + .01 * G())), S = new L.Series(x, Y, t, f, { modG: .1, maxRadicals: 3 }), r = await S.search(async list => list.map(q => S.run(q)));
  ok('two radicals are found', r.radicals.length === 2, r.label); const A = r.radicals.find(q => q.nuclei.some(v => v.el === 'N' && Math.abs(v.A - 14.4) < .03)), B = r.radicals.find(q => q.nuclei.some(v => v.el === 'N' && Math.abs(v.A - 8) < .03));
  ok('couplings', !!A && !!B && A.nuclei.some(v => v.el === 'H' && Math.abs(v.A - 4.2) < .03)); if (A && B) { ok('one decays and the other grows', A.amount[T - 1] < .1 * A.amount[0] && B.amount[T - 1] > 5 * B.amount[0]); const q = A.amount[4] / A.amount[0], w = c[0][4] / c[0][0]; ok('amount over time', Math.abs(q - w) < .03, q.toFixed(3) + ' expected ' + w.toFixed(3)); }
  ok('misfit is noise', r.chi < 1.15, r.chi.toFixed(2)); console.log(bad ? bad + ' test(s) failed' : 'all tests passed'); process.exit(bad ? 1 : 0);
})().catch(e => { console.error(e); process.exit(1); });
