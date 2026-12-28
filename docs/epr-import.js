/* epr-import.js - brings EPR parameters calculated with ORCA or Gaussian into the manual simulation.
   The outputs are read in a separate window (epr-import.html). After the import the main line of the simulation
   is moved onto the main line of the loaded spectrum. Several radicals can be combined: they are then aligned together
   and their amounts are fitted. Every change is listed in the panel and in the report. */
var qc = { win: null, files: [], items: [], undo: [], state: null };  // items: imported radicals { v: calculated parameters, meta, now: parameters after the alignment }
var QC_REACH = 15, QC_APART = 4;                                    // largest shift, and largest difference between the shifts of two radicals, in gauss
var QC_HZ_G = 1.39962449e6;                                        // Hz per gauss for g = 1

function qcOpen(files) {
  if (files && files.length) qc.files = qc.files.concat(files);
  if (qc.win && !qc.win.closed) { qc.win.focus(); qcInit(); return; }
  qc.win = window.open('epr-import.html', 'visualEPRimport', 'width=1240,height=880,resizable=yes,scrollbars=yes');
  if (!qc.win) alert('The browser blocked the import window. Allow pop-ups for this page and press “Import ORCA / Gaussian” again.');
}
function qcInit() { if (!qc.win || qc.win.closed) return; var f = Number(document.getElementById('freqGHz2').value || document.getElementById('freqGHz').value); qc.win.postMessage({ type: 'visualEPR-init', name: mainName(), freqGHz: f, files: qc.files, n: qcCurrent().length }, '*'); qc.files = []; }
window.addEventListener('message', function (e) {
  if (!qc.win || e.source !== qc.win || !e.data) return;             // only the window opened above
  if (e.data.type === 'visualEPR-ready') qcInit();
  if (e.data.type === 'visualEPR-import') { var ok = false; try { ok = qcImport(e.data); } catch (err) { console.error(err); } qc.win.postMessage({ type: 'visualEPR-done', ok: ok, n: qcCurrent().length, text: ok ? document.getElementById('qcShort').textContent : 'The import failed.' }, '*'); if (ok) window.focus(); }
});
function qcValid(v) {
  var n = function (x) { return isFinite(x) && x !== '' && x !== null; }, l = v && v.equiv && v.equiv.length, g = v && [].concat(v.g);
  return !!(v && g.length <= 3 && g.every(function (x) { return n(x) && x > .5 && x < 20; }) && n(v.lor) && n(v.width) && v.width > 0 && ['hfc', 'spin', 'element'].every(function (k) { return Array.isArray(v[k]) && v[k].length === l; }) && v.equiv.every(n) && v.spin.every(n) && v.hfc.every(function (a) { return [].concat(a).every(n); }));
}
function qcCopy(o) { return JSON.parse(JSON.stringify(o)); }
function qcCurrent() { return typeof r !== 'undefined' && r && r.length && (document.getElementById('simparam').children.length || document.getElementById('texteprinput').style.display === 'block') ? qcCopy(r) : []; }
function qcSame(a, b) { var f = function (o) { return JSON.stringify([o.equiv.map(Number), o.spin.map(Number), o.hfc.map(function (h) { return [].concat(h).map(function (x) { return Number(x).toFixed(3); }); })]); }; return f(a) === f(b); }
/* the radicals of the current simulation: imported ones are recognized by their couplings, all others are kept where they are */
function qcSync() {
  var free = qc.items.slice(); return qcCurrent().map(function (o) { var k = free.findIndex(function (q) { return qcSame(q.v, o); }), it = k < 0 ? null : free.splice(k, 1)[0]; o.percent = Number(o.percent); if (!it) return { now: o, fixed: true }; it.v.width = o.width; it.v.lor = o.lor; it.now = o; return it; });
}
function qcImport(d) {
  if (!qcValid(d.v)) return false; var $ = function (i) { return document.getElementById(i); }, add = d.mode === 'add', cur = qcSync();
  qc.undo.push({ r: qcCurrent(), intensity: $('intensity').value, items: qcCopy(qc.items), state: qc.state ? qcCopy(qc.state) : null }); if (qc.undo.length > 20) qc.undo.shift();
  var it = { v: Object.assign(qcCopy(d.v), { percent: 100 }), meta: d.meta || {} }; it.now = qcCopy(it.v); cur = add ? cur.concat(it) : [it]; qc.items = cur.filter(function (q) { return !q.fixed; }); qc.all = cur;
  openTab(3); simMode('maneprinput'); qcTraces(); if ($('qcTrace').options.length) qcAlign(true); else qcCalculated('', true); return true;
}
/* ---- experimental traces, the same rule as in Auto-fit ---- */
function qcTraces() {
  var s = document.getElementById('qcTrace'), old = s.value; s.innerHTML = ''; (graphDiv.data || []).forEach(function (t, i) { if (/^(simulation|sim |autofit|residual|baseline line)/.test(t.name)) return; var o = document.createElement('option'); o.value = i; o.text = 'Trace ' + (i + 1) + ': ' + t.name; s.appendChild(o); });
  if (s.options.length) s.selectedIndex = s.options.length - 1; if (old !== '' && s.querySelector('option[value="' + old + '"]')) s.value = old;
}
function qcFreq() { return Number(document.getElementById('freqGHz2').value || document.getElementById('freqGHz').value) * 1e9; }
/* ---- lines of a first-derivative spectrum: every fall from a maximum to the next minimum ---- */
function qcSmooth(y, s) { if (s < .4) return y; var m = Math.ceil(3 * s), k = [], z = 0, i, j; for (i = -m; i <= m; i++) { k.push(Math.exp(-i * i / 2 / s / s)); z += k[i + m]; } return y.map(function (v, a) { var t = 0; for (j = -m; j <= m; j++) t += k[j + m] * y[Math.max(0, Math.min(y.length - 1, a + j))]; return t / z; }); }
function qcLines(x, y, smooth) {
  var dx = (x[x.length - 1] - x[0]) / (x.length - 1), s = qcSmooth(y, smooth / dx), n = s.length, hi = Math.max.apply(null, s), lo = Math.min.apply(null, s), e = .04 * (hi - lo), ext = [], up = null, a = 0, b = 0, i, k, out = [];
  for (i = 1; i < n; i++) {                                         // extrema separated by at least 4 % of the height
    if (s[i] > s[a]) a = i; if (s[i] < s[b]) b = i;
    if (up !== false && s[a] - s[i] > e) { ext.push([a, 1]); up = false; b = i; } else if (up !== true && s[i] - s[b] > e) { ext.push([b, -1]); up = true; a = i; }
  }
  if (up === false) ext.push([b, -1]);
  for (i = 0; i + 1 < ext.length; i++) if (ext[i][1] === 1 && ext[i + 1][1] === -1) {
    a = ext[i][0]; b = ext[i + 1][0]; var mid = (s[a] + s[b]) / 2; for (k = a; k < b && s[k + 1] > mid; k++); var f = (s[k] - mid) / ((s[k] - s[k + 1]) || 1); out.push({ B: x[k] + f * dx, h: s[a] - s[b], w: x[b] - x[a] });
  }
  return out.sort(function (p, q) { return q.h - p.h; });
}
function qcBase(x, y) {                                              // linear baseline through both ends
  var n = y.length, m = Math.max(4, Math.round(n * .04)), av = function (a) { return a.reduce(function (p, q) { return p + q; }, 0) / a.length; }, a = av(y.slice(0, m)), b = av(y.slice(n - m)), xa = av(x.slice(0, m)), xb = av(x.slice(n - m)); return y.map(function (v, i) { return v - a - (b - a) * (x[i] - xa) / (xb - xa); });
}
function qcSim(v, f, x) { return Array.from(EPRfit.simulate(x, f, EPRfit.fromVisual([v]), { modG: Number(document.getElementById('af_mod').value) || 0 })); }
function qcScaled(v, k) { var o = JSON.parse(JSON.stringify(v)), q = function (g) { return String(Number((Number(g) * k).toFixed(6))); }; o.g = Array.isArray(v.g) ? v.g.map(q) : q(v.g); return o; }
function qcIso(g) { g = [].concat(g).map(Number); return g.length === 2 ? (2 * g[0] + g[1]) / 3 : g.reduce(function (a, b) { return a + b; }, 0) / g.length; }
/* find the move of the main line; returns a plain object, does not touch the page */
function qcFind(X, Y, v, f) {
  var p = X.map(function (x, i) { return [Number(x), Number(Y[i])]; }).filter(function (q) { return isFinite(q[0]) && isFinite(q[1]); }).sort(function (a, b) { return a[0] - b[0]; }), n = Math.max(1024, Math.min(8192, p.length)), x = [], y = [], j = 0, i; if (p.length < 32) return null;
  var a = p[0][0], dx = (p[p.length - 1][0] - a) / (n - 1); for (i = 0; i < n; i++) { x[i] = a + i * dx; while (j < p.length - 2 && p[j + 1][0] < x[i]) j++; var t = (x[i] - p[j][0]) / ((p[j + 1][0] - p[j][0]) || 1); y[i] = p[j][1] + Math.max(0, Math.min(1, t)) * (p[j + 1][1] - p[j][1]); }
  var raw = y; y = qcBase(x, y);
  var B0 = f / (QC_HZ_G * qcIso(v.g)), rad = EPRfit.fromVisual([v])[0], half = 10 * rad.w; rad.nuclei.forEach(function (q) { half += q.n * (EPRfit.ELEMENTS[q.el] ? EPRfit.ELEMENTS[q.el].slice(-1)[0][0] : q.I) * Math.max.apply(null, q.A) * 1.1; });
  if (Array.isArray(v.g)) { var gs = v.g.map(Number); half += B0 * (Math.max.apply(null, gs) - Math.min.apply(null, gs)) / qcIso(v.g); }
  var m = Math.min(16384, Math.max(2048, Math.ceil(2 * half / Math.min(dx, rad.w / 12)))), sx = []; for (i = 0; i < m; i++) sx.push(B0 - half + 2 * half * i / (m - 1));
  var sy = qcSim(v, f, sx), sm = .15 * rad.w, S = qcLines(sx, sy, sm), best = null, neg = false;
  var at = function (q) { var k = (q - sx[0]) / (sx[1] - sx[0]), u = Math.floor(k); return u < 0 || u >= m - 1 ? 0 : sy[u] + (k - u) * (sy[u + 1] - sy[u]); }, yy = 0; y.forEach(function (q) { yy += q * q; });
  var corr = function (d) { var c = 0, z = 0; for (var i = 0; i < n; i++) { var q = at(x[i] - d); c += q * y[i]; z += q * q; } return z > 0 && yy > 0 ? c / Math.sqrt(z * yy) : 0; };
  [1, -1].forEach(function (sg) {                                   // -1: spectrum recorded with inverted phase
    var E = qcLines(x, sg === 1 ? y : y.map(function (q) { return -q; }), Math.max(sm, 1.5 * dx)); if (!E.length || !S.length) return;
    E.filter(function (e) { return e.h > .6 * E[0].h; }).slice(0, 12).forEach(function (e, ie) { S.filter(function (q) { return q.h > .85 * S[0].h; }).slice(0, 12).forEach(function (q) { var c = sg * corr(e.B - q.B); if (!best || c > best.r + (sg === -1 ? .15 : 1e-4)) best = { r: c, exp: e.B, sim: q.B, hExp: e.h, first: ie === 0, wExp: e.w, wSim: q.w, sign: sg }; }); });
  });
  if (!best) return null; best.before = best.sign * corr(0); best.field = B0; best.top = Math.max.apply(null, sy.map(Math.abs)); best.hSim = S[0].h; best.shift = best.exp - best.sim; best.k = best.sim / best.exp;
  var v2 = qcScaled(v, best.k), z = qcLines(sx.map(function (q) { return q + best.shift; }), qcSim(v2, f, sx.map(function (q) { return q + best.shift; })), sm).sort(function (p, q) { return Math.abs(p.B - best.exp) - Math.abs(q.B - best.exp); })[0]; best.left = z ? z.B - best.exp : 0; best.v = v2; best.height = best.hExp * best.top / (z ? z.h : best.hSim); best.offset = (raw[0] - y[0] + raw[n - 1] - y[n - 1]) / 2; return best;
}
/* several radicals: common least-squares fit of the amounts; each radical may be placed with its main line on any line of the spectrum.
   The shifts are limited to QC_REACH, their differences to QC_APART. Radicals entered by hand are not moved. */
function qcMix(X, Y, list, f) {
  var p = X.map(function (x, i) { return [Number(x), Number(Y[i])]; }).filter(function (q) { return isFinite(q[0]) && isFinite(q[1]); }).sort(function (a, b) { return a[0] - b[0]; }); if (p.length < 32) return null;
  var n = Math.max(1024, Math.min(2048, p.length)), a = p[0][0], dx = (p[p.length - 1][0] - a) / (n - 1), x = [], y = [], i, j = 0, t; for (i = 0; i < n; i++) { x[i] = a + i * dx; while (j < p.length - 2 && p[j + 1][0] < x[i]) j++; t = (x[i] - p[j][0]) / ((p[j + 1][0] - p[j][0]) || 1); y[i] = p[j][1] + Math.max(0, Math.min(1, t)) * (p[j + 1][1] - p[j][1]); }
  var raw = y; y = qcBase(x, y); var mid = (n - 1) / 2, sq = 0; for (i = 0; i < n; i++) sq += (i - mid) * (i - mid);
  var clean = function (v) { var m = 0, s = 0, k; for (k = 0; k < n; k++) m += v[k]; m /= n; for (k = 0; k < n; k++) s += v[k] * (k - mid); s /= sq; return Float64Array.from(v, function (q, k) { return q - m - s * (k - mid); }); }, dot = function (u, v) { var s = 0; for (var k = 0; k < n; k++) s += u[k] * v[k]; return s; };
  var yc = clean(y), yy = dot(yc, yc); if (!(yy > 0)) return null;
  var ex = qcLines(x, y, 1.5 * dx).filter(function (q, k, L) { return q.h > .08 * L[0].h; }).slice(0, 24); if (!ex.length) return null;
  var S = list.map(function (it) {                                  // fine curve of each radical alone, with amount 1
    var v = Object.assign(qcCopy(it.fixed ? it.now : it.v), { percent: 1 }), w = Number(v.width), pad = QC_REACH + 2, st = Math.min(dx, w / 10), m = Math.min(32768, Math.ceil((x[n - 1] - a + 2 * pad) / st) + 1), sx = [], k; st = (x[n - 1] - a + 2 * pad) / (m - 1); for (k = 0; k < m; k++) sx.push(a - pad + k * st);
    var sy = qcSim(v, f, sx), L = qcLines(sx, sy, .15 * w), top = Math.max.apply(null, sy.map(Math.abs)), memo = {};
    var at = function (d) { var key = d.toFixed(3); if (memo[key]) return memo[key]; var o = new Float64Array(n); for (var k = 0; k < n; k++) { var u = (x[k] - d - sx[0]) / st, q = Math.floor(u); o[k] = q < 0 || q >= m - 1 ? 0 : sy[q] + (u - q) * (sy[q + 1] - sy[q]); } return (memo[key] = { raw: o, c: clean(o) }); };
    var D = []; if (it.fixed || !L.length) D = [0]; else ex.forEach(function (e) { L.filter(function (q) { return q.h > .85 * L[0].h; }).slice(0, 8).forEach(function (q) { var d = e.B - q.B; if (Math.abs(d) <= QC_REACH && !D.some(function (z) { return Math.abs(z - d) < .1 * w; })) D.push(d); }); });
    return { at: at, D: D.length ? D : [0], w: w, main: L.length ? L[0].B : null, top: top, fixed: !!it.fixed };
  }), N = S.length;
  var solve = function (V) {                                        // non-negative least squares over all subsets (few radicals), returns amounts and R2
    var G = V.map(function (u) { return V.map(function (v) { return dot(u, v); }); }), b = V.map(function (u) { return dot(u, yc); }), best = { r2: 0, c: V.map(function () { return 0; }) };
    for (var mask = 1; mask < 1 << N; mask++) { var id = []; for (var k = 0; k < N; k++) if (mask >> k & 1) id.push(k); var M = id.map(function (q) { return id.map(function (z) { return G[q][z] * (q === z ? 1 + 1e-9 : 1); }).concat(b[q]); }), ok = true, q, z, h, u = id.length;
      for (q = 0; q < u && ok; q++) { if (!(M[q][q] > 1e-300)) { ok = false; break; } for (z = q + 1; z < u; z++) { h = M[z][q] / M[q][q]; for (k = q; k <= u; k++) M[z][k] -= h * M[q][k]; } } if (!ok) continue;
      var c = new Array(u); for (q = u - 1; q >= 0; q--) { h = M[q][u]; for (z = q + 1; z < u; z++) h -= M[q][z] * c[z]; c[q] = h / M[q][q]; } if (c.some(function (e) { return e < 0; })) continue;
      var r2 = 0; id.forEach(function (e, k) { r2 += c[k] * b[e]; }); r2 /= yy; if (r2 > best.r2 + 1e-9) { best = { r2: r2, c: V.map(function () { return 0; }) }; id.forEach(function (e, k) { best.c[e] = c[k]; }); } }
    return best;
  };
  var score = function (d) { return solve(d.map(function (q, k) { return S[k].at(q).c; })); }, near = function (d, k, v) { return S[k].fixed || d.every(function (q, z) { return z === k || S[z].fixed || Math.abs(q - v) <= QC_APART; }); }, best = null, seen = {};
  var start = S.findIndex(function (q) { return !q.fixed; }), tried = [], value = function (q) { var m = 0; q.d.forEach(function (v, k) { if (!S[k].fixed) m = Math.max(m, Math.abs(v)); }); return q.r2 * (1 - .2 * Math.pow(m / QC_REACH, 2)); }; if (start < 0) start = 0;   // of two similar agreements the smaller shift is preferred
  S[start].D.forEach(function (d0) {                                 // one search from every position of the first imported radical
    var d = S.map(function (q, k) { if (q.fixed) return 0; if (k === start) return d0; var c = q.D.filter(function (z) { return Math.abs(z - d0) <= QC_APART; }); return c.length ? c.sort(function (u, v) { return Math.abs(u - d0) - Math.abs(v - d0); })[0] : d0; }), cur = score(d), go = true;
    for (var sweep = 0; sweep < 4 && go; sweep++) { go = false; for (var k = 0; k < N; k++) if (!S[k].fixed) S[k].D.concat(d0).forEach(function (v) { if (!near(d, k, v)) return; var e = d.slice(); e[k] = v; var z = score(e); if (z.r2 > cur.r2 + 1e-6) { cur = z; d = e; go = true; } }); }
    var key = d.map(function (q) { return q.toFixed(2); }).join(); if (seen[key]) return; seen[key] = 1; cur = Object.assign({ d: d }, cur); tried.push(cur); if (!best || value(cur) > value(best)) best = cur;
  });
  [.4, .2, .1, .05, .025].forEach(function (h) { for (var rep = 0; rep < 6; rep++) { var moved = false; S.forEach(function (q, k) { if (!q.fixed) [-h, h].forEach(function (e) { var d = best.d.slice(); d[k] += e * q.w; if (Math.abs(d[k]) > QC_REACH || !near(d, k, d[k])) return; var z = score(d); if (z.r2 > best.r2 + 1e-7) { best = Object.assign({ d: d }, z); moved = true; } }); }); if (!moved) break; } });
  var rival = tried.filter(function (q) { return Math.abs(q.d[start] - best.d[start]) > 3 && q.r2 > .85 * best.r2; }).sort(function (u, v) { return v.r2 - u.r2; })[0];
  var zero = score(S.map(function () { return 0; })).r2, sum = best.c.reduce(function (u, v) { return u + v; }, 0), top = 0; if (!(sum > 0)) return null; for (i = 0; i < n; i++) { t = 0; best.c.forEach(function (c, k) { t += c * S[k].at(best.d[k]).raw[i]; }); top = Math.max(top, Math.abs(t)); }
  return { r2: best.r2, before: zero, rival: rival ? { by: rival.d[start] - best.d[start], r2: rival.r2 } : null, height: top, offset: (raw[0] - y[0] + raw[n - 1] - y[n - 1]) / 2, parts: list.map(function (it, k) { var g = it.fixed ? null : qcIso(it.v.g), B = g ? f / (QC_HZ_G * g) : 0, main = S[k].main || B, kf = it.fixed ? 1 : main / (main + best.d[k]); return { shift: best.d[k], sim: main, exp: main + best.d[k], k: kf, amount: 100 * best.c[k] / sum }; }) };
}
function qcApply(list, height) { fillManual(list); document.getElementById('intensity').value = Number(Number(height).toPrecision(5)); eprsim(); }
function qcAlign(fresh) {
  if (!qc.items.length) return; if (fresh !== true) { qc.all = qcSync(); qc.items = qc.all.filter(function (q) { return !q.fixed; }); if (!qc.items.length) { alert('The imported radicals are no longer in the simulation.'); return; } }
  qcTraces(); var sel = document.getElementById('qcTrace'), t = (graphDiv.data || [])[Number(sel.value)], f = qcFreq(); if (!sel.options.length) { alert('Load an experimental spectrum first.'); return; }
  var X = Array.from(t.x), Y = Array.from(t.y), L = qc.all, m;
  if (L.length === 1) {
    m = f > 0 ? qcFind(X, Y, L[0].v, f) : null; if (!m) { qcCalculated('No line was found in the spectrum, so the simulation was not moved.', true); return; }
    L[0].now = Object.assign(m.v, { percent: 100 }); L[0].move = { shift: m.shift, sim: m.sim, exp: m.exp, k: m.k, amount: 100 }; qc.state = { one: true, r: m.r, before: m.before, first: m.first, sign: m.sign, offset: m.offset, height: m.height };
  } else {
    m = f > 0 ? qcMix(X, Y, L, f) : null; if (!m) { qcCalculated('The radicals could not be aligned with the spectrum.', true); return; }
    L.forEach(function (it, k) { var q = m.parts[k]; if (!it.fixed) it.now = qcScaled(it.v, q.k); it.now.percent = Number(q.amount.toFixed(2)); it.move = q; }); qc.state = { r2: m.r2, before: m.before, rival: m.rival, offset: m.offset, height: m.height };
  }
  qc.state.trace = t.name; qc.state.freq = f; qcApply(L.map(function (q) { return q.now; }), qc.state.height); qcReport();
}
function qcCalculated(note, fresh) {
  if (!qc.items.length) return; if (fresh !== true) { qc.all = qcSync(); qc.items = qc.all.filter(function (q) { return !q.fixed; }); if (!qc.items.length) return; }
  qcTraces(); var L = qc.all, tr = document.getElementById('qcTrace'), t = tr.options.length ? graphDiv.data[Number(tr.value)] : null, h = 1, known = fresh !== true && L.every(function (q) { return q.now.percent >= 0; });
  if (t) { var y = Array.from(t.y).map(Number).filter(isFinite); h = (Math.max.apply(null, y) - Math.min.apply(null, y)) / 2 || 1; }
  L.forEach(function (q) { var p = known ? q.now.percent : Number((100 / L.length).toFixed(2)); if (!q.fixed) q.now = qcCopy(q.v); q.now.percent = p; q.move = null; }); qc.state = { none: true, note: note || '', height: h, equal: !known && L.length > 1 }; qcApply(L.map(function (q) { return q.now; }), h); qcReport();
}
function qcUndo() {
  var u = qc.undo.pop(); if (!u) return; qc.items = u.items; qc.state = u.state; document.getElementById('intensity').value = u.intensity;
  if (u.r.length) { fillManual(u.r); eprsim(); } else { document.getElementById('simparam').innerHTML = ''; if (graphDiv.data) swapTraces(/^simulation/, []); }
  if (qc.items.length && qc.state) { qc.all = qcSync(); var k = 0; qc.all.forEach(function (q) { if (!q.fixed && !q.move && u.items[k]) q.move = u.items[k].move; k++; }); qcReport(); } else document.getElementById('qcDone').style.display = 'none';
}
/* ---- report ---- */
function qcSigned(v, d) { return (v < 0 ? '−' : '+') + Math.abs(v).toFixed(d); }
function qcG(g) { return [].concat(g).map(function (q) { return Number(q).toFixed(5); }).join(', '); }
function qcRows() {                                                  // blocks of [title, rows]
  var s = qc.state, L = qc.all, out = [], top = [];
  L.forEach(function (it, i) {
    var R = [], m = it.meta || {}, q = it.move, a = it.now.percent;
    if (it.fixed) { R.push(['Source', 'entered or edited by hand, not moved'], ['g', qcG(it.now.g)]); }
    else {
      R.push(['Source', (m.files || []).join(', ') + (m.method ? ' (' + m.method + ')' : '')]); if (m.average) R.push(['Average', m.average]); if (m.nuclei) R.push(['Nuclei', m.nuclei]);
      R.push(['g before', qcG(it.v.g) + (m.gSource ? ' (' + m.gSource + ')' : '')]);
      if (q) { var g0 = qcIso(it.v.g), g1 = qcIso(it.now.g); R.push(['Main line', 'simulation ' + q.sim.toFixed(2) + ' G, moved to ' + q.exp.toFixed(2) + ' G'], ['Field shift', qcSigned(q.shift, 2) + ' G'], ['g after', qcG(it.now.g) + (Array.isArray(it.now.g) ? ' (all values multiplied by ' + q.k.toFixed(6) + ')' : '')], ['Change of g', qcSigned(g1 - g0, 5) + ' (' + qcSigned((g1 / g0 - 1) * 1e6, 0) + ' ppm)']); }
      R.push(['Set by hand', 'linewidth ' + it.v.width + ' G, Lorentzian ' + it.v.lor + '%']);
    }
    if (L.length > 1) R.push(['Amount', Number(a).toFixed(1) + '%' + (s.none ? s.equal ? ' (equal shares)' : '' : ' (fitted)')]); out.push([L.length > 1 ? 'Radical ' + (i + 1) : '', R]);
  });
  if (s.none) top.push(['Alignment', s.note || 'Not performed. The position follows from the g values above.']);
  else {
    top.push(['Spectrum', s.trace + ', ' + (s.freq / 1e9).toFixed(6) + ' GHz'], ['Height', (s.one ? 'main line scaled to the spectrum' : 'scaled to the spectrum') + ', height ' + Number(s.height.toPrecision(4))]);
    top.push(['Agreement', s.one ? 'correlation ' + s.before.toFixed(3) + ' before, ' + s.r.toFixed(3) + ' after the shift' : 'R² = ' + s.before.toFixed(3) + ' at the calculated g values, ' + s.r2.toFixed(3) + ' after the shifts']); if (!s.one) top.push(['Method', 'all radicals placed together, amounts fitted by least squares']);
  }
  top.push(['Not changed', 'hyperfine couplings, linewidth and line shape']); out.push([L.length > 1 ? 'All radicals' : '', top]); return out;
}
function qcWarn() {
  var s = qc.state, w = [], L = qc.all; if (s.none) return w;
  if (s.one ? s.r < .6 : s.r2 < .5) w.push('The simulation agrees poorly with the spectrum. The aligned lines may not belong together' + (s.one ? ', or the spectrum contains other radicals.' : ', or a radical is missing.'));
  if (!s.one && s.r2 >= .5 && s.r2 < .8) w.push('Positions and amounts are approximate, because the calculated couplings or linewidths do not match the spectrum well. Refine current simulation, under Auto-fit, optimizes them.');
  if (s.one && !s.first) w.push('Several lines are almost equally strong. The strongest line of the spectrum was not used, because another one gives a better overall agreement.');
  if (!s.one) { var no = L.map(function (q, i) { return q.now.percent < 1 ? i + 1 : 0; }).filter(Boolean); if (no.length) w.push('Radical ' + no.join(' and ') + ' does not improve the agreement and received almost no amount.'); }
  if (s.rival) w.push('Another position, about ' + qcSigned(s.rival.by, 1) + ' G away, agrees almost as well (R² = ' + s.rival.r2.toFixed(3) + '). Check which one is chemically reasonable.');
  if (L.some(function (q) { return !q.fixed && q.move && Math.abs(q.move.shift) > 10; })) w.push('The shift is large. Check the microwave frequency and the calculated g value.');
  if (Math.abs(s.offset) > .25 * s.height) w.push('The spectrum has a baseline offset, so both curves are drawn at different heights. Use Baseline correction under Process, then Align main line.');
  if (s.sign < 0) w.push('The spectrum has the opposite sign (phase). The simulation was moved but not inverted.');
  return w;
}
function qcReport() {
  var e = document.getElementById('qcList'), s = qc.state, w = document.getElementById('qcWarn'), n = qc.all.length; e.innerHTML = ''; w.innerHTML = '';
  qcRows().forEach(function (b) { if (b[0]) { var h = document.createElement('dt'); h.className = 'qcHead'; h.textContent = b[0]; e.append(h); } b[1].forEach(function (q) { var a = document.createElement('dt'), d = document.createElement('dd'); a.textContent = q[0]; d.textContent = q[1]; e.append(a, d); }); });
  qcWarn().forEach(function (t) { var p = document.createElement('p'); p.textContent = t; w.append(p); }); w.style.display = w.children.length ? 'block' : 'none';
  var a = qc.all[0], text = s.none ? s.note || (n > 1 ? n + ' radicals with their calculated positions.' : 'Imported with the calculated position.') : s.one ? 'Imported. Main line moved by ' + qcSigned(a.move.shift, 2) + ' G, g changed by ' + qcSigned(qcIso(a.now.g) - qcIso(a.v.g), 5) + '.' : n + ' radicals aligned together, R² = ' + s.r2.toFixed(3) + '. Amounts ' + qc.all.map(function (q) { return Number(q.now.percent).toFixed(1) + '%'; }).join(', ') + '.';
  document.getElementById('qcShort').textContent = text; document.getElementById('qcDone').style.display = 'block'; document.getElementById('qcCalcBtn').disabled = !!s.none;
}
function qcDownload() {
  if (!qc.items.length || !qc.state) return; download('visualEPR_import_report.txt', 'visualEPR, import of calculated EPR parameters\n\n' + qcRows().map(function (b) { return (b[0] ? b[0] + '\n' : '') + b[1].map(function (q) { return (b[0] ? '  ' : '') + q[0] + ': ' + q[1]; }).join('\n'); }).join('\n\n') + '\n' + qcWarn().map(function (t) { return '\nNote: ' + t; }).join('') + '\n\nThe shifts contain the errors of the calculated g values and any field offset of the spectrometer.\nFitted amounts depend on the linewidths and line shapes.\nChanges made by hand after the import are not listed.\n\nCalculated parameters\n' + JSON.stringify(qc.all.map(function (q) { return q.fixed ? q.now : q.v; })) + '\nParameters in the simulation\n' + JSON.stringify(qc.all.map(function (q) { return q.now; })) + '\n');
}
