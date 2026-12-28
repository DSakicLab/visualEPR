/* epr-series.js - one set of radicals for a whole series of spectra (time, temperature, power ...)
   Shared by all spectra: g, couplings, line widths and line shape of every radical.
   Free in every spectrum: the amount of every radical (never negative), a small field shift and a linear baseline.
   The amounts, baseline and shape of the data enter through small matrices only (variable projection), so 300 spectra cost little more than one.
   Uses eprfit.js for the spectra of single radicals. Works in the browser, in workers and in Node.js. */
(function (root, make) { if (typeof module === 'object' && module.exports) module.exports = make(require('./eprfit.js')); else { root.EPRseries = make(root.EPRfit); root.EPRseries._factory = make; } })(typeof self !== 'undefined' ? self : this, function (E) {
'use strict';
var S32 = Math.sqrt(3) / 2;
function dot3(a, b, w) { var s = 0; for (var i = 0; i < w.length; i++) s += a[i] * b[i] * w[i]; return s; }
function dot(a, b) { var s = 0; for (var i = 0; i < a.length; i++) s += a[i] * b[i]; return s; }
function clone(m) { return JSON.parse(JSON.stringify(m)); }
function median(a) { a = Array.from(a).sort(function (p, q) { return p - q; }); return a.length ? (a[a.length - 1 >> 1] + a[a.length >> 1]) / 2 : 0; }
function chol(A, n) {                                // lower factor in place, null when not positive definite
  for (var i = 0; i < n; i++) for (var j = 0; j <= i; j++) { var s = A[i * n + j]; for (var k = 0; k < j; k++) s -= A[i * n + k] * A[j * n + k]; if (i === j) { if (!(s > 0)) return null; A[i * n + i] = Math.sqrt(s); } else A[i * n + j] = s / A[j * n + j]; } return A;
}
function cholUse(L, b, n) { var x = Float64Array.from(b), i, k; for (i = 0; i < n; i++) { for (k = 0; k < i; k++) x[i] -= L[i * n + k] * x[k]; x[i] /= L[i * n + i]; } for (i = n - 1; i >= 0; i--) { for (k = i + 1; k < n; k++) x[i] -= L[k * n + i] * x[k]; x[i] /= L[i * n + i]; } return x; }
/* least squares with non-negative amounts from the normal equations (all subsets by Lawson-Hanson; G has unit diagonal) */
function nnls(G, b, n) {
  var x = new Float64Array(n), set = [], inSet = new Uint8Array(n), i, it, big = 0; for (i = 0; i < n; i++) big = Math.max(big, Math.abs(b[i]));
  var solve = function () { var m = set.length, A = new Float64Array(m * m), r = new Float64Array(m); for (var p = 0; p < m; p++) { r[p] = b[set[p]]; for (var q = 0; q < m; q++) A[p * m + q] = G[set[p] * n + set[q]] + (p === q ? 1e-9 : 0); } return chol(A, m) ? cholUse(A, r, m) : null; };
  for (it = 0; it < 5 * n + 5; it++) {
    var best = -1, bw = 1e-9 * big; for (i = 0; i < n; i++) if (!inSet[i]) { var w = b[i]; for (var j = 0; j < n; j++) w -= G[i * n + j] * x[j]; if (w > bw) { bw = w; best = i; } }
    if (best < 0) break; inSet[best] = 1; set.push(best);
    for (;;) {
      var s = solve(); if (!s) { set.pop(); inSet[best] = 0; it = 1e9; break; }
      var al = 1, neg = false; set.forEach(function (c, p) { if (s[p] <= 0) { neg = true; al = Math.min(al, x[c] / (x[c] - s[p])); } });
      if (!neg) { x.fill(0); set.forEach(function (c, p) { x[c] = s[p]; }); break; }
      set.forEach(function (c, p) { x[c] += al * (s[p] - x[c]); }); set = set.filter(function (c) { if (x[c] <= 1e-12 * big) { x[c] = 0; inSet[c] = 0; return false; } return true; }); if (!set.length) break;
    }
  }
  return { x: x, set: set };
}
/* spectrum moved by d gauss (four-point interpolation) */
function shift(y, d, dx) {
  var n = y.length, o = new Float64Array(n), s = d / dx, k = Math.floor(s), f = s - k; if (Math.abs(d) < 1e-9) return Float64Array.from(y);
  var u = 1 - f, a = -u * (u - 1) * (u - 2) / 6, b = (u + 1) * (u - 1) * (u - 2) / 2, c = -(u + 1) * u * (u - 2) / 2, e = (u + 1) * u * (u - 1) / 6, at = function (i) { return y[i < 0 ? 0 : i >= n ? n - 1 : i]; };
  for (var i = 0; i < n; i++) { var j = i - k - 1; o[i] = a * at(j - 1) + b * at(j) + c * at(j + 1) + e * at(j + 2); } return o;
}
function slope(y, dx) { var n = y.length, o = new Float64Array(n); for (var i = 2; i < n - 2; i++) o[i] = (8 * (y[i + 1] - y[i - 1]) - (y[i + 2] - y[i - 2])) / 12 / dx; return o; }
function noiseOf(y) { var d = []; for (var i = 4; i < y.length; i++) d.push(Math.abs(y[i] - 4 * y[i - 1] + 6 * y[i - 2] - 4 * y[i - 3] + y[i - 4])); return 1.4826 * median(d) / Math.sqrt(70); }

/* ---------- data ----------
   x: field (uniform, G); Y: spectra; t: time or another variable; f: Hz
   opt: modG, bins (spectra after averaging neighbours, 24), error (relative error of the model, 0.015), wMin, wMax, maxShift (G) */
function Series(x, Y, t, f, opt) {
  opt = this.opt = Object.assign({ modG: 0, bins: 24, error: 0.015, maxShift: 1.5, elements: ['H', 'N'], maxRadicals: 5, maxNuclei: 3, maxEquiv: 1, gain: 0.15, nitroxide: true, tumbling: true, broaden: true }, opt || {});
  this.x = Float64Array.from(x); this.dx = (x[x.length - 1] - x[0]) / (x.length - 1); this.t = Array.from(t, Number); this.f = f; var S = this, top = 0;
  this.raw = Y.map(function (y) { y = Float64Array.from(y); var m = median(y); return y.map(function (v) { v -= m; if (Math.abs(v) > top) top = Math.abs(v); return v; }); }); this.scale = top || 1; this.raw.forEach(function (y) { for (var i = 0; i < y.length; i++) y[i] /= S.scale; });
  this.noise = this.raw.map(noiseOf); this.d = opt.shifts ? Float64Array.from(opt.shifts) : this.align(); this.b = opt.broads ? Float64Array.from(opt.broads) : new Float64Array(this.raw.length); this.bin();
}
/* first estimate of the field shifts: every spectrum against the mean of its aligned neighbours, because the composition changes little between neighbours */
Series.prototype.align = function () {
  var S = this, T = S.raw.length, d = new Float64Array(T), order = [], i, amp = S.raw.map(function (y, k) { return Math.sqrt(Math.max(0, dot(y, y) / y.length - S.noise[k] * S.noise[k])); }), s0 = amp.indexOf(Math.max.apply(0, amp));
  for (i = s0 + 1; i < T; i++) order.push([i, -1]); for (i = s0 - 1; i >= 0; i--) order.push([i, 1]); if (!S.opt.maxShift || T < 2) return d;
  order.forEach(function (o) {
    var k = o[0], ref = new Float64Array(S.x.length), n = 0; for (var q = 1; q <= 5; q++) { var j = k + o[1] * q; if (j < 0 || j >= T || o[1] < 0 && j < s0 || o[1] > 0 && j > s0) break; var y = shift(S.raw[j], -d[j], S.dx); for (var p = 0; p < y.length; p++) ref[p] += y[p]; n++; }
    if (amp[k] < 2 * S.noise[k] * 0.3) { d[k] = d[k + o[1]]; return; } d[k] = d[k + o[1]];
    for (var it = 0; it < 4; it++) { var a = shift(S.raw[k], -d[k], S.dx), g = slope(ref, S.dx), c = dot(a, ref) / dot(ref, ref), num = 0, den = 0; for (p = 5; p < a.length - 5; p++) { num -= (a[p] - c * ref[p]) * c * g[p]; den += c * c * g[p] * g[p]; } var st = Math.max(-0.1, Math.min(0.1, num / (den || 1))); d[k] += st; if (Math.abs(st) < 1e-4) break; }
  });
  var m = median(d); return d.map(function (v) { return Math.max(-S.opt.maxShift, Math.min(S.opt.maxShift, v - m)); });
};
/* averages of neighbouring spectra after alignment, weighted by their expected error: noise plus a share of the signal that no model describes */
Series.prototype.bin = function () {
  var S = this, T = S.raw.length, B = Math.min(S.opt.bins, T), q = 1, w = S.opt.wMin || 0.25; while ((q + 1) * S.dx <= w / 3.5) q++; var n = Math.floor(S.x.length / q); S.q = q; S.bx = new Float64Array(n); for (var i = 0; i < n; i++) for (var j = 0; j < q; j++) S.bx[i] += S.x[i * q + j] / q;
  S.P = new E.Problem(S.bx, new Float64Array(n), S.f, { modG: S.opt.modG, baseline: 1 }); var b0 = new Float64Array(n).fill(1 / Math.sqrt(n)), b1 = S.P.base[1].slice(), l = Math.sqrt(dot(b1, b1)); b1 = b1.map(function (v) { return v / l; }); S.base = [b0, b1];
  S.flat = function (y) { S.base.forEach(function (b) { var c = dot(b, y); for (var i = 0; i < y.length; i++) y[i] -= c * b[i]; }); return y; };
  S.reduce = function (k) { var y = shift(S.raw[k], -S.d[k], S.dx), o = new Float64Array(n); for (var i = 0; i < n; i++) for (var j = 0; j < q; j++) o[i] += y[i * q + j] / q; return S.flat(o); };
  S.Y = []; S.sig = []; S.bt = []; S.group = []; S.mean = [];
  for (var b = 0; b < B; b++) { var lo = Math.floor(b * T / B), hi = Math.floor((b + 1) * T / B), y = new Float64Array(n), e = 0, tt = 0, g = []; for (var k = lo; k < hi; k++) { var z = S.reduce(k); for (i = 0; i < n; i++) y[i] += z[i] / (hi - lo); e += S.noise[k] * S.noise[k]; tt += S.t[k] / (hi - lo); g.push(k); }
    var nz = Math.sqrt(e / q) / (hi - lo), rms = Math.sqrt(Math.max(0, dot(y, y) / n)), sg = Math.sqrt(nz * nz + Math.pow(S.opt.error * rms, 2)); S.mean.push(Float64Array.from(y)); for (i = 0; i < n; i++) y[i] /= sg; S.Y.push(y); S.sig.push(sg); S.bt.push(tt); S.group.push(g); }
  /* marked spectra: each is added once more by itself, with the weight opt.focusWeight */
  (S.opt.focus || []).forEach(function (k) { if (!(k >= 0 && k < T)) return; var y = S.reduce(k), rms = Math.sqrt(dot(y, y) / n), sg = Math.sqrt(S.noise[k] * S.noise[k] / q + Math.pow(S.opt.error * rms, 2)) / Math.sqrt(S.opt.focusWeight || 4); S.mean.push(Float64Array.from(y)); for (i = 0; i < n; i++) y[i] /= sg; S.Y.push(y); S.sig.push(sg); S.bt.push(S.t[k]); S.group.push([k]); }); S.bins = B; B = S.Y.length;
  S.yy = S.Y.map(function (y) { return dot(y, y); }); S.tss = S.yy.reduce(function (a, v) { return a + v; }, 0); S.n = n; S.T = B;
  S.lim = { wMin: Math.max(1.2 * S.bx[1] - 1.2 * S.bx[0], S.opt.wMin || 0.05), wMax: S.opt.wMax || 3, aMax: S.opt.aMax || 0.4 * n * (S.bx[1] - S.bx[0]) };
  /* Fourier components up to the highest frequency that the narrowest line can have; extra Lorentzian broadening is a simple weight there */
  S.F = Math.min(S.P.K - 1, Math.ceil(7 / (S32 * Math.max(S.lim.wMin, 0.25)) / S.P.dw)); S.U = S.Y.map(function (y) { return S.four(y); });
};
/* half spectrum of data as [real, imaginary], scaled so that products with model vectors are sums over the field */
Series.prototype.four = function (y) { var S = this, z = S.P.dataSpectrum(y), F = S.F, u = new Float64Array(2 * F), c = Math.sqrt(2 / S.P.M); for (var k = 1; k < F; k++) { u[k] = z.re[k] * c; u[F + k] = z.im[k] * c; } return u; };
Series.prototype.vec = function (a) { var S = this, F = S.F, v = new Float64Array(2 * F), c = Math.sqrt(2 * S.P.M), g = S.P.gen; for (var k = 1; k < F; k++) { v[k] = -a.im[k] * g[k] * c; v[F + k] = a.re[k] * g[k] * c; } return v; };
Series.prototype.damp = function (b, p) { var F = this.F, e = new Float64Array(F), q = Math.exp(-S32 * b * p * this.P.dw), v = 1; for (var k = 0; k < F; k++) { e[k] = v; v *= q; } return e; };
/* product of two vectors for every frequency */
function prod(a, b, F) { var o = new Float64Array(F); for (var k = 0; k < F; k++) o[k] = a[k] * b[k] + a[F + k] * b[F + k]; return o; }
/* ---------- model: { radicals: [{ g:[g], w, lor (0..1), nuclei:[{el,n,A:[a]}] }] } ---------- */
function params(m) { var d = []; m.radicals.forEach(function (r, i) { d.push({ r: i, k: 'g' }, { r: i, k: 'w' }); r.nuclei.forEach(function (_, j) { d.push({ r: i, k: 'A', j: j }); }); if (r.kiv) d.push({ r: i, k: 'B' }, { r: i, k: 'C' }); d.push({ r: i, k: 'lor' }); }); return d; }
function get(m, d) { var r = m.radicals[d.r]; return d.k === 'g' ? r.g[0] : d.k === 'A' ? r.nuclei[d.j].A[0] : d.k === 'B' || d.k === 'C' ? r.kiv[d.k] : r[d.k]; }
function set(m, d, v) { var r = m.radicals[d.r]; if (d.k === 'g') r.g[0] = v; else if (d.k === 'A') r.nuclei[d.j].A[0] = v; else if (d.k === 'B' || d.k === 'C') r.kiv[d.k] = v; else r[d.k] = v; }
function mix(a, x, b, y) { var K = a.re.length, re = new Float64Array(K), im = new Float64Array(K); for (var k = 0; k < K; k++) { re[k] = a.re[k] * x + b.re[k] * y; im[k] = a.im[k] * x + b.im[k] * y; } return { re: re, im: im }; }
Series.prototype.columns = function (m) { var S = this, R = m.radicals.map(function (r) { return S.P.radical({ g: r.g, w: r.w, nuclei: r.nuclei, kiv: r.kiv || null }); }), M = R.map(function (q, i) { var l = m.radicals[i].lor; return mix(q.L, l, q.G, 1 - l); }); return { R: R, M: M, V: M.map(function (a) { return S.vec(a); }) }; };
/* amounts and misfit in every averaged spectrum; J: matrices for the refinement. m.broad: extra broadening of every averaged spectrum in G */
Series.prototype.evaluate = function (m) {
  if (m.broad && m.broad.length !== this.T) m = { radicals: m.radicals };          // broadening of other averaged spectra
  var S = this, K = m.radicals.length, F = S.F, q = S.columns(m), V = q.V, i, j, t, o = { rss: 0, c: [], rt: [], sets: [], V: V, M: q.M, len: [], G: [] }, br = m.broad, PP = [], flat = !br || br.every(function (v) { return !v; }), G0 = null, l0;
  for (i = 0; i < K; i++) for (j = 0; j <= i; j++) PP.push(prod(V[i], V[j], F)); var one = S.damp(0, 1);
  for (t = 0; t < S.T; t++) {
    var e1 = flat ? one : S.damp(br[t], 1), G, l; if (flat && G0) { G = G0; l = l0; } else { var e2 = flat ? one : S.damp(br[t], 2); G = new Float64Array(K * K); l = new Float64Array(K); for (i = 0; i < K; i++) l[i] = Math.sqrt(dot(PP[i * (i + 1) / 2 + i], e2)) || 1; for (i = 0; i < K; i++) for (j = 0; j <= i; j++) G[i * K + j] = G[j * K + i] = dot(PP[i * (i + 1) / 2 + j], e2) / l[i] / l[j]; G0 = G; l0 = l; }
    var b = V.map(function (v, k) { return dot(prod(v, S.U[t], F), e1) / l[k]; }), s = nnls(G, b, K), r = S.yy[t]; for (i = 0; i < K; i++) { r -= 2 * s.x[i] * b[i]; for (j = 0; j < K; j++) r += s.x[i] * s.x[j] * G[i * K + j]; } r = Math.max(r, 0); o.rss += r; o.rt.push(r); o.c.push(s.x); o.sets.push(s.set); o.G.push(G); o.len.push(l);
  }
  o.J = function () {
    var D = [], own = []; q.R.forEach(function (rad, k) { var lo = m.radicals[k].lor, L = rad.deriv(lo, 1 - lo); L.push(mix(rad.L, 1, rad.G, -1)); L.forEach(function (d) { D.push(S.vec(d)); own.push(k); }); });
    var n = D.length, H = new Float64Array(n * n), g = new Float64Array(n), a, b, p, u, QD = [], QC = [], DD, DC, node = null, bm = 0; for (a = 0; a < n; a++) { for (b = 0; b <= a; b++) QD.push(prod(D[a], D[b], F)); for (p = 0; p < K; p++) QC.push(prod(D[a], V[p], F)); }
    for (t = 0; t < S.T; t++) {
      var c = o.c[t], st = o.sets[t], z = st.length, l = o.len[t], G = o.G[t]; if (!z) continue; var A = new Float64Array(z * z); for (p = 0; p < z; p++) for (u = 0; u < z; u++) A[p * z + u] = G[st[p] * K + st[u]] + (p === u ? 1e-9 : 0); if (!chol(A, z)) continue;
      if (!flat || !DD) { var e1 = flat ? one : S.damp(br[t], 1), e2 = flat ? one : S.damp(br[t], 2); if (flat) DD = QD.map(function (v) { return dot(v, e2); }); else { if (!node) { bm = Math.max.apply(0, br); node = [0, bm / 3, 2 * bm / 3, bm].map(function (b) { var z = S.damp(b, 2); return QD.map(function (v) { return dot(v, z); }); }); } var h = 3 * br[t] / bm, c0 = -(h - 1) * (h - 2) * (h - 3) / 6, c1 = h * (h - 2) * (h - 3) / 2, c2 = -h * (h - 1) * (h - 3) / 2, c3 = h * (h - 1) * (h - 2) / 6; DD = QD.map(function (_, i) { return c0 * node[0][i] + c1 * node[1][i] + c2 * node[2][i] + c3 * node[3][i]; }); } DC = QC.map(function (v) { return dot(v, e2); }); }
      var W = [], x = c.map(function (v, k) { return v / l[k]; }); for (a = 0; a < n; a++) { var v = new Float64Array(z); if (c[own[a]]) { for (p = 0; p < z; p++) { v[p] = DC[a * K + st[p]] / l[st[p]]; for (u = 0; u < p; u++) v[p] -= A[p * z + u] * v[u]; v[p] /= A[p * z + p]; } var e = dot(prod(D[a], S.U[t], F), flat ? one : e1); for (p = 0; p < K; p++) e -= x[p] * DC[a * K + p]; g[a] += x[own[a]] * e; } W.push(v); }
      for (a = 0; a < n; a++) if (c[own[a]]) for (b = 0; b <= a; b++) if (c[own[b]]) { var hh = x[own[a]] * x[own[b]] * (DD[a * (a + 1) / 2 + b] - dot(W[a], W[b])); H[a * n + b] += hh; if (a !== b) H[b * n + a] += hh; }
    }
    return { H: H, g: g, n: n };
  };
  return o;
};
/* one spectrum (Fourier vector u) with fixed radicals: amounts, and the steps that improve the field shift and the broadening */
Series.prototype.single = function (V, u, yy, br, steps) {
  var S = this, K = V.length, F = S.F, e1 = S.damp(br, 1), W = V.map(function (v) { var o = new Float64Array(2 * F); for (var k = 0; k < F; k++) { o[k] = v[k] * e1[k]; o[F + k] = v[F + k] * e1[k]; } return o; }), l = W.map(function (v) { return Math.sqrt(dot(v, v)) || 1; }), G = new Float64Array(K * K), i, j, k; for (i = 0; i < K; i++) for (j = 0; j <= i; j++) G[i * K + j] = G[j * K + i] = dot(W[i], W[j]) / l[i] / l[j];
  var b = W.map(function (v, i) { return dot(v, u) / l[i]; }), s = nnls(G, b, K), R = Float64Array.from(u), M = new Float64Array(2 * F); for (i = 0; i < K; i++) if (s.x[i]) { var a = s.x[i] / l[i]; for (k = 0; k < 2 * F; k++) M[k] += a * W[i][k]; } for (k = 0; k < 2 * F; k++) R[k] -= M[k]; var rss = yy; for (i = 0; i < K; i++) { rss -= 2 * s.x[i] * b[i]; for (j = 0; j < K; j++) rss += s.x[i] * s.x[j] * G[i * K + j]; }
  var o = { x: s.x, l: l, G: G, rss: Math.max(0, rss), set: s.set }; if (!steps || !s.set.length) return o;
  var ds = new Float64Array(2 * F), db = new Float64Array(2 * F), w = S.P.dw; for (k = 0; k < F; k++) { ds[k] = k * w * M[F + k]; ds[F + k] = -k * w * M[k]; db[k] = -S32 * k * w * M[k]; db[F + k] = -S32 * k * w * M[F + k]; }
  var Q = []; s.set.forEach(function (i) { var v = Float64Array.from(W[i]); Q.forEach(function (q) { var d = dot(v, q); for (var k = 0; k < v.length; k++) v[k] -= d * q[k]; }); var n = Math.sqrt(dot(v, v)); if (n > 1e-6 * l[i]) { for (var k = 0; k < v.length; k++) v[k] /= n; Q.push(v); } }); [ds, db].forEach(function (v) { Q.forEach(function (q) { var d = dot(v, q); for (var k = 0; k < v.length; k++) v[k] -= d * q[k]; }); });
  var a11 = dot(ds, ds), a22 = dot(db, db), a12 = dot(ds, db), g1 = dot(ds, R), g2 = dot(db, R); o.hs = a11; o.hb = a22; var det = a11 * a22 - a12 * a12; if (S.opt.broaden && det > 1e-9 * a11 * a22) { o.ds = (g1 * a22 - g2 * a12) / det; o.db = (g2 * a11 - g1 * a12) / det; } else { o.ds = a11 ? g1 / a11 : 0; o.db = 0; } return o;
};
/* broadening of the averaged spectra for fixed radicals */
Series.prototype.widen = function (m, ev) {
  var S = this; if (!S.opt.broaden || S.T < 2) return null; var t = clone(m), w = Math.min.apply(0, m.radicals.map(function (r) { return r.w; })), any = false; t.broad = S.U.map(function (u, i) { var b0 = m.broad ? m.broad[i] : 0, s = S.single(ev.V, u, S.yy[i], b0, true); if (!s.db) return b0; var ridge = 4 / w / w, st = (s.db * s.hb - ridge * b0) / (s.hb + ridge); st = Math.max(-0.4 * (w + b0), Math.min(0.4 * (w + b0), st)); var v = Math.max(0, Math.min(4 * w, b0 + st)); if (Math.abs(v - b0) > 1e-4) any = true; return v; }); return any ? t : null;
};
Series.prototype.clamp = function (m) { var S = this, L = S.lim, a = S.P.gOf(S.bx[S.n - 1]), b = S.P.gOf(S.bx[0]); m.radicals.forEach(function (r) { r.g[0] = Math.min(b, Math.max(a, r.g[0])); r.w = Math.min(L.wMax, Math.max(L.wMin, r.w)); r.lor = Math.min(1, Math.max(0, r.lor)); r.nuclei.forEach(function (n) { n.A[0] = Math.min(L.aMax, Math.abs(n.A[0])); }); if (r.kiv) { var B = r.kiv.B, C = r.kiv.C, low = Math.min(B + C, C - B, 0), hi = Math.max(B + C, C - B); if (low < -0.6 * r.w) { r.kiv.B *= 0.6 * r.w / -low; r.kiv.C *= 0.6 * r.w / -low; } else if (hi > 2 * r.w) { r.kiv.B *= 2 * r.w / hi; r.kiv.C *= 2 * r.w / hi; } } }); return m; };
Series.prototype.refine = function (m0, max, tol) { if (m0.broad && m0.broad.length !== this.T) m0 = { radicals: m0.radicals };
  var S = this, m = S.clamp(clone(m0)), D = params(m), n = D.length, ev = S.evaluate(m, true), lam = 1e-3, small = 0, it, i; max = max || 40; tol = tol || 1e-6;
  for (it = 0; it < max; it++) {
    var Q = ev.J(), ok = false, t, e; for (var tr = 0; tr < 8; tr++) {
      var A = Q.H.slice(); for (i = 0; i < n; i++) A[i * n + i] = Q.H[i * n + i] * (1 + lam) + 1e-12 + (Q.H[i * n + i] > 0 ? 0 : 1); if (chol(A, n)) { var s = cholUse(A, Q.g, n); t = clone(m);
        for (i = 0; i < n; i++) { var d = D[i], v = get(m, d), r = m.radicals[d.r], li = d.k === 'g' ? 2 * r.w * r.g[0] / S.P.B0(r.g[0]) : d.k === 'lor' ? 0.4 : d.k === 'w' || d.k === 'B' || d.k === 'C' ? 0.4 * r.w : 0.35 * (v + r.w); if (d.k === 'lor' && (v <= 0 && s[i] < 0 || v >= 1 && s[i] > 0)) continue; set(t, d, v + Math.max(-li, Math.min(li, s[i]))); }
        S.clamp(t); e = S.evaluate(t, true); if (e.rss < ev.rss) { ok = true; break; } } lam *= 6; }
    if (!ok) { t = m; e = ev; } var rss0 = ev.rss; m = t; ev = e; var wd = S.widen(m, ev); if (wd) { var ew = S.evaluate(wd); if (ew.rss < ev.rss) { m = wd; ev = ew; ok = true; } } if (!ok) break; var rel = (rss0 - ev.rss) / rss0; lam = Math.max(1e-8, lam / 6); if (rel < tol) { if (++small > 1) break; } else small = 0;
  }
  return { m: m, ev: ev, rss: ev.rss, k: count(m) };
};
function count(m) { return m.radicals.reduce(function (s, r) { return s + 3 + (r.kiv ? 2 : 0) + r.nuclei.reduce(function (a, n) { return a + 1 + (n.n > 1 ? 1 : 0); }, 0); }, 0); }
/* model spectra on the field axis: M is a list of Fourier spectra, a their amounts, b the broadening */
Series.prototype.field = function (M, a, b) { var S = this, K = S.P.K, re = new Float64Array(K), im = new Float64Array(K), q = Math.exp(-S32 * (b || 0) * S.P.dw); M.forEach(function (z, i) { var v = a[i]; if (v) for (var k = 0; k < K; k++) { re[k] += v * z.re[k]; im[k] += v * z.im[k]; v *= q; } }); return S.flat(S.P.toField([{ re: re, im: im }])[0]); };
/* residual of the averaged spectra (weighted) */
Series.prototype.residual = function (f) { var S = this; return S.Y.map(function (y, t) { var r = Float64Array.from(y); if (f) { var v = S.field(f.ev.M, Array.from(f.ev.c[t], function (c, k) { return c / f.ev.len[t][k]; }), f.m.broad ? f.m.broad[t] : 0); for (var i = 0; i < r.length; i++) r[i] -= v[i]; } return r; }); };
/* new field shifts from the model, for every single spectrum */
Series.prototype.reshift = function (f) {
  var S = this, moved = 0; if (!S.opt.maxShift) return 0; if (f.m.broad) S.group.forEach(function (g, t) { g.forEach(function (k) { S.b[k] = f.m.broad[t]; }); });
  S.raw.forEach(function (_, k) { var y = S.reduce(k), s = S.single(f.ev.V, S.four(y), dot(y, y), S.b[k], true), e2 = S.noise[k] * S.noise[k] / S.q; if (!s.set.length || !(s.hs > 2500 * e2)) return; var st = Math.max(-0.05, Math.min(0.05, s.ds)); S.d[k] = Math.max(-S.opt.maxShift, Math.min(S.opt.maxShift, S.d[k] + st)); moved = Math.max(moved, Math.abs(st)); });
  var m = median(S.d); for (var k = 0; k < S.d.length; k++) S.d[k] -= m; S.bin(); return moved;
};
/* ---------- statistics ---------- */
function corr(r) { var n = r.length, c0 = dot(r, r), tau = 1; if (!c0) return 1; for (var l = 1; l < n / 4; l++) { var c = 0; for (var i = l; i < n; i++) c += r[i] * r[i - l]; c /= c0; if (c < 0.05) break; tau += 2 * c; } return tau; }
Series.prototype.neff = function (f) { var S = this; if (!f.neff) { var R = S.residual(f), tau = median(R.map(corr)); f.neff = Math.max(50, S.T * S.n / tau); } return f.neff; };
/* evidence for b over a; every radical also costs one amount per averaged spectrum */
Series.prototype.dBIC = function (a, b) { var S = this, ne = S.neff(b), N = S.T * S.n, A = function (f) { return f.k + S.T * f.m.radicals.length; }; return ne * Math.log((a ? a.rss : S.tss) / b.rss) - ((b ? A(b) : 0) - (a ? A(a) : 0)) * Math.log(ne); };
function name(r) { return r.nuclei.slice().sort(function (a, b) { return b.A[0] - a.A[0]; }).map(function (n) { return (n.n > 1 ? n.n : '') + n.el; }).join('+') || 'singlet'; }
function label(m) { return m.radicals.map(name).sort().join(' | '); }
/* largest patterns left in the residual: right singular vectors by power iteration */
Series.prototype.patterns = function (f, n) {
  var S = this, R = S.residual(f), out = []; for (var q = 0; q < n; q++) { var u = R.map(function (r) { return Math.sqrt(dot(r, r)); }), v; for (var it = 0; it < 60; it++) { v = new Float64Array(S.n); R.forEach(function (r, t) { for (var i = 0; i < S.n; i++) v[i] += u[t] * r[i]; }); var l = Math.sqrt(dot(v, v)) || 1; for (var i = 0; i < S.n; i++) v[i] /= l; u = R.map(function (r) { return dot(r, v); }); }
    var s = u.reduce(function (a, b) { return a + b; }, 0) < 0 ? -1 : 1; out.push({ v: v.map(function (x) { return x * s; }), u: u.map(function (x) { return x * s; }), s: Math.sqrt(dot(u, u)) }); R = R.map(function (r, t) { return r.map(function (x, i) { return x - u[t] * v[i]; }); }); } return out;
};
/* ---------- work units, so that they can run in workers ---------- */
Series.prototype.run = function (k) {
  var S = this, o = S.opt;
  if (k.k === 'fit') { var f = S.refine(k.m, k.it || 12, 1e-4); return { m: f.m, rss: f.rss }; }
  if (k.k === 'seed') return S.scan(k.y, k.w, k.top || 14);
  if (k.k === 'grow') return S.grow(k.m, k.q);
};
/* radicals that could make a pattern: all single groups and pairs of nuclei on a grid, then a third group, each at its best field (matched filter) */
Series.prototype.scan = function (y, w0, top) {
  var S = this, P = S.P, o = S.opt, Y = P.dataSpectrum(y), els = o.elements.filter(function (e) { return e !== 'C'; }), span = S.n * P.dx, I = function (e) { return E.ELEMENTS[e][0][0]; }, amax = function (e) { return Math.min(S.lim.aMax, e === 'H' ? 30 : 40); }, cache = {}, step = Math.max(w0 / 2, span / 500), st2 = Math.max(step, span / 150), wc = Math.max(w0, 1.6 * st2);
  P.k1 = Math.max(0, Math.floor((P.B0(o.gMax || 2.015) - P.x0) / P.dx)); P.k2 = Math.min(P.N, Math.ceil((P.B0(o.gMin || 2.0) - P.x0) / P.dx)); if (P.k2 <= P.k1) { P.k1 = 0; P.k2 = P.N; }
  var mk = function (nuc, w) { var m = P.match(Y, nuc, w, cache); return { tag: nuc.map(function (n) { return n.el + n.n; }).join(), a: nuc.map(function (n) { return n.A[0]; }), nuc: nuc, w: w, gain: m.gain, B: m.B }; }, peaks = function (L, n, sep) { L.sort(function (a, b) { return b.gain - a.gain; }); var out = []; for (var i = 0; i < L.length && out.length < n; i++) if (!out.some(function (p) { return p.tag === L[i].tag && p.a.every(function (v, j) { return Math.abs(v - L[i].a[j]) < sep; }); })) out.push(L[i]); return out; };
  var L0 = [mk([], w0)], l1 = [], g = [], l3 = [], eq = []; for (var q = 1; q <= o.maxEquiv; q++) eq.push(q);
  els.forEach(function (el) { eq.forEach(function (n) { for (var a = 0.8 * w0; a <= amax(el) && 2 * a * n * I(el) < span; a += step) l1.push(mk([{ el: el, n: n, A: [a] }], w0)); }); }); l1 = peaks(l1, 6, 2 * step); var pol = [];
  if (o.maxNuclei > 1) { els.forEach(function (e1, i) { els.forEach(function (e2, j) { if (j < i) return; for (var a = wc; a <= amax(e1); a += st2) for (var b = wc; b <= (e1 === e2 ? a : amax(e2)); b += st2) if (2 * a * I(e1) + 2 * b * I(e2) < span) g.push(mk([{ el: e1, n: 1, A: [a] }, { el: e2, n: 1, A: [b] }], wc)); }); }); if (o.nitroxide) g = g.filter(function (p) { return S.legal(p); }); pol = peaks(g, 8, 2 * st2).map(function (p) { return P.polish(Y, p, w0, cache); });
    l1.slice(0, 3).forEach(function (s) { var L = []; els.forEach(function (el) { eq.forEach(function (n) { for (var a = 0.8 * w0; a <= Math.min(12, amax(el)); a += step) L.push(mk(s.nuc.concat([{ el: el, n: n, A: [a] }]), w0)); }); }); if (o.nitroxide) L = L.filter(function (p) { return S.legal(p); }); pol = pol.concat(peaks(L, 3, 2 * step)); }); }
  if (o.maxNuclei > 2) peaks(pol.slice(), 5, 2 * step).forEach(function (s) { var L = []; els.forEach(function (el) { eq.forEach(function (n) { for (var a = 0.8 * w0; a <= Math.min(9, amax(el)); a += step) L.push(mk(s.nuc.concat([{ el: el, n: n, A: [a] }]), w0)); }); }); l3 = l3.concat(peaks(L, 2, 2 * step)); });
  var ok = function (s) { return S.legal(s); }, all = L0.concat(l1.slice(0, 3), peaks(pol.filter(ok), 8, 2 * step), peaks(l3.filter(ok), 8, 2 * step)).filter(ok); return all.sort(function (a, b) { return b.gain - a.gain; }).slice(0, top).map(function (s) { return { g: [P.gOf(s.B)], w: s.w, lor: 0.5, nuclei: clone(s.nuc) }; });
};
/* spin adducts are nitroxides: exactly one nitrogen with a coupling above 5 G */
Series.prototype.legal = function (r) { var g = r.g ? r.g[0] : r.g0; if (this.opt.nitroxide && g && (g < 2.0025 || g > 2.0102)) return false; return !this.opt.nitroxide || (r.nuclei || r.nuc).filter(function (n) { return n.el === 'N' && n.A[0] > 6.5; }).reduce(function (s, n) { return s + n.n; }, 0) === 1; };
/* structure changes of radical q: remove, add or replace one group of nuclei */
Series.prototype.grow = function (m, q) {
  var S = this, o = S.opt, out = [], r = m.radicals[q], put = function (nu, w) { var t = clone(m), kq = r.kiv && r.nuclei[r.kiv.q]; t.radicals[q].nuclei = nu; if (kq) { var z = nu.findIndex(function (n) { return n.el === kq.el && n.A[0] === kq.A[0]; }); if (z < 0) delete t.radicals[q].kiv; else t.radicals[q].kiv.q = z; } if (!S.legal(t.radicals[q])) return; if (w) t.radicals[q].w = w; out.push(t); };
  r.nuclei.forEach(function (n, j) { put(r.nuclei.filter(function (_, i) { return i !== j; }), Math.hypot(r.w, n.A[0] < 1.5 ? 0.6 * n.A[0] : 0)); o.elements.forEach(function (el) { if (el !== n.el) put(r.nuclei.map(function (p, i) { return i === j ? { el: el, n: 1, A: [p.A[0]] } : p; })); }); if (n.n < o.maxEquiv) put(r.nuclei.map(function (p, i) { return i === j ? { el: p.el, n: p.n + 1, A: [p.A[0]] } : p; })); if (n.n > 1) put(r.nuclei.map(function (p, i) { return i === j ? { el: p.el, n: p.n - 1, A: [p.A[0]] } : p; })); });
  if (r.nuclei.length < o.maxNuclei) o.elements.forEach(function (el) { var hN = r.nuclei.filter(function (n) { return n.el === 'N'; }).length; var list = [], lo = 0.5 * r.w, st = Math.max(0.5 * r.w, 0.12); for (var a = lo; a < Math.min(S.lim.aMax, 9); a += st) { var t = clone(m); t.radicals[q].nuclei.push({ el: el, n: 1, A: [a] }); if (a < 1.5) t.radicals[q].w = Math.max(S.lim.wMin, 0.75 * r.w); list.push([S.evaluate(t).rss, t]); }
    var pk = list.filter(function (p, i) { return (!i || p[0] <= list[i - 1][0]) && (i === list.length - 1 || p[0] <= list[i + 1][0]); }).sort(function (a, b) { return a[0] - b[0]; }).slice(0, 2); pk.forEach(function (p) { out.push(p[1]); }); });
  if (o.tumbling && !r.kiv) { var mn = -1; r.nuclei.forEach(function (n, j) { if (n.el === 'N' && (mn < 0 || n.A[0] > r.nuclei[mn].A[0])) mn = j; }); if (mn >= 0) { var t1 = clone(m); t1.radicals[q].kiv = { q: mn, B: 0.01, C: 0.01 }; out.push(t1); } }
  if (r.kiv) { var t2 = clone(m); delete t2.radicals[q].kiv; out.push(t2); }
  return out.map(function (t) { var f = S.refine(t, 8, 1e-3); return { m: f.m, rss: f.rss }; });
};
/* twins (same couplings and g) and radicals that are nearly absent do not count as a better model */
Series.prototype.near = function (R) { var g = R.map(function (r) { return r.g[0]; }); return !this.opt.nitroxide || Math.max.apply(0, g) - Math.min.apply(0, g) < 0.003; };
Series.prototype.sane = function (f) {
  var S = this, R = f.m.radicals; if (!S.near(R)) return false; for (var i = 0; i < R.length; i++) { var mx = 0; if (!S.legal(R[i])) return false; f.ev.c.forEach(function (c, t) { var tot = c.reduce(function (a, b) { return a + b; }, 0) || 1; mx = Math.max(mx, c[i] / tot); }); if (mx < 0.03) return false; if (R[i].w > 0.8 * S.lim.wMax) return false; if (R[i].nuclei.some(function (n) { return n.A[0] < 0.85 * R[i].w; })) return false;
    for (var j = 0; j < i; j++) { var big = function (r) { return r.nuclei.filter(function (n) { return n.A[0] > 2 * Math.max(R[i].w, R[j].w); }).map(function (n) { return n.A[0]; }).sort(function (a, b) { return a - b; }); }, a = big(R[i]), b = big(R[j]), w = Math.max(R[i].w, R[j].w); if (a.length !== b.length) continue; if (Math.abs(S.P.B0(R[i].g[0]) - S.P.B0(R[j].g[0])) < 0.35 * w && a.every(function (v, k) { return Math.abs(v - b[k]) < 0.35 * w; })) return false; } } return true;
};
/* model without the splittings that are hidden inside the line, null if there are none */
Series.prototype.prune = function (m) { var any = false, t = clone(m); t.radicals.forEach(function (r) { if (r.nuclei.length < 2) return; var kq = r.kiv && r.nuclei[r.kiv.q], keep = r.nuclei.filter(function (n) { return n.A[0] >= 0.85 * r.w; }); if (!keep.length || keep.length === r.nuclei.length) return; any = true; r.nuclei = keep; if (kq) { r.kiv.q = keep.indexOf(kq); if (r.kiv.q < 0) r.kiv = null; } }); return any ? t : null; };
/* the same radicals reached from another start */
Series.prototype.twin = function (a, b) { return a.m.radicals.every(function (r) { return b.m.radicals.some(function (q) { return r.nuclei.every(function (n) { return n.A[0] < 1.5 * r.w || q.nuclei.some(function (v) { return v.el === n.el && Math.abs(v.A[0] - n.A[0]) < 0.3 * r.w; }); }); }); }); };
/* field shifts and parameters in turn until both are stable */
Series.prototype.settle = function (f, n) { if (!this.opt.maxShift || this.raw.length < 2) return f; for (var i = 0; i < (n || 10); i++) { var mv = this.reshift(f); f = this.refine(f.m, 12, 1e-6); if (mv < 0.002) break; } return f; };
Series.prototype.chi = function (f) { return Math.sqrt(f.rss / this.T / this.n); };
/* a larger model must explain a visible share of what the smaller one leaves beyond the expected error (chi = 1) */
Series.prototype.better = function (a, b) { var x = Math.pow(this.chi(a), 2), y = Math.pow(this.chi(b), 2); return x > 1 && this.dBIC(a, b) > 10 && x - y > this.opt.gain * (x - 1) && x - y > 0.05; };
/* steps used by the search and by the improvement */
Series.prototype.tools = function (map) {
  var S = this, o = S.opt;
  var fits = 0, full = function (m) { fits++; var f = S.refine(m, 30, 1e-6); for (var i = 0; i < 3; i++) { var p = S.prune(f.m); if (!p) break; f = S.refine(p, 30, 1e-6); } return f; };
  var uniq = function (L) { L.sort(function (a, b) { return a.rss - b.rss; }); return L.filter(function (a, i) { return !L.slice(0, i).some(function (b) { return label(a.m) === label(b.m) && Math.abs(a.rss - b.rss) < 1e-3 * a.rss; }); }); };
  var add = async function (base, seeds) { var L = [], seen = {}; seeds.forEach(function (r) { if (base && base.m.radicals.some(function (p) { return name(p) === name(r) && Math.abs(S.P.B0(p.g[0]) - S.P.B0(r.g[0])) < 0.2 * p.w && p.nuclei.every(function (n) { return r.nuclei.some(function (q) { return q.el === n.el && Math.abs(q.A[0] - n.A[0]) < 0.2 * p.w; }); }); })) return; var key = name(r) + r.nuclei.map(function (n) { return n.A[0].toFixed(1); }) + S.P.B0(r.g[0]).toFixed(1); if (seen[key]) return; seen[key] = 1; L.push({ radicals: (base ? clone(base.m).radicals : []).concat([clone(r)]) }); });
    L = L.filter(function (m) { return S.near(m.radicals); }).map(function (m) { return { m: m, rss: S.evaluate(m).rss }; }).sort(function (a, b) { return a.rss - b.rss; }).slice(0, 24); return uniq(await map(L.map(function (q) { return { k: 'fit', m: q.m, it: 10 }; }))); };
  var polish = async function (f, rounds) {           // change the nuclei of single radicals as long as the evidence grows
    for (var n = 0; n < rounds; n++) { var L = uniq([].concat.apply([], await map(f.m.radicals.map(function (_, q) { return { k: 'grow', m: f.m, q: q }; })))), win = null; for (var i = 0; i < Math.min(8, L.length); i++) { var c = full(L[i].m); if (S.sane(c) && S.dBIC(f, c) > 10 && (!win || S.dBIC(win, c) > 0)) win = c; }
      if (!win) { var less = L.filter(function (a) { return count(a.m) < f.k; })[0]; if (less) { var d = full(less.m); if (S.dBIC(f, d) > 0) win = d; } } if (!win) break; f = win; } return f; };
  return { full: full, uniq: uniq, add: add, polish: polish, fits: function () { return fits; } };
};
/* ---------- search: the smallest set of radicals for the whole series ----------
   map(tasks) runs work units, in parallel if possible, and returns a promise of their results */
Series.prototype.search = async function (map, say) {
  var S = this, o = S.opt; say = say || function () { }; map = map || async function (L) { return L.map(function (k) { return S.run(k); }); };
  var best = [], pool = [], cur = null, alts = [], G = S.tools(map), full = G.full, uniq = G.uniq, add = G.add, polish = G.polish;
  var spread = [0, 0.15, 0.35, 0.6, 1].map(function (q) { return Math.round(q * (S.T - 1)); }).filter(function (v, i, a) { return a.indexOf(v) === i; }), firm = spread.filter(function (t) { return Math.sqrt(S.yy[t] / S.n) * S.sig[t] > 3 * S.noise[S.group[t][0]] / Math.sqrt(S.group[t].length * S.q) * 0.3; });
  S.w0 = Math.max(S.lim.wMin, median(firm.map(function (t) { return E.estimateWidth(S.bx, S.Y[t]).min; })) * 0.9);
  say(0.02, 'single spectra'); var seeds = [].concat.apply([], await map((firm.length ? firm : [S.T - 1]).map(function (t) { return { k: 'seed', y: S.Y[t], w: S.w0, top: 16 }; }))); pool = pool.concat(seeds);
  for (var K = 1; K <= o.maxRadicals; K++) {
    say(0.1 + 0.85 * (K - 1) / o.maxRadicals, K + (K > 1 ? ' radicals' : ' radical'));
    if (cur) { var ys = []; S.patterns(cur, 2).forEach(function (p) { ys.push(p.v, p.v.map(function (v) { return -v; })); }); var got = await map(ys.map(function (y) { return { k: 'seed', y: y, w: median(cur.m.radicals.map(function (r) { return r.w; })), top: 12 }; })); pool = [].concat.apply([], got).concat(pool).slice(0, 160); }
    var L = await add(cur, pool); if (K > 1 && K < 4) { for (var z = 0; z < alts.length; z++) L = L.slice(0, 5).concat((await add(alts[z], pool)).slice(0, 3)); L = uniq(L); }
    if (!L.length) break; var top = []; for (var i = 0; i < Math.min(K < 4 ? 7 : 5, L.length); i++) { var f = full(L[i].m); if (S.sane(f)) top.push(f); } if (!top.length) break; top.sort(function (a, b) { return a.rss - b.rss; });
    alts = top.slice(1).filter(function (f) { return !S.twin(f, top[0]); }).slice(0, 2); var keep = top.map(function (f) { return f.m; }).slice(0, 2), f1 = S.settle(top[0]); top = [f1].concat(keep.slice(1).map(full)).filter(function (f) { return S.sane(f); }); if (!top.length) break;
    var res = []; for (i = 0; i < Math.min(2, top.length); i++) res.push(await polish(top[i], 3)); res.sort(function (a, b) { return S.dBIC(a, b); }); var f0 = res.sort(function (a, b) { return -S.dBIC(b, a); })[0];
    if (K > 2) for (var q = 0; q < K; q++) {           // replace every radical once, to leave wrong combinations
      var rest = { radicals: clone(f0.m).radicals.filter(function (_, i) { return i !== q; }) }, fr = S.refine(rest, 15, 1e-4), A = await add(fr, pool); for (i = 0; i < Math.min(2, A.length); i++) { var g = full(A[i].m); if (S.sane(g) && S.dBIC(f0, g) > 10) { f0 = await polish(g, 2); q = -1; break; } } if (q < 0 && res.swaps > 2) break; if (q < 0) res.swaps = (res.swaps || 0) + 1; }
    f0 = S.settle(f0); f0 = full(f0.m);
    best = best.map(function (b) { return S.refine(b.m, 20, 1e-6); }); best.push(f0); cur = f0; if (o.onStep) o.onStep(f0, S); if (S.chi(f0) < 1) break; if (best.length > 2 && !S.better(best[best.length - 3], best[best.length - 2]) && !S.better(best[best.length - 3], f0)) break;
  }
  if (!best.length) { o.nitroxide = false; var any = full((await add(null, pool))[0].m); best = [any]; }
  var pick = best[0]; best.forEach(function (b) { if (b !== pick && S.better(pick, b)) pick = b; }); return S.report(pick, best, G.fits());
};
/* ---------- improvement of a model at the marked spectra (opt.focus) ----------
   tries: the same radicals refined again; other nuclei; one more radical taken from what is left in the marked spectra; one radical replaced */
Series.prototype.improve = async function (map, model, say) {
  var S = this, G = S.tools(map), out = [], put = function (how, f) { if (f) out.push({ how: how, model: f.m, rss: f.rss, k: f.k }); }, i; say = say || function () { }; map = map || async function (L) { return L.map(function (k) { return S.run(k); }); }; G = S.tools(map);
  say(0.03, 'refining'); var f = S.settle(S.refine(model, 40, 1e-6)); S.w0 = median(f.m.radicals.map(function (r) { return r.w; })); put('refined again', f);
  say(0.12, 'other nuclei'); var g = await G.polish(f, 2); if (label(g.m) !== label(f.m)) put('other nuclei', S.settle(g));
  say(0.35, 'one more radical'); var R = S.residual(f), ys = R.slice(S.bins); S.patterns(f, 2).forEach(function (p) { ys.push(p.v, p.v.map(function (v) { return -v; })); });
  var pool = [].concat.apply([], await map(ys.map(function (y) { return { k: 'seed', y: y, w: S.w0, top: 14 }; }))), L = await G.add(f, pool), top = null; for (i = 0; i < Math.min(5, L.length); i++) { var c = G.full(L[i].m); if (S.sane(c) && (!top || c.rss < top.rss)) top = c; } if (top) { top = await G.polish(S.settle(top), 1); put('one more radical', S.settle(top)); }
  if (f.m.radicals.length > 1) { say(0.7, 'one radical replaced'); var best = null; pool = pool.concat([].concat.apply([], await map(S.Y.slice(S.bins).map(function (y) { return { k: 'seed', y: y, w: S.w0, top: 14 }; }))));
    for (var q = 0; q < f.m.radicals.length; q++) { var fr = S.refine({ radicals: clone(f.m).radicals.filter(function (_, i) { return i !== q; }) }, 12, 1e-4), A = await G.add(fr, pool); for (i = 0; i < Math.min(2, A.length); i++) { var z = G.full(A[i].m); if (S.sane(z) && !S.twin(z, f) && (!best || z.rss < best.rss)) best = z; } } if (best && best.rss < f.rss) put('one radical replaced', S.settle(best)); }
  return out;
};
/* a model fitted to the series, with its misfit overall and at single spectra (share of the signal, beyond the noise, that is not explained, %) */
Series.prototype.judge = function (model, marks, n) { var S = this, f = S.settle(S.refine(model, n || 30, 1e-7), 8), am = S.amounts(f); return { radicals: f.m.radicals.length, label: label(f.m), chi: S.chi(f), r2: 1 - f.rss / S.tss, model: f.m, at: (marks || []).map(function (k) { return S.left(am, k); }) }; };
Series.prototype.left = function (am, k) { var y = this.reduce(k); var n2 = this.noise[k] * this.noise[k] / this.q, tot = dot(y, y) / y.length; return 100 * Math.sqrt(Math.max(0, am[k].rms * am[k].rms - n2) / Math.max(1e-30, tot - n2, 0.1 * tot)); };
/* ---------- result: parameters with errors, and the amounts in every single spectrum ---------- */
Series.prototype.amounts = function (f) { var S = this, K = f.ev.V.length; if (f.m.broad) S.group.forEach(function (g, t) { g.forEach(function (k) { S.b[k] = f.m.broad[t]; }); });
  return S.raw.map(function (_, k) { var y = S.reduce(k), u = S.four(y), yy = dot(y, y), s, w = f.m.radicals[0].w; for (var it = 0; it < 4; it++) { s = S.single(f.ev.V, u, yy, S.b[k], S.opt.broaden && f.m.broad); if (!s.db || !(s.hb > 400 * S.noise[k] * S.noise[k] / S.q / w / w)) break; var v = Math.max(0, S.b[k] + Math.max(-0.3 * w, Math.min(0.3 * w, s.db))); if (Math.abs(v - S.b[k]) < 1e-3) break; S.b[k] = v; }
    s = S.single(f.ev.V, u, yy, S.b[k]); var A = s.G.slice(), i; for (i = 0; i < K; i++) A[i * K + i] += 1e-9; var s2 = s.rss / S.n, L = chol(A, K), err = []; for (i = 0; i < K; i++) { var e = new Float64Array(K); e[i] = 1; err.push(L ? S.scale * Math.sqrt(cholUse(L, e, K)[i] * s2 * 3) / s.l[i] : NaN); } return { c: Array.from(s.x, function (v, i) { return S.scale * v / s.l[i]; }), err: err, rms: Math.sqrt(s2), r2: 1 - s.rss / yy, broad: S.b[k] }; }); };
/* measured spectrum k, the parts of the model and the field axis, for drawing */
Series.prototype.curves = function (f, am, k) { var S = this; return { x: Array.from(S.bx, function (v) { return v + S.d[k]; }), y: Array.from(S.reduce(k), function (v) { return v * S.scale; }), parts: f.ev.M.map(function (M, i) { return Array.from(S.field([M], [am[i]], S.b[k])); }) }; };
Series.prototype.report = function (f, list, fits) {
  var S = this, Q = f.ev.J(), n = Q.n, D = params(f.m), ne = S.neff(f), N = S.T * S.n, s2 = f.rss / N * N / ne, se = [], sc = [], i, a, b; for (i = 0; i < n; i++) sc.push(Math.sqrt(Q.H[i * n + i]) || 1); var A = Q.H.slice(); for (a = 0; a < n; a++) for (b = 0; b < n; b++) A[a * n + b] /= sc[a] * sc[b]; var L = null; for (var rd = 1e-9; !L && rd < 1e-2; rd *= 10) { var A1 = A.slice(); for (a = 0; a < n; a++) A1[a * n + a] += rd; L = chol(A1, n); } for (i = 0; i < n; i++) { var e = new Float64Array(n); e[i] = 1; se.push(L ? Math.sqrt(cholUse(L, e, n)[i] * s2) / sc[i] : NaN); }
  var am = S.amounts(f), rad = f.m.radicals.map(function (r, q) { var o = { name: name(r), g: r.g[0], w: r.w, lor: r.lor, nuclei: r.nuclei.map(function (n) { return { el: n.el, n: n.n, A: n.A[0] }; }), kiv: r.kiv ? { B: r.kiv.B, C: r.kiv.C } : null, amount: am.map(function (v) { return v.c[q]; }), amountErr: am.map(function (v) { return v.err[q]; }) }; D.forEach(function (d, i) { if (d.r !== q) return; if (d.k === 'A') o.nuclei[d.j].err = se[i]; else o[d.k + 'Err'] = se[i]; }); o.nuclei.sort(function (a, b) { return b.A - a.A; }); return o; });
  return { fit: f, model: f.m, label: label(f.m), radicals: rad, t: S.t, shift: Array.from(S.d), broad: am.map(function (v) { return v.broad; }), r2: am.map(function (v) { return v.r2; }), rms: am.map(function (v) { return v.rms; }), chi: Math.sqrt(f.rss / N), chiBins: f.ev.rt.map(function (v) { return Math.sqrt(v / S.n); }), r2all: 1 - f.rss / S.tss, list: (list || [f]).map(function (b) { return { radicals: b.m.radicals.length, label: label(b.m), chi: Math.sqrt(b.rss / N), r2: 1 - b.rss / S.tss, dBIC: S.dBIC(b, f), model: b.m, selected: b === f }; }), fits: fits };
};
return { Series: Series, nnls: nnls, shift: shift, label: label, name: name, clone: clone, version: '0.3.0' };
});
