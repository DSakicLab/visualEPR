/* eprfit.js - automatic fitting engine for visualEPR
 *
 * - Fourier-domain simulation of field-swept CW-EPR spectra (exact line positions, no stick rounding)
 * - isotropic, axial and rhombic g and A tensors (powder average), m_I-dependent line widths
 *   (Kivelson: width = A + B*m + C*m^2) for anisotropy that is only partly averaged in solution
 * - analytical derivatives for every non-linear parameter, variable projection for the linear ones
 *   (radical amounts, Lorentzian/Gaussian share, baseline), Levenberg-Marquardt refinement
 * - automatic search for the model with the fewest radicals and magnetic nuclei the data support
 *
 * Works in a browser page, in a Web Worker and in Node.js. No dependencies.
 * Line-shape conventions (peak-to-peak width, % Lorentzian, area = relative amount) are those of
 * EPRsimulator.org / visualEPR, so parameters can be moved between manual and automatic mode.
 */
(function (root, factory) {
  if (typeof module === 'object' && module.exports) module.exports = factory();
  else { root.EPRfit = factory(); root.EPRfit._factory = factory; }   // _factory lets the page start a worker without a server
})(typeof self !== 'undefined' ? self : this, function () {
'use strict';

var H = 6.626069e-34, MU = 9.274010e-28;          // same constants as visualEPR (field in gauss)
var S32 = Math.sqrt(3) / 2;

/* Elements: list of [spin, relative coupling, abundance]; the coupling refers to the first isotope. */
var ELEMENTS = {
  H:  [[0.5, 1, 1]],
  N:  [[1, 1, 1]],
  F:  [[0.5, 1, 1]],
  P:  [[0.5, 1, 1]],
  D:  [[1, 1, 1]],
  Mn: [[2.5, 1, 1]],
  V:  [[3.5, 1, 1]],
  Cl: [[1.5, 1, 0.7576], [1.5, 0.8324, 0.2424]],
  Br: [[1.5, 1, 0.5069], [1.5, 1.0778, 0.4931]],
  Cu: [[1.5, 1, 0.6915], [1.5, 1.0713, 0.3085]],
  C:  [[0, 0, 0.9893], [0.5, 1, 0.0107]]          // carbon at natural abundance (13C satellites)
};
function isotopes(nuc) { return nuc.el && ELEMENTS[nuc.el] ? ELEMENTS[nuc.el] : [[nuc.I, 1, 1]]; }

/* ---------- FFT (radix 2, in place) ---------- */
var fftCache = {};
function FFT(n) {
  if (fftCache[n]) return fftCache[n];
  var cos = new Float64Array(n / 2), sin = new Float64Array(n / 2), rev = new Uint32Array(n), bits = Math.log2(n) | 0;
  for (var i = 0; i < n / 2; i++) { cos[i] = Math.cos(2 * Math.PI * i / n); sin[i] = Math.sin(2 * Math.PI * i / n); }
  for (i = 0; i < n; i++) { var r = 0; for (var b = 0; b < bits; b++) if (i & (1 << b)) r |= 1 << (bits - 1 - b); rev[i] = r; }
  // twiddle factors of every stage stored one after the other (contiguous access)
  var tc = [], ts = []; for (var len0 = 4; len0 <= n; len0 <<= 1) { var h0 = len0 >> 1, s0 = n / len0, C0 = new Float64Array(h0), D0 = new Float64Array(h0); for (i = 0; i < h0; i++) { C0[i] = cos[i * s0]; D0[i] = sin[i * s0]; } tc.push(C0); ts.push(D0); }
  function run(re, im, sign) {
    var i, a, c, t, xr, xi;
    for (i = 0; i < n; i++) { var j = rev[i]; if (j > i) { t = re[i]; re[i] = re[j]; re[j] = t; t = im[i]; im[i] = im[j]; im[j] = t; } }
    for (a = 0; a < n; a += 2) { c = a + 1; xr = re[c]; xi = im[c]; re[c] = re[a] - xr; im[c] = im[a] - xi; re[a] += xr; im[a] += xi; }
    for (var len = 4, s = 0; len <= n; len <<= 1, s++) {
      var h = len >> 1, wc = tc[s], ws = ts[s];
      for (i = 0; i < n; i += len) for (var k = 0; k < h; k++) {
        a = i + k; c = a + h; var wr = wc[k], wi = sign * ws[k], rc = re[c], ic = im[c], ra = re[a], ia = im[a];
        xr = rc * wr - ic * wi; xi = rc * wi + ic * wr;
        re[c] = ra - xr; im[c] = ia - xi; re[a] = ra + xr; im[a] = ia + xi;
      }
    }
  }
  return (fftCache[n] = { n: n, forward: function (r, i) { run(r, i, -1); }, inverse: function (r, i) { run(r, i, 1); } });
}
function besselJ1(x) {                              // Abramowitz & Stegun 9.4.4 / 9.4.6
  var ax = Math.abs(x), t, f, th;
  if (ax < 3) { t = x * x / 9; return x * (0.5 + t * (-0.56249985 + t * (0.21093573 + t * (-0.03954289 + t * (0.00443319 + t * (-0.00031761 + t * 0.00001109)))))); }
  t = 3 / ax;
  f = 0.79788456 + t * (0.00000156 + t * (0.01659667 + t * (0.00017105 + t * (-0.00249511 + t * (0.00113653 - t * 0.00020033)))));
  th = ax - 2.35619449 + t * (0.12499612 + t * (0.0000565 + t * (-0.00637879 + t * (0.00074348 + t * (0.00079824 - t * 0.00029166)))));
  return (x < 0 ? -1 : 1) * f * Math.cos(th) / Math.sqrt(ax);
}

/* ---------- spin multiplets ---------- */
var multCache = {};
/* lines of n equivalent spins I: {m, jj = J(J+1), p}; first-order lists merge all J for the same m */
function multiplet(I, n, secondOrder) {
  var key = I + '|' + n + '|' + (secondOrder ? 1 : 0);
  if (multCache[key]) return multCache[key];
  var d = 2 * I + 1, c = [1], i, k;
  for (i = 0; i < n; i++) { var c2 = new Array(c.length + d - 1).fill(0); for (k = 0; k < c.length; k++) for (var q = 0; q < d; q++) c2[k + q] += c[k]; c = c2; }
  var tot = Math.pow(d, n), F = n * I, out = [];
  if (!secondOrder) for (k = 0; k < c.length; k++) out.push({ m: F - k, jj: 0, p: c[k] / tot });
  else for (var J = F, z = 0; J >= -1e-9; J--, z++) {
    var mult = c[z] - (z ? c[z - 1] : 0);
    if (mult > 0) for (var m = J; m >= -J - 1e-9; m--) out.push({ m: m, jj: J * (J + 1), p: mult / tot });
  }
  return (multCache[key] = out);
}
/* full line list of a nuclear group including isotopes: {m, jj, p, r} with position = r*a*m */
function groupLines(nuc, secondOrder) {
  var iso = isotopes(nuc), key = 'G' + (nuc.el || nuc.I) + '|' + nuc.n + '|' + (secondOrder ? 1 : 0);
  if (multCache[key]) return multCache[key];
  var out = [];
  if (iso.length === 1) multiplet(iso[0][0], nuc.n, secondOrder).forEach(function (l) { out.push({ m: l.m, jj: l.jj, p: l.p, r: 1, w: 1 }); });
  else {                                           // binomial distribution of two isotopes over n sites (first order for mixed pairs)
    for (var k = 0; k <= nuc.n; k++) {
      var pk = binom(nuc.n, k) * Math.pow(iso[1][2], k) * Math.pow(iso[0][2], nuc.n - k);
      if (pk < 1e-5) continue;
      var A = nuc.n - k ? multiplet(iso[0][0], nuc.n - k, secondOrder && !k) : [{ m: 0, jj: 0, p: 1 }];
      var B = k ? multiplet(iso[1][0], k, secondOrder && k === nuc.n) : [{ m: 0, jj: 0, p: 1 }];
      A.forEach(function (x) { B.forEach(function (y) {
        var e = x.m * iso[0][1] + y.m * iso[1][1];
        out.push({ m: e, jj: x.jj * iso[0][1] * iso[0][1] + y.jj * iso[1][1] * iso[1][1], p: pk * x.p * y.p, r: 1 });
      }); });
    }
  }
  return (multCache[key] = out);
}
function binom(n, k) { var r = 1; for (var i = 1; i <= k; i++) r = r * (n - k + i) / i; return r; }

/* ---------- small dense linear algebra ---------- */
function cholSolve(A, b, n) {                       // A: flat n*n, destroyed; returns null when not positive definite
  var L = A, i, j, k, s;
  for (j = 0; j < n; j++) {
    s = L[j * n + j]; for (k = 0; k < j; k++) s -= L[j * n + k] * L[j * n + k];
    if (!(s > 1e-300)) return null;
    var d = L[j * n + j] = Math.sqrt(s);
    for (i = j + 1; i < n; i++) { s = L[i * n + j]; for (k = 0; k < j; k++) s -= L[i * n + k] * L[j * n + k]; L[i * n + j] = s / d; }
  }
  var x = new Float64Array(n);
  for (i = 0; i < n; i++) { s = b[i]; for (k = 0; k < i; k++) s -= L[i * n + k] * x[k]; x[i] = s / L[i * n + i]; }
  for (i = n - 1; i >= 0; i--) { s = x[i]; for (k = i + 1; k < n; k++) s -= L[k * n + i] * x[k]; x[i] = s / L[i * n + i]; }
  return x;
}
function dot(a, b, n) { var s = 0; for (var i = 0; i < n; i++) s += a[i] * b[i]; return s; }

/* least squares with the first nPos coefficients >= 0 (block pivoting, tiny problems) */
function linSolve(cols, y, N, nPos) {
  var K = cols.length, G = new Float64Array(K * K), g = new Float64Array(K), sc = new Float64Array(K), i, j, active = [];
  for (i = 0; i < K; i++) { sc[i] = Math.sqrt(dot(cols[i], cols[i], N)) || 1; }
  for (i = 0; i < K; i++) { g[i] = dot(cols[i], y, N) / sc[i]; for (j = 0; j <= i; j++) G[i * K + j] = G[j * K + i] = dot(cols[i], cols[j], N) / sc[i] / sc[j]; }
  function sub(set) {
    var n = set.length, A = new Float64Array(n * n), b = new Float64Array(n);
    for (var a = 0; a < n; a++) { b[a] = g[set[a]]; for (var c = 0; c < n; c++) A[a * n + c] = G[set[a] * K + set[c]] + (a === c ? 1e-11 : 0); }
    return cholSolve(A, b, n);
  }
  for (i = nPos; i < K; i++) active.push(i);        // baseline terms always in
  var x = new Float64Array(K), inSet = new Uint8Array(K); active.forEach(function (q) { inSet[q] = 1; });
  function assign(set, s) { x.fill(0); if (s) set.forEach(function (q, a) { x[q] = s[a]; }); }
  if (active.length) assign(active, sub(active));
  for (var it = 0; it < 4 * K; it++) {              // Lawson-Hanson
    var best = -1, bw = 1e-10 * Math.sqrt(dot(g, g, K));
    for (i = 0; i < nPos; i++) if (!inSet[i]) { var w = g[i]; for (j = 0; j < K; j++) w -= G[i * K + j] * x[j]; if (w > bw) { bw = w; best = i; } }
    if (best < 0) break;
    inSet[best] = 1; active.push(best);
    for (;;) {
      var s = sub(active); if (!s) { inSet[best] = 0; active.pop(); s = sub(active); assign(active, s); it = 1e9; break; }
      var al = 1, q; active.forEach(function (c, a) { if (c < nPos && s[a] <= 0) { var r = x[c] / (x[c] - s[a]); if (r < al) al = r; } });
      if (al === 1 && !active.some(function (c, a) { return c < nPos && s[a] <= 0; })) { assign(active, s); break; }
      active.forEach(function (c, a) { x[c] += al * (s[a] - x[c]); });
      active = active.filter(function (c) { if (c < nPos && x[c] <= 1e-12) { x[c] = 0; inSet[c] = 0; return false; } return true; });
      if (!active.length) break;
    }
  }
  for (i = 0; i < K; i++) x[i] /= sc[i];
  return { c: x, used: active.slice(), G: G, sc: sc };
}

/* ---------- problem: one spectrum on a uniform grid ---------- */
function Problem(x, y, freqHz, opt) {
  opt = opt || {};
  this.N = x.length; this.x0 = x[0]; this.dx = (x[x.length - 1] - x[0]) / (x.length - 1);
  this.y = Float64Array.from(y); this.x = Float64Array.from(x);
  this.freq = freqHz; this.mod = opt.modG || 0; this.baseOrder = opt.baseline === undefined ? 1 : opt.baseline;
  this.secondOrder = opt.secondOrder !== false;
  var M = 1; while (M < 2 * this.N) M <<= 1;
  this.M = M; this.K = M / 2 + 1; this.fft = FFT(M); this.dw = 2 * Math.PI / (M * this.dx);
  var K = this.K; this.w = new Float64Array(K); this.gen = new Float64Array(K);
  for (var k = 0; k < K; k++) { var w = this.w[k] = k * this.dw, u = w * this.mod / 2; this.gen[k] = w * (u > 1e-6 ? 2 * besselJ1(u) / u : 1) / (M * this.dx); }
  this.gen[K - 1] = 0;
  this.base = [];
  for (var o = 0; o <= this.baseOrder; o++) { var c = new Float64Array(this.N); for (var i = 0; i < this.N; i++) c[i] = Math.pow(2 * i / (this.N - 1) - 1, o); this.base.push(c); }
  var m = 0; for (i = 0; i < this.N; i++) m += this.y[i]; m /= this.N;
  this.tss = 0; for (i = 0; i < this.N; i++) this.tss += (this.y[i] - m) * (this.y[i] - m);
  this.nfev = 0;
}
Problem.prototype.B0 = function (g) { return H * this.freq / (g * MU); };
Problem.prototype.gOf = function (B) { return H * this.freq / (B * MU); };
/* specs: list of {re, im}; returns real signals (derivative spectra). Two signals share one FFT. */
Problem.prototype.toField = function (specs) {
  var M = this.M, K = this.K, N = this.N, out = [], re = new Float64Array(M), im = new Float64Array(M), gen = this.gen, cp = Math.cos(this.phase || 0), sp = Math.sin(this.phase || 0), u;
  for (var s = 0; s < specs.length; s += 2) {
    var A = specs[s], B = specs[s + 1];
    re.fill(0); im.fill(0);
    for (var k = 0; k < K; k++) {                    // multiply by i*w (field derivative) and lock-in response
      var ar = -A.im[k] * gen[k], ai = A.re[k] * gen[k], br = 0, bi = 0;
      if (B) { br = -B.im[k] * gen[k]; bi = B.re[k] * gen[k]; }
      if (sp && k) { u = ar * cp - ai * sp; ai = ar * sp + ai * cp; ar = u; u = br * cp - bi * sp; bi = br * sp + bi * cp; br = u; }   // admixture of dispersion: every Fourier component turns by the same phase
      re[k] += ar - bi; im[k] += ai + br;
      if (k > 0 && k < K - 1) { re[M - k] += ar + bi; im[M - k] += -ai + br; }
    }
    this.fft.inverse(re, im);
    out.push(re.slice(0, N)); if (B) out.push(im.slice(0, N));
  }
  return out;
};

/* ---------- model handling ----------
 * model = { radicals: [ { g:[..1,2 or 3], w, nuclei:[{el|I, n, A:[..1,2 or 3]}], kiv:{q,B,C}|null } ] }
 * A in gauss, |A| only. Component order: iso [x]; axial [perp, par]; rhombic [x,y,z].
 */
function clone(m) { return JSON.parse(JSON.stringify(m)); }
function isPowder(r) { return r.g.length > 1 || r.nuclei.some(function (n) { return n.A.length > 1; }); }
function descriptors(model) {
  var d = [];
  model.radicals.forEach(function (r, i) {
    r.g.forEach(function (_, c) { d.push({ r: i, k: 'g', c: c }); });
    d.push({ r: i, k: 'w' });
    r.nuclei.forEach(function (n, j) { n.A.forEach(function (_, c) { d.push({ r: i, k: 'A', j: j, c: c }); }); });
    if (r.kiv) { d.push({ r: i, k: 'B' }); d.push({ r: i, k: 'C' }); }
  });
  if (model.phase !== undefined) d.push({ r: -1, k: 'phase' });
  return d;
}
function getP(model, d) { if (d.r < 0) return model.phase; var r = model.radicals[d.r]; return d.k === 'g' ? r.g[d.c] : d.k === 'w' ? r.w : d.k === 'A' ? r.nuclei[d.j].A[d.c] : r.kiv[d.k]; }
function setP(model, d, v) { if (d.r < 0) { model.phase = v; return; } var r = model.radicals[d.r]; if (d.k === 'g') r.g[d.c] = v; else if (d.k === 'w') r.w = v; else if (d.k === 'A') r.nuclei[d.j].A[d.c] = v; else r.kiv[d.k] = v; }

/* factor of one isotropic nuclear group and its derivative d/da, in Fourier space */
Problem.prototype.groupFactor = function (nuc, B0) {
  var K = this.K, re = new Float64Array(K), im = new Float64Array(K), dr = new Float64Array(K), di = new Float64Array(K);
  var a = nuc.A[0], so = this.secondOrder && a > 3, L = groupLines(nuc, so), dw = this.dw;
  for (var l = 0; l < L.length; l++) {
    var q = L[l], m = q.m, sh = so ? (q.jj - m * m) / (2 * B0) : 0, pos = -a * m - a * a * sh, dp = -m - 2 * a * sh;
    var cr = Math.cos(dw * pos), ci = -Math.sin(dw * pos), zr = q.p, zi = 0, w = 0;
    for (var k = 0; k < K; k++) {
      re[k] += zr; im[k] += zi; dr[k] += zi * w * dp; di[k] -= zr * w * dp;   // d/da exp(-iw pos) = -i w pos' exp(..)
      var t = zr * cr - zi * ci; zi = zr * ci + zi * cr; zr = t; w += dw;
    }
  }
  return { re: re, im: im, dr: dr, di: di };
};
function cmul(a, b, K) { var re = new Float64Array(K), im = new Float64Array(K); for (var k = 0; k < K; k++) { re[k] = a.re[k] * b.re[k] - a.im[k] * b.im[k]; im[k] = a.re[k] * b.im[k] + a.im[k] * b.re[k]; } return { re: re, im: im }; }

/* spectra (Lorentzian and Gaussian, unit area) of one radical; deriv(cL,cG) gives combined derivative spectra */
Problem.prototype.radical = function (r) { return isPowder(r) ? this.powder(r) : this.solution(r); };
Problem.prototype.solution = function (r) {
  var P = this, K = P.K, w = P.w, B0 = P.B0(r.g[0]), k, kiv = r.kiv, q = kiv ? kiv.q : -1;
  var ph = { re: new Float64Array(K), im: new Float64Array(K) }, s = B0 - P.x0, cr = Math.cos(P.dw * s), ci = -Math.sin(P.dw * s), zr = 1, zi = 0;
  for (k = 0; k < K; k++) { ph.re[k] = zr; ph.im[k] = zi; var t = zr * cr - zi * ci; zi = zr * ci + zi * cr; zr = t; }
  var F = r.nuclei.map(function (n, j) { return j === q ? null : P.groupFactor(n, B0); });
  var rest = ph; F.forEach(function (f) { if (f) rest = cmul(rest, f, K); });
  var L = {}, G = {}, sh = null;
  if (!kiv) {
    var eL = new Float64Array(K), eG = new Float64Array(K);
    for (k = 0; k < K; k++) { eL[k] = Math.exp(-S32 * r.w * w[k]); eG[k] = Math.exp(-r.w * r.w * w[k] * w[k] / 8); }
    L = scale(rest, eL, K); G = scale(rest, eG, K);
  } else {                                          // line widths depend on m of nucleus q
    var nq = r.nuclei[q], a = nq.A[0], so = P.secondOrder && a > 3; sh = [];
    var mk = function () { return { re: new Float64Array(K), im: new Float64Array(K) }; };
    // sL,sG: signals; index 0 plain, 1: d/dw, 2: d/dB, 3: d/dC, 4: d/da
    sh = { L: [mk(), mk(), mk(), mk(), mk()], G: [mk(), mk(), mk(), mk(), mk()] };
    groupLines(nq, so).forEach(function (l) {
      var m = l.m, c2 = so ? (l.jj - m * m) / (2 * B0) : 0, pos = -a * m - a * a * c2, dp = -m - 2 * a * c2, wm0 = r.w + kiv.B * m + kiv.C * m * m, wm = Math.max(wm0, 0.1 * r.w);
      var cr = Math.cos(P.dw * pos), ci = -Math.sin(P.dw * pos), zr = l.p, zi = 0;
      for (var k = 0; k < K; k++) {
        var wk = w[k], e1 = Math.exp(-S32 * wm * wk), e2 = Math.exp(-wm * wm * wk * wk / 8), d1 = -S32 * wk, d2 = -wm * wk * wk / 4;
        for (var z = 0; z < 2; z++) {
          var S = z ? sh.G : sh.L, e = z ? e2 : e1, d = z ? d2 : d1, rr = zr * e, ii = zi * e;
          S[0].re[k] += rr; S[0].im[k] += ii; S[1].re[k] += rr * d; S[1].im[k] += ii * d;
          S[2].re[k] += rr * d * m; S[2].im[k] += ii * d * m; S[3].re[k] += rr * d * m * m; S[3].im[k] += ii * d * m * m;
          S[4].re[k] += ii * wk * dp; S[4].im[k] -= rr * wk * dp;
        }
        var t = zr * cr - zi * ci; zi = zr * ci + zi * cr; zr = t;
      }
    });
    L = cmul(rest, sh.L[0], K); G = cmul(rest, sh.G[0], K);
  }
  return { L: L, G: G, deriv: function (cL, cG) {
    var out = [], k, tot = lin(L, cL, G, cG, K), d = { re: new Float64Array(K), im: new Float64Array(K) };
    var dBdg = -B0 / r.g[0];                        // d/dg: shift by dB0/dg -> factor -i w dB0/dg
    for (k = 0; k < K; k++) { d.re[k] = tot.im[k] * w[k] * dBdg; d.im[k] = -tot.re[k] * w[k] * dBdg; }
    out.push(d);
    if (!kiv) {
      d = { re: new Float64Array(K), im: new Float64Array(K) };
      for (k = 0; k < K; k++) { var x = -S32 * w[k] * cL, y = -r.w * w[k] * w[k] / 4 * cG; d.re[k] = L.re[k] * x + G.re[k] * y; d.im[k] = L.im[k] * x + G.im[k] * y; }
      out.push(d);
    } else out.push(cmul(rest, lin(sh.L[1], cL, sh.G[1], cG, K), K));
    r.nuclei.forEach(function (n, j) {
      if (j === q) { out.push(cmul(rest, lin(sh.L[4], cL, sh.G[4], cG, K), K)); return; }
      var o = ph; F.forEach(function (f, i) { if (f) o = cmul(o, i === j ? { re: f.dr, im: f.di } : f, K); });
      if (kiv) out.push(cmul(o, lin(sh.L[0], cL, sh.G[0], cG, K), K));
      else { var e = new Float64Array(K); for (var k = 0; k < K; k++) e[k] = cL * eL[k] + cG * eG[k]; out.push(scale(o, e, K)); }
    });
    if (kiv) { out.push(cmul(rest, lin(sh.L[2], cL, sh.G[2], cG, K), K)); out.push(cmul(rest, lin(sh.L[3], cL, sh.G[3], cG, K), K)); }
    return out;
  } };
};
function scale(a, e, K) { var re = new Float64Array(K), im = new Float64Array(K); for (var k = 0; k < K; k++) { re[k] = a.re[k] * e[k]; im[k] = a.im[k] * e[k]; } return { re: re, im: im }; }
function lin(a, x, b, y, K) { var re = new Float64Array(K), im = new Float64Array(K); for (var k = 0; k < K; k++) { re[k] = a.re[k] * x + b.re[k] * y; im[k] = a.im[k] * x + b.im[k] * y; } return { re: re, im: im }; }
function xyz(v) { return v.length === 1 ? [v[0], v[0], v[0]] : v.length === 2 ? [v[0], v[0], v[1]] : v; }
function fold(d, n) { return n === 1 ? [d[0] + d[1] + d[2]] : n === 2 ? [d[0] + d[1], d[2]] : d; }

/* powder average: resonance fields of all orientations go to a fine histogram, its FT carries the anisotropy.
 * Parameter derivatives use histograms weighted with dB/dp (exact in the first-order treatment). */
Problem.prototype.powder = function (r) {
  var P = this, K = P.K, w = P.w, ov = 2, MF = P.M * ov, dxf = P.dx / ov, g = xyz(r.g), i, k, j;
  var an = [], iso = [];
  r.nuclei.forEach(function (n, j) { (n.A.length > 1 ? an : iso).push(j); });
  var rhomb = r.g.length === 3 || an.some(function (j) { return r.nuclei[j].A.length === 3; });
  var Bv = g.map(function (x) { return P.B0(x); }), span = Math.max.apply(0, Bv) - Math.min.apply(0, Bv);
  an.forEach(function (j) { var A = xyz(r.nuclei[j].A), L = groupLines(r.nuclei[j], false); span += (Math.max.apply(0, A) - Math.min.apply(0, A)) * Math.abs(L[0].m); });
  var cs = P.coarse || 1, nt = Math.max(32, Math.min(1200, Math.ceil((rhomb ? 8 : 24) * span / r.w / cs))), np = rhomb ? Math.max(12, Math.min(160, Math.ceil(4 * span / r.w / cs))) : 1;
  // combined line list of the anisotropic nuclei
  var lines = [{ p: 1, m: [] }];
  an.forEach(function (j) { var L = groupLines(r.nuclei[j], false), nl = []; lines.forEach(function (a) { L.forEach(function (b) { nl.push({ p: a.p * b.p, m: a.m.concat(b.m) }); }); }); lines = nl; });
  var nH = 1 + r.g.length + an.reduce(function (s, j) { return s + r.nuclei[j].A.length; }, 0), hist = [];
  for (i = 0; i < nH; i++) hist.push(new Float64Array(MF));
  var A = an.map(function (j) { return xyz(r.nuclei[j].A); }), g4 = g.map(function (x) { return x * x * x * x; }), wsum = 0;
  var gav2 = (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]) / 3, x0 = P.x0;
  // flat work arrays: nothing is allocated inside the orientation loop
  var na = an.length, nL = lines.length, nG = r.g.length, g0 = g[0], g1 = g[1], gz = g[2], h0 = hist[0], hg = hist[1], hg1 = hist[2], hg2 = hist[3];
  var Af = new Float64Array(3 * na), lp = new Float64Array(nL), lm = new Float64Array(nL * na), nA = [], hA = [], ae = new Float64Array(na), da = new Float64Array(3 * na), dag = new Float64Array(3 * na), dgi = new Float64Array(3), dB = new Float64Array(3), h = 1 + nG;
  for (j = 0; j < na; j++) { for (i = 0; i < 3; i++) Af[3 * j + i] = A[j][i]; nA.push(r.nuclei[an[j]].A.length); hA.push(h); h += nA[j]; }
  for (i = 0; i < nL; i++) { lp[i] = lines[i].p; for (j = 0; j < na; j++) lm[i * na + j] = lines[i].m[j]; }
  for (var it = 0; it < nt; it++) {
    var th = (it + 0.5) * Math.PI / 2 / nt, ct = Math.cos(th), st = Math.sin(th);
    for (var ip = 0; ip < np; ip++) {
      var ph = rhomb ? (ip + 0.5) * Math.PI / 2 / np : Math.PI / 4, cp = Math.cos(ph), sp = Math.sin(ph);
      var l0 = st * st * cp * cp, l1 = st * st * sp * sp, lz = ct * ct;
      var g2 = g0 * g0 * l0 + g1 * g1 * l1 + gz * gz * lz, ge = Math.sqrt(g2), B = H * P.freq / (ge * MU);
      // orientation weight: solid angle x averaged transition probability x 1/g (field sweep)
      var tr = (g0 * g0 * g1 * g1 * (l0 + l1) + g1 * g1 * gz * gz * (l1 + lz) + gz * gz * g0 * g0 * (lz + l0)) / g2 / (2 * gav2);
      var wt = st * tr * Math.sqrt(gav2) / ge; wsum += wt;
      dgi[0] = g0 * l0 / ge; dgi[1] = g1 * l1 / ge; dgi[2] = gz * lz / ge;
      for (j = 0; j < na; j++) {
        var j3 = 3 * j, a2 = 0; a2 += g4[0] * Af[j3] * Af[j3] * l0; a2 += g4[1] * Af[j3 + 1] * Af[j3 + 1] * l1; a2 += g4[2] * Af[j3 + 2] * Af[j3 + 2] * lz;
        var ag = Math.sqrt(a2) / g2; ae[j] = ag;
        for (i = 0; i < 3; i++) { var li = i === 0 ? l0 : i === 1 ? l1 : lz, Ai = Af[j3 + i], gi = g[i]; if (ag > 1e-9) { da[j3 + i] = g4[i] * Ai * li / (g2 * g2 * ag); dag[j3 + i] = 2 * gi * gi * gi * Ai * Ai * li / (g2 * g2 * ag) - 2 * ag / ge * dgi[i]; } else { da[j3 + i] = 0; dag[j3 + i] = 0; } }
      }
      for (var l = 0; l < nL; l++) {
        var lo = l * na, pos = B; for (j = 0; j < na; j++) pos -= ae[j] * lm[lo + j];
        var u = (pos - x0) / dxf, iu = Math.floor(u), fr = u - iu; if (iu < 0 || iu >= MF) iu = ((iu % MF) + MF) % MF; var iv = iu + 1 === MF ? 0 : iu + 1, W = wt * lp[l], W0 = 1 - fr, v;
        h0[iu] += W * W0; h0[iv] += W * fr;
        for (i = 0; i < 3; i++) { v = -B / ge * dgi[i]; for (j = 0; j < na; j++) v -= dag[3 * j + i] * lm[lo + j]; dB[i] = v; }
        if (nG === 1) { v = W * (dB[0] + dB[1] + dB[2]); hg[iu] += v * W0; hg[iv] += v * fr; }
        else if (nG === 2) { v = W * (dB[0] + dB[1]); hg[iu] += v * W0; hg[iv] += v * fr; v = W * dB[2]; hg1[iu] += v * W0; hg1[iv] += v * fr; }
        else { v = W * dB[0]; hg[iu] += v * W0; hg[iv] += v * fr; v = W * dB[1]; hg1[iu] += v * W0; hg1[iv] += v * fr; v = W * dB[2]; hg2[iu] += v * W0; hg2[iv] += v * fr; }
        for (j = 0; j < na; j++) {
          var d3 = 3 * j, wm = -W * lm[lo + j], q = hist[hA[j]], q1 = hist[hA[j] + 1];
          if (nA[j] === 2) { v = wm * (da[d3] + da[d3 + 1]); q[iu] += v * W0; q[iv] += v * fr; v = wm * da[d3 + 2]; q1[iu] += v * W0; q1[iv] += v * fr; }
          else { var q2 = hist[hA[j] + 2]; v = wm * da[d3]; q[iu] += v * W0; q[iv] += v * fr; v = wm * da[d3 + 1]; q1[iu] += v * W0; q1[iv] += v * fr; v = wm * da[d3 + 2]; q2[iu] += v * W0; q2[iv] += v * fr; }
        }
      }
    }
  }
  var spec = [], ff = FFT(MF);
  for (i = 0; i < nH; i += 2) {                     // two real histograms per FFT
    var re = hist[i].slice(), im = i + 1 < nH ? hist[i + 1].slice() : new Float64Array(MF); ff.forward(re, im);
    var a = { re: new Float64Array(K), im: new Float64Array(K) }, b = { re: new Float64Array(K), im: new Float64Array(K) };
    for (k = 0; k < K; k++) { var n = (MF - k) % MF, z = w[k] * dxf / 2, c = z > 1e-9 ? Math.sin(z) / z : 1; c = 1 / (c * c * wsum); // undo linear-deposit smoothing
      a.re[k] = 0.5 * (re[k] + re[n]) * c; a.im[k] = 0.5 * (im[k] - im[n]) * c; b.re[k] = 0.5 * (im[k] + im[n]) * c; b.im[k] = -0.5 * (re[k] - re[n]) * c; }
    spec.push(a); if (i + 1 < nH) spec.push(b);
  }
  var Bc = (Bv[0] + Bv[1] + Bv[2]) / 3, F = iso.map(function (j) { return P.groupFactor(r.nuclei[j], Bc); }), fac = null;
  F.forEach(function (f) { fac = fac ? cmul(fac, f, K) : f; });
  var core = fac ? cmul(spec[0], fac, K) : spec[0], eL = new Float64Array(K), eG = new Float64Array(K);
  for (k = 0; k < K; k++) { eL[k] = Math.exp(-S32 * r.w * w[k]); eG[k] = Math.exp(-r.w * r.w * w[k] * w[k] / 8); }
  var L = scale(core, eL, K), G = scale(core, eG, K);
  return { L: L, G: G, deriv: function (cL, cG) {
    var out = [], e = new Float64Array(K), k; for (k = 0; k < K; k++) e[k] = cL * eL[k] + cG * eG[k];
    function shift(s) { var d = { re: new Float64Array(K), im: new Float64Array(K) }; for (var k = 0; k < K; k++) { d.re[k] = s.im[k] * w[k] * e[k]; d.im[k] = -s.re[k] * w[k] * e[k]; } return fac ? cmul(d, fac, K) : d; }
    var h = 1; for (var i = 0; i < r.g.length; i++) out.push(shift(spec[h++]));
    var d = { re: new Float64Array(K), im: new Float64Array(K) };
    for (k = 0; k < K; k++) { var x = -S32 * w[k] * cL, y = -r.w * w[k] * w[k] / 4 * cG; d.re[k] = L.re[k] * x + G.re[k] * y; d.im[k] = L.im[k] * x + G.im[k] * y; }
    out.push(d);
    r.nuclei.forEach(function (n, j) {
      if (n.A.length > 1) for (var i = 0; i < n.A.length; i++) out.push(shift(spec[h++]));
      else { var o = null; iso.forEach(function (jj, ii) { var f = jj === j ? { re: F[ii].dr, im: F[ii].di } : F[ii]; o = o ? cmul(o, f, K) : f; }); out.push(scale(cmul(spec[0], o, K), e, K)); }
    });
    return out;
  } };
};

/* evaluate a model: linear least squares for amounts, line-shape mix and baseline */
Problem.prototype.evaluate = function (model, wantJ, shape) {
  this.nfev++; var phase = this.phase = model.phase || 0;
  var P = this, N = P.N, R = model.radicals.map(function (r) { return P.radical(r); }), specs = [], i;
  shape = shape || 'mix';
  R.forEach(function (r) { if (shape !== 'G') specs.push(r.L); if (shape !== 'L') specs.push(r.G); });
  var per = shape === 'mix' ? 2 : 1, cols = P.toField(specs), nPos = cols.length; P.base.forEach(function (b) { cols.push(b); });
  var sol = linSolve(cols, P.y, N, nPos), c = sol.c, fit = new Float64Array(N), res = new Float64Array(N), k;
  for (k = 0; k < cols.length; k++) if (c[k]) for (i = 0; i < N; i++) fit[i] += c[k] * cols[k][i];
  var rss = 0; for (i = 0; i < N; i++) { res[i] = P.y[i] - fit[i]; rss += res[i] * res[i]; }
  var out = { rss: rss, res: res, fit: fit, amp: [], lor: [], cols: cols, c: c, used: sol.used };
  R.forEach(function (r, q) {
    var cL = shape === 'G' ? 0 : c[q * per], cG = shape === 'L' ? 0 : c[q * per + per - 1];
    out.amp.push(cL + cG); out.lor.push(cL + cG > 0 ? cL / (cL + cG) : 1);
  });
  out.jac = function () {
  if (out.J) return out; P.phase = phase; var ds = []; R.forEach(function (r, q) { r.deriv(out.amp[q] * out.lor[q], out.amp[q] * (1 - out.lor[q])).forEach(function (d) { ds.push(d); }); });
  if (model.phase !== undefined) { var K = P.K, a = { re: new Float64Array(K), im: new Float64Array(K) }; R.forEach(function (r, q) { [[r.L, out.amp[q] * out.lor[q]], [r.G, out.amp[q] * (1 - out.lor[q])]].forEach(function (z) { if (z[1]) for (var k = 0; k < K; k++) { a.re[k] -= z[1] * z[0].im[k]; a.im[k] += z[1] * z[0].re[k]; } }); }); ds.push(a); }
  var J = P.toField(ds); out.Jraw = J.map(function (j) { return j; });
  // variable projection (Kaufman): remove what the linear parameters can absorb
  var Q = []; sol.used.forEach(function (u) { var v = Float64Array.from(cols[u]), n0 = Math.sqrt(dot(v, v, N)); for (var rep = 0; rep < 2; rep++) Q.forEach(function (q) { var d = dot(v, q, N); for (var i = 0; i < N; i++) v[i] -= d * q[i]; }); var n = Math.sqrt(dot(v, v, N)); if (n > 1e-9 * n0) { for (var i = 0; i < N; i++) v[i] /= n; Q.push(v); } });
  out.J = J.map(function (j) { var v = Float64Array.from(j); Q.forEach(function (q) { var d = dot(v, q, N); for (var i = 0; i < N; i++) v[i] -= d * q[i]; }); return v; });
  return out; };
  if (wantJ) out.jac();
  return out;
};

/* parameter limits */
Problem.prototype.clampModel = function (m, lim) {
  var P = this, span = P.N * P.dx, wmin = lim && lim.wMin || Math.max(1.2 * P.dx, 0.02), wmax = lim && lim.wMax || span / 4, pm = lim && lim.phaseMax || Math.PI / 6, gLo = Math.max(P.gOf(P.x0 + span), lim && lim.gMin || 0), gHi = Math.min(P.gOf(P.x0), lim && lim.gMax || 99);
  if (m.phase !== undefined) m.phase = Math.max(-pm, Math.min(pm, m.phase));
  m.radicals.forEach(function (r) {
    r.w = Math.min(wmax, Math.max(wmin, r.w));
    r.g = r.g.map(function (g) { return Math.min(gHi, Math.max(gLo, g)); });
    r.nuclei.forEach(function (n) { n.A = n.A.map(function (a) { return Math.min(lim && lim.aMax || span, Math.max(0, Math.abs(a))); }); });
    if (r.kiv) {                                    // keep every line width above 25 % of the mean and finite
      var mm = groupLines(r.nuclei[r.kiv.q], false).reduce(function (s, l) { return Math.max(s, Math.abs(l.m)); }, 0) || 1, b = r.kiv.B * mm, c = r.kiv.C * mm * mm, low = Math.min(b + c, -b + c, 0);
      if (low < -0.75 * r.w) { var f = 0.75 * r.w / -low; r.kiv.B *= f; r.kiv.C *= f; }
    }
  });
  return m;
};

/* Levenberg-Marquardt */
Problem.prototype.refine = function (model, opt) {
  opt = opt || {};
  var P = this, m = P.clampModel(clone(model), opt.lim), d = descriptors(m), n = d.length, lam = opt.lambda || 1e-3, it = 0, max = opt.maxIter || 60, tol = opt.tol || 1e-7, small = 0;
  var fixed = opt.fixed || function () { return false; };
  var ev = P.evaluate(m, true, opt.shape);
  while (it++ < max) {
    var JJ = new Float64Array(n * n), g = new Float64Array(n), i, j;
    for (i = 0; i < n; i++) { if (fixed(d[i])) { JJ[i * n + i] = 1; continue; } g[i] = dot(ev.J[i], ev.res, P.N); for (j = 0; j <= i; j++) if (!fixed(d[j])) JJ[i * n + j] = JJ[j * n + i] = dot(ev.J[i], ev.J[j], P.N); }
    var ok = false, tr;
    for (var tries = 0; tries < 9; tries++) {
      var A = JJ.slice(); for (i = 0; i < n; i++) A[i * n + i] = JJ[i * n + i] * (1 + lam) + 1e-30 + 1e-12 * JJ[i * n + i];
      for (i = 0; i < n; i++) if (JJ[i * n + i] <= 0) A[i * n + i] = 1;
      var s = cholSolve(A, g, n);
      if (s) {
        var t = clone(m);
        for (i = 0; i < n; i++) { var st = s[i]; if (d[i].k === 'A' || d[i].k === 'w') { var lim = 0.35 * (getP(m, d[i]) + m.radicals[d[i].r].w); st = Math.max(-lim, Math.min(lim, st)); } else if (d[i].k === 'g') { var lg = 3 * m.radicals[d[i].r].w * m.radicals[d[i].r].g[0] / P.B0(m.radicals[d[i].r].g[0]) + 1e-12; st = Math.max(-lg, Math.min(lg, st)); } setP(t, d[i], getP(m, d[i]) + st); }
        P.clampModel(t, opt.lim); tr = P.evaluate(t, false, opt.shape);
        if (tr.rss < ev.rss) { ok = true; break; }
      }
      lam *= 5;
    }
    if (!ok) break;
    var rel = (ev.rss - tr.rss) / ev.rss; m = t; lam = Math.max(lam / 5, 1e-9);
    ev = tr.jac();
    if (rel < tol) { if (++small > 1) break; } else small = 0;
  }
  return { model: m, ev: ev, rss: ev.rss, iter: it, desc: d };
};

/* ---------- statistics ---------- */
function corrLength(res) {                         // integrated autocorrelation of the residual (points per independent datum)
  var N = res.length, m = 0, i, c0 = 0, tau = 1; for (i = 0; i < N; i++) m += res[i]; m /= N; for (i = 0; i < N; i++) c0 += (res[i] - m) * (res[i] - m);
  if (!c0) return 1;
  for (var l = 1; l < N / 4; l++) { var c = 0; for (i = l; i < N; i++) c += (res[i] - m) * (res[i - l] - m); c /= c0; if (c < 0.05) break; tau += 2 * c; }
  return tau;
}
function countParams(model, shape) {               // continuous parameters + one per integer choice "n equivalent nuclei"
  var k = 0; model.radicals.forEach(function (r) { k += 1 + (shape === 'L' || shape === 'G' ? 0 : 1) + r.g.length + 1; r.nuclei.forEach(function (n) { k += n.A.length + (n.n > 1 ? 1 : 0); }); if (r.kiv) k += 2; });
  if (model.phase !== undefined) k++;
  return k;
}
function nAtoms(model) { return model.radicals.reduce(function (s, r) { return s + r.nuclei.reduce(function (t, n) { return t + n.n; }, 0); }, 0); }
function nGroups(model) { return model.radicals.reduce(function (s, r) { return s + r.nuclei.length; }, 0); }
function nAniso(model) { return model.radicals.reduce(function (s, r) { return s + (r.kiv ? 2 : 0) + r.g.length - 1 + r.nuclei.reduce(function (t, n) { return t + n.A.length - 1; }, 0); }, 0); }
function bic(P, fit, neff, shape) { return neff * Math.log(fit.rss / P.N + (P.floor || 0)) + countParams(fit.model, shape) * Math.log(neff); }

function label(model) {
  return model.radicals.map(function (r) {
    var s = r.nuclei.slice().sort(function (a, b) { return Math.max.apply(0, b.A) - Math.max.apply(0, a.A); }).map(function (n) { return (n.n > 1 ? n.n : '') + (n.el || 'I=' + n.I) + (n.A.length === 2 ? '(ax)' : n.A.length === 3 ? '(rh)' : ''); }).join('+') || 'singlet';
    return s + (r.kiv ? '*' : '') + (r.g.length === 2 ? ' g-ax' : r.g.length === 3 ? ' g-rh' : '');
  }).sort().join(' | ') + (model.phase === undefined ? '' : ', phase');
}

/* decimate for the search (block average) while keeping >= 5 points per narrowest expected line */
/* random noise per point, from what a cubic through neighbouring points cannot describe (robust) */
function noiseOf(y) { var d = []; for (var i = 4; i < y.length; i++) d.push(Math.abs(y[i] - 4 * y[i - 1] + 6 * y[i - 2] - 4 * y[i - 3] + y[i - 4])); d.sort(function (a, b) { return a - b; }); var c = 1.4826 * d[d.length >> 1] * 3.2, q = 0, n = 0; d.forEach(function (v) { if (v <= c) { q += v * v; n++; } }); return Math.sqrt(q / n / 70) * 1.005; }
/* 1 for a residual without structure, larger when neighbouring points deviate together over a width of m points */
function structure(res, m) { var N = res.length, a = 0, b = 0, c = 0, s = 0, i; for (i = 0; i < N; i++) { a += res[i] * res[i]; s += res[i]; if (i >= m) s -= res[i - m]; if (i >= m - 1) { b += s * s; c++; } } return b / c / m / (a / N); }
function decimate(x, y, maxN, minW) {
  var q = 1, dx = (x[x.length - 1] - x[0]) / (x.length - 1);
  while (x.length / (q + 1) >= maxN * 0.75 && (q + 1) * dx < minW / 3) q++;
  if (q === 1) return { x: x, y: y, q: 1 };
  var n = Math.floor(x.length / q), X = new Float64Array(n), Y = new Float64Array(n);
  for (var i = 0; i < n; i++) { for (var j = 0; j < q; j++) { X[i] += x[i * q + j]; Y[i] += y[i * q + j]; } X[i] /= q; Y[i] /= q; }
  return { x: X, y: Y, q: q };
}
/* narrowest feature: robust estimate of the smallest peak-to-peak distance of strong extrema */
function estimateWidth(x, y) {
  var N = y.length, dx = (x[N - 1] - x[0]) / (N - 1), s = Float64Array.from(y), i, mx = -Infinity, mn = Infinity;
  for (var r = 0; r < 2; r++) { var t = s.slice(); for (i = 1; i < N - 1; i++) s[i] = 0.25 * t[i - 1] + 0.5 * t[i] + 0.25 * t[i + 1]; }
  for (i = 0; i < N; i++) { if (s[i] > mx) mx = s[i]; if (s[i] < mn) mn = s[i]; }
  var ext = [], amp = mx - mn, last = null;
  for (i = 1; i < N - 1; i++) { var up = s[i] >= s[i - 1] && s[i] > s[i + 1], dn = s[i] <= s[i - 1] && s[i] < s[i + 1]; if (up || dn) ext.push([i, s[i], up]); }
  // prune small wiggles
  var ch = true; while (ch) { ch = false; for (i = 0; i < ext.length - 1; i++) if (Math.abs(ext[i][1] - ext[i + 1][1]) < 0.06 * amp) { ext.splice(i, 2); ch = true; break; } }
  var d = []; for (i = 0; i < ext.length - 1; i++) if (ext[i][2] && !ext[i + 1][2] && ext[i][1] - ext[i + 1][1] > 0.12 * amp) d.push((ext[i + 1][0] - ext[i][0]) * dx);
  d.sort(function (a, b) { return a - b; });
  return d.length ? { min: d[0], med: d[d.length >> 1], n: d.length } : { min: 5 * dx, med: 10 * dx, n: 0 };
}

/* ---------- matched-filter scans ---------- */
Problem.prototype.dataSpectrum = function (y) {
  var re = new Float64Array(this.M), im = new Float64Array(this.M), N = this.N, i;
  var s = linSolve(this.base, y, N, 0); for (i = 0; i < N; i++) { re[i] = y[i]; for (var b = 0; b < this.base.length; b++) re[i] -= s.c[b] * this.base[b][i]; }
  this.fft.forward(re, im); if (this.phase) { var c = Math.cos(this.phase), q = Math.sin(this.phase), M = this.M; for (i = 1; i < M; i++) { var z = i < M / 2 ? q : -q, u = re[i] * c + im[i] * z; im[i] = im[i] * c - re[i] * z; re[i] = u; } }
  return { re: re, im: im };
};
/* best position of a template (list of nuclei, width) against a data spectrum; positions for all shifts from one FFT */
/* coordinate polish of a coarse template with the narrow line width */
Problem.prototype.polish = function (Y, g, w0, cache) {
  var P = this, cur = { tag: g.tag, a: g.a.slice(), nuc: g.nuc, w: g.w, gain: -1 };
  for (var w = g.w; ; w = Math.max(w0, w * 0.6)) {
    var st = w / 3; cur.gain = -1;
    for (var rep = 0; rep < 3; rep++) for (var j = 0; j < cur.a.length; j++) { var a0 = cur.a[j]; for (var d = -2; d <= 2; d++) { var a = a0 + d * st; if (a <= 0.3 * w) continue; var nuc = cur.nuc.map(function (n, i) { return i === j ? { el: n.el, I: n.I, n: n.n, A: [a] } : n; }), m = P.match(Y, nuc, w, null); if (m.gain > cur.gain) { cur = { tag: g.tag, a: cur.a.map(function (v, i) { return i === j ? a : v; }), nuc: nuc, w: w, gain: m.gain, B: m.B }; } } }
    if (w <= w0) return cur;
  }
};
Problem.prototype.match = function (Y, nuclei, w, cache) {
  // templates are band-limited: work on the shortest FFT that holds them; first-order patterns are real and even
  var P = this, k, Kc = Math.min(P.K, Math.ceil(8 / (S32 * w) / P.dw)), Ms = 64; while (Ms < 2 * Kc) Ms <<= 1; if (Ms > P.M) Ms = P.M; Kc = Math.min(Kc, Ms / 2);
  var fac = null;
  nuclei.forEach(function (n) {
    var key = (n.el || n.I) + '_' + n.n + '|' + n.A[0] + '|' + Kc, f = cache && cache[key];
    if (!f) { f = new Float64Array(Kc); groupLines(n, false).forEach(function (l) { if (l.m < 0) return; var p = l.m > 0 ? 2 * l.p : l.p, c = 2 * Math.cos(P.dw * n.A[0] * l.m), u = p, v = p * c / 2; for (var k = 0; k < Kc; k++) { f[k] += u; var t = c * v - u; u = v; v = t; } }); if (cache) cache[key] = f; }
    if (fac) for (k = 0; k < Kc; k++) fac[k] *= f[k]; else fac = f.slice();
  });
  var ek = w + '|' + Kc, env = (P.env = P.env || {})[ek]; if (!env) { env = P.env[ek] = new Float64Array(Kc); for (k = 1; k < Kc; k++) env[k] = P.gen[k] * Math.exp(-S32 * w * P.w[k]); if ((P.nenv = (P.nenv || 0) + 1) > 400) { P.env = {}; P.nenv = 0; } }
  var re = new Float64Array(Ms), im = new Float64Array(Ms), en = 0;
  for (k = 1; k < Kc; k++) { var t = env[k] * (fac ? fac[k] : 1); en += 2 * t * t; re[k] = re[Ms - k] = Y.im[k] * t; im[k] = -Y.re[k] * t; im[Ms - k] = -im[k]; }
  FFT(Ms).inverse(re, im); en *= P.M;
  var q = P.M / Ms, best = 0, bi = -1, k1 = Math.ceil((P.k1 || 0) / q), k2 = Math.floor((P.k2 || P.N) / q);
  for (k = k1; k < k2; k++) if (re[k] > best) { best = re[k]; bi = k; }
  return { gain: best * best / en, B: P.x0 + bi * q * P.dx };
};
function aGrid(lo, hi, step) { var g = [], a = lo; while (a <= hi) { g.push(a); a += Math.max(step, 0.03 * a * 0 + step); } return g; }
function topPeaks(list, n, sep) {                   // list of {a, gain}; local maxima separated by sep
  var s = list.slice().sort(function (a, b) { return b.gain - a.gain; }), out = [];
  for (var i = 0; i < s.length && out.length < n; i++) if (!out.some(function (o) { return o.tag === s[i].tag && o.a.every(function (v, j) { return Math.abs(v - s[i].a[j]) < sep; }); })) out.push(s[i]);
  return out;
}

/* ---------- automatic model search ----------
 * opt: elements ['H','N',...], maxRadicals, maxNuclei (groups per radical), maxEquiv, aMax, regime 'auto'|'solution'|'powder'|'isotropic',
 *      modG, baseline, threshold (evidence needed for one more ingredient, in BIC units), onProgress(fraction, text, best)
 */
function makeSearch(x, y, freqHz, opt) {
  opt = Object.assign({ elements: ['H', 'N', 'C'], maxRadicals: 3, maxNuclei: 4, maxEquiv: 12, threshold: 10, tolerance: 0.005, minAmount: 0.01, gMin: 2.000, gMax: 2.015, beam: 3, restarts: 3, phase: true, regime: 'solution', baseline: 1, modG: 0, maxPoints: 1024 }, opt || {});
  var cap = opt.maxRadicals;   // limit on the number of radicals in the current stage
  var t0 = Date.now(), ym = 0, i; for (i = 0; i < y.length; i++) ym = Math.max(ym, Math.abs(y[i])); ym = ym || 1;
  var ys = Array.prototype.map.call(y, function (v) { return v / ym; });
  var we = estimateWidth(x, ys), pw = opt.regime === 'powder' || opt.regime === 'auto', dec = decimate(x, ys, pw ? Math.min(512, opt.maxPoints) : opt.maxPoints, we.min);
  var P = new Problem(dec.x, dec.y, freqHz, opt), span = P.N * P.dx, log = [], pool = {}, stop = opt.shouldStop || function () { return false; };
  var lim = { aMax: opt.aMax || Math.min(120, span / 2), wMin: Math.max(1.2 * P.dx, 0.15 * we.min), wMax: opt.wMax || span / 4, gMin: opt.gMin, gMax: opt.gMax };
  P.k1 = opt.gMax ? Math.max(0, Math.floor((P.B0(opt.gMax) - P.x0) / P.dx)) : 0; P.k2 = opt.gMin ? Math.min(P.N, Math.ceil((P.B0(opt.gMin) - P.x0) / P.dx)) : P.N; if (P.k2 <= P.k1) { P.k1 = 0; P.k2 = P.N; lim.gMin = lim.gMax = undefined; }
  var warning = null; (function () { var k1 = P.k1, k2 = P.k2, a = 0, b = 0, m = 0; for (var i = 0; i < P.N; i++) m += P.y[i] / P.N; for (i = 0; i < P.N; i++) { var v = (P.y[i] - m) * (P.y[i] - m); a += v * P.x[i]; b += v; } var gc = P.gOf(a / b); if (gc > lim.gMax || gc < lim.gMin) { warning = 'Spectrum centre (g = ' + gc.toFixed(4) + ') lies outside the allowed g range; the range was ignored. Check the microwave frequency and the field calibration.'; P.k1 = 0; P.k2 = P.N; lim.gMin = lim.gMax = undefined; } })();
  P.floor = Math.pow(opt.tolerance * (Math.max.apply(0, P.y) - Math.min.apply(0, P.y)), 2);
  function say(f, s, b) { if (opt.onProgress) opt.onProgress(f, s, b); }
  function neffOf(f) { if (!f.neff) { var w = Math.min.apply(0, f.model.radicals.map(function (r) { return r.w; })); f.neff = Math.max(20, Math.min(P.N / corrLength(f.ev.res), 4 * span / w)); } return f.neff; }
  /* evidence that f2 (larger model) is better than f1: positive = keep the larger one */
  function evidence(f1, f2) { var ne = neffOf(f2); return bic(P, f1, ne) - bic(P, f2, ne); }
  function twin(r, s) {
    var w = Math.max(r.w, s.w), key = function (z) { return z.nuclei.filter(function (n) { return n.el !== 'C'; }).map(function (n) { return [(n.el || n.I) + 'x' + n.n, n.A.reduce(function (a, b) { return a + b; }, 0) / n.A.length]; }).sort(function (a, b) { return a[0] < b[0] ? -1 : a[0] > b[0] ? 1 : a[1] - b[1]; }); };
    var x = key(r), y = key(s), g = function (z) { return P.B0(z.g.reduce(function (a, b) { return a + b; }, 0) / z.g.length); };
    return x.length === y.length && Math.abs(g(r) - g(s)) < 0.4 * w && x.every(function (n, i) { return n[0] === y[i][0] && Math.abs(n[1] - y[i][1]) < 0.4 * w; });
  }
  function sane(f) {                                 // reject models with vanishing radicals or collapsed couplings
    var tot = f.ev.amp.reduce(function (a, b) { return a + b; }, 0);
    // two copies of the same species only imitate a line shape: not a new radical
    var R = f.model.radicals; for (var a = 0; a < R.length; a++) for (var b = 0; b < a; b++) if (twin(R[a], R[b])) return false;
    return f.model.radicals.every(function (r, q) { return f.ev.amp[q] > opt.minAmount * tot && r.nuclei.every(function (n) { return Math.max.apply(0, n.A) * Math.sqrt(n.n) > 0.9 * r.w; }); });
  }
  function reg(f, how) { var k = label(f.model); f.how = how; if (!pool[k] || pool[k].rss > f.rss) pool[k] = f; return pool[k]; }
  function fitIt(m, it) { return P.refine(m, { maxIter: it || 12, lim: lim, tol: 1e-5 }); }
  var spins = opt.elements.slice();
  function maxA(el) { return Math.min(lim.aMax, el === 'H' ? 40 : el === 'C' ? 60 : lim.aMax); }

  /* structures proposed for a (residual) spectrum */
  function propose(yv, w0, n, must) {
    var Y = P.dataSpectrum(yv), cache = {}, step = Math.max(w0 / 2.5, span / 400), st2 = Math.max(step, span / 160), wc = Math.max(w0, 1.6 * st2), els = spins.filter(function (e) { return e !== 'C'; });
    function mk(tag, nuc, w, c) { var m = P.match(Y, nuc, w, c); return { tag: tag, a: nuc.map(function (q) { return q.A[0]; }), gain: m.gain, B: m.B, w: w, nuc: nuc }; }
    function extend(src, amax) { var l = []; src.forEach(function (s) { els.forEach(function (el) { [1, 2].forEach(function (ne) { if (ne > opt.maxEquiv) return; for (var a = 0.8 * w0; a <= Math.min(amax, maxA(el)); a += step) l.push(mk(s.tag + el + ne, s.nuc.concat([{ el: el, n: ne, A: [a] }]), w0, cache)); }); }); }); return l; }
    var L0 = [w0, w0 * 0.6, w0 * 1.6].map(function (w) { return mk('', [], w); }), l1 = [], grid = [];
    els.forEach(function (el) { [1, 2, 3].forEach(function (ne) { if (ne > opt.maxEquiv || (ne === 3 && el !== 'H')) return; for (var a = 0.8 * w0; a <= maxA(el) && a * ne * ELEMENTS[el][0][0] * 2 < span; a += step) l1.push(mk(el + ne, [{ el: el, n: ne, A: [a] }], w0, cache)); }); });
    l1 = topPeaks(l1, 8, 2 * step);
    if (opt.maxNuclei < 2) return L0.concat(l1).sort(function (a, b) { return b.gain - a.gain; }).slice(0, n);
    els.forEach(function (e1, i1) { els.forEach(function (e2, i2) { if (i2 < i1) return; for (var a = wc; a <= Math.min(maxA(e1), 30); a += st2) for (var b = wc; b <= (e1 === e2 ? a : Math.min(maxA(e2), 30)); b += st2) if (2 * a * ELEMENTS[e1][0][0] + 2 * b * ELEMENTS[e2][0][0] < span) grid.push(mk(e1 + '1' + e2 + '1', [{ el: e1, n: 1, A: [a] }, { el: e2, n: 1, A: [b] }], wc, cache)); }); });
    var l2 = topPeaks(grid, 14, 2 * st2), pol = l2.map(function (g) { return P.polish(Y, g, w0, cache); }).concat(topPeaks(extend(l1.slice(0, 4), 30), 6, 2 * step));
    // third group: from the narrow and from the still broad versions of the pairs
    var l3 = opt.maxNuclei > 2 ? topPeaks(extend(pol.slice().sort(function (a, b) { return b.gain - a.gain; }).slice(0, 12).concat(l2.slice(0, 8)), 12), 12, 2 * step).map(function (g) { return P.polish(Y, g, w0, cache); }) : [];
    function top(l, k) { return l.sort(function (a, b) { return b.gain - a.gain; }).slice(0, k); }
    if (must) { var has = function (s) { return s.nuc.some(function (q) { return q.el === must; }); }; L0 = []; l1 = l1.filter(has); pol = pol.filter(has); l3 = l3.filter(has); }
    return top(L0, 1).concat(top(l1, Math.ceil(n * 0.25)), top(pol, Math.ceil(n * 0.4)), top(l3, Math.ceil(n * 0.35)));
  }
  function toRad(s) { return { g: [P.gOf(s.B)], w: s.w, nuclei: clone(s.nuc), kiv: null }; }

  
  function moves(f) {
    P.phase = f.model.phase || 0;
    var out = [], m = f.model, t;
    if (opt.phase && m.phase === undefined) { t = clone(m); t.phase = 0; out.push([t, 'phase', 'up']); }
    if (m.phase !== undefined && opt.phase !== 'always') { t = clone(m); delete t.phase; out.push([t, 'no phase', 'down']); }
    m.radicals.forEach(function (r, q) {
      // residual seen by radical q alone
      var yq = new Float64Array(P.N), own = q * 2; for (var i = 0; i < P.N; i++) yq[i] = f.ev.res[i] + f.ev.c[own] * f.ev.cols[own][i] + f.ev.c[own + 1] * f.ev.cols[own + 1][i];
      var Y = P.dataSpectrum(yq), cache = {};
      // add one nuclear group (drop = -1) or replace group 'drop' by another one; couplings from a matched-filter scan
      function scan(drop) {
        var list = [], keep = r.nuclei.filter(function (_, j) { return j !== drop; }), base = P.match(Y, r.nuclei.map(function (n) { return { el: n.el, I: n.I, n: n.n, A: [n.A.reduce(function (a, b) { return a + b; }, 0) / n.A.length] }; }), r.w, cache).gain;
        if (isPowder(r)) keep = keep.map(function (n) { return { el: n.el, I: n.I, n: n.n, A: [n.A.reduce(function (a, b) { return a + b; }, 0) / n.A.length] }; });
        spins.forEach(function (el) { (el === 'H' ? [1, 2, 3, 4, 6, 9, 12, 18] : el === 'C' ? [1, 2, 4, 6, 9] : [1, 2]).forEach(function (ne) {
          if (ne > opt.maxEquiv || (el === 'C' && drop >= 0)) return;
          (drop < 0 ? [1, 0.6, 0.35] : [1]).forEach(function (s) { var w = Math.max(lim.wMin, r.w * s), st = Math.max(w / 2.5, P.dx * 0.75);
            for (var a = Math.max(0.5 * w, st), c = 0; a <= maxA(el) && c < 160; a += Math.max(st, 0.02 * a), c++) { var k = P.match(Y, keep.concat([{ el: el, n: ne, A: [a] }]), w, cache); list.push({ tag: el + ne, a: [a], gain: k.gain, B: k.B, w: w, el: el, ne: ne }); } });
        }); });
        var per = {}, tp = []; spins.forEach(function (el) { tp = tp.concat(topPeaks(list.filter(function (s) { return s.el === el; }), 12, 0.5 * r.w)); }); if (drop >= 0) tp = tp.filter(function (s) { return s.gain > 0.8 * base && !(s.el === r.nuclei[drop].el && s.ne === r.nuclei[drop].n && Math.abs(s.a[0] - r.nuclei[drop].A[0]) < r.w); }).filter(function (s, _, l) { return l.filter(function (z) { return z.el === s.el && z.gain > s.gain; }).length < 2; });   // two best per element
        tp.forEach(function (s) { per[s.el] = per[s.el] || []; if (per[s.el].length < (s.el === 'C' ? 3 : 4)) per[s.el].push(s); });
        Object.keys(per).forEach(function (el) { per[el].forEach(function (s) { var t = clone(m), R = t.radicals[q], nu = { el: s.el, n: s.ne, A: [s.a[0]] }; if (drop >= 0) { if (R.nuclei[drop].A.length > 1 || (R.kiv && R.kiv.q === drop)) return; R.nuclei[drop] = nu; } else R.nuclei.push(nu); R.w = s.w; if (R.g.length === 1 && R.nuclei.length <= 2) R.g = [P.gOf(s.B)]; out.push([t, (drop >= 0 ? 'replace by ' : 'add ') + s.el, 'up']); }); });
      }
      if (r.nuclei.length < opt.maxNuclei) scan(-1);
      r.nuclei.forEach(function (_, j) { scan(j); });
      r.nuclei.forEach(function (n, j) {
        if (n.n < opt.maxEquiv && n.A.length === 1) { t = clone(m); t.radicals[q].nuclei[j].n++; out.push([t, 'equivalent +1', 'side']); }
        if (n.n + 1 < opt.maxEquiv && n.A.length === 1 && n.A[0] < 3 * r.w) { t = clone(m); t.radicals[q].nuclei[j].n += 2; out.push([t, 'equivalent +2', 'side']); }
        // one group taken for another: n equivalent nuclei may be two different groups, and a small 'nitrogen' (1:1:1) two protons
        var split = function (parts) { if (r.nuclei.length - 1 + parts.length > opt.maxNuclei || (r.kiv && r.kiv.q === j)) return; t = clone(m); var R = t.radicals[q]; R.nuclei.splice.apply(R.nuclei, [j, 1].concat(parts.map(function (p) { return { el: p[0], n: p[1], A: [p[2]] }; }))); if (R.kiv && R.kiv.q > j) R.kiv.q += parts.length - 1; out.push([t, 'split group', 'side']); };
        if (n.A.length === 1 && n.el !== 'C') { var a1 = n.A[0], k2 = n.n >> 1, dl = Math.min(0.35 * a1, Math.max(0.5 * r.w, 0.12 * a1)), hasH = spins.indexOf('H') >= 0;
          if (n.n > 1) { split([[n.el, n.n - 1, a1 + dl / n.n], [n.el, 1, a1 - dl]]); split([[n.el, n.n - 1, a1 - dl / n.n], [n.el, 1, a1 + dl]]); if (k2 > 1) split([[n.el, k2, a1 + dl], [n.el, n.n - k2, a1 - dl]]); }
          if (n.el === 'N' && hasH && opt.maxEquiv > 1) { split([['H', 2 * n.n, a1]]); split([['H', 1, a1 + dl], ['H', 1, a1 - dl]]); split([['H', 1, 1.35 * a1], ['H', 1, 0.65 * a1]]); split([['H', 2, a1], ['H', 1, 0.6 * a1]]); if (n.n > 1) { split([['H', 2, a1 + dl], ['H', 2, a1 - dl]]); split([['H', 2, 1.3 * a1], ['H', 2, 0.7 * a1]]); } }
        }
        if (n.el !== 'C' && !r.kiv) m.radicals.forEach(function (s2, q2) { if (q2 === q || s2.nuclei.length >= opt.maxNuclei) return; t = clone(m); t.radicals[q2].nuclei.push(t.radicals[q].nuclei.splice(j, 1)[0]); out.push([t, 'move group', 'side']); });
        if (n.n > 1) { t = clone(m); t.radicals[q].nuclei[j].n--; out.push([t, 'equivalent -1', 'side']); }
        t = clone(m); t.radicals[q].nuclei.splice(j, 1); if (t.radicals[q].kiv) { if (t.radicals[q].kiv.q === j) t.radicals[q].kiv = null; else if (t.radicals[q].kiv.q > j) t.radicals[q].kiv.q--; } out.push([t, 'remove nucleus', 'down']);
        r.nuclei.forEach(function (n2, j2) { if (j2 > j && (n.el === n2.el) && n.A.length === 1 && n2.A.length === 1 && Math.abs(n.A[0] - n2.A[0]) < 1.2 * r.w && !r.kiv && n.n + n2.n <= opt.maxEquiv) { t = clone(m); var R = t.radicals[q]; R.nuclei[j].A = [(n.A[0] * n.n + n2.A[0] * n2.n) / (n.n + n2.n)]; R.nuclei[j].n = n.n + n2.n; R.nuclei.splice(j2, 1); out.push([t, 'merge equivalent', 'down']); } });
      });
      // exact degeneracies: doublets (a1+a2) and (a1-a2) in 1:1 ratio are one radical with two protons a1, a2;
      // a pattern without and with a doublet 2a in 1:1 ratio is one radical with two equivalent protons a
      m.radicals.forEach(function (s, q2) { if (q2 === q || r.kiv && s.kiv && r.kiv.q !== s.kiv.q) return; var ar = f.ev.amp[q2] / f.ev.amp[q]; if (ar < 0.55 || ar > 1.8) return;
        function less(z, j) { var c = clone(z); c.nuclei.splice(j, 1); c.kiv = null; return c; }
        function put(base, extra) { t = clone(m); base.w = Math.min(r.w, s.w); base.g = [(r.g[0] + s.g[0]) / 2]; base.nuclei = base.nuclei.concat(extra); t.radicals[q] = base; t.radicals.splice(q2, 1); out.push([t, 'fuse degenerate pair', 'down']); }
        s.nuclei.forEach(function (n2, j2) { if (n2.el !== 'H' || n2.n !== 1 || n2.A.length > 1) return; var B = less(s, j2), A0 = clone(r); A0.kiv = null;
          if (twin(A0, B)) put(B, [{ el: 'H', n: 2, A: [n2.A[0] / 2] }]);
          r.nuclei.forEach(function (n, j) { if (q2 < q || n.el !== 'H' || n.n !== 1 || n.A.length > 1) return; var A = less(r, j), hi = Math.max(n.A[0], n2.A[0]), lo = Math.min(n.A[0], n2.A[0]); if (twin(A, B)) put(A, [{ el: 'H', n: 1, A: [(hi + lo) / 2] }, { el: 'H', n: 1, A: [(hi - lo) / 2] }]); }); });
      });
      // a weak partner with the same pattern plus one doublet = natural-abundance 13C satellites of this radical
      if (spins.indexOf('C') >= 0) m.radicals.forEach(function (s, q2) { if (q2 === q || f.ev.amp[q2] > 0.35 * f.ev.amp[q] || s.nuclei.length !== r.nuclei.length + 1) return;
        s.nuclei.forEach(function (n, j) { if (n.el !== 'H' || n.n !== 1) return; var rest = clone(s); rest.nuclei.splice(j, 1); if (!twin(r, rest)) return; var x = f.ev.amp[q2] / (f.ev.amp[q] + f.ev.amp[q2]), nc = Math.round(Math.log(1 - x) / Math.log(1 - 0.0107)); [nc, nc - 1, nc + 1].forEach(function (c) { if (c < 1 || c > opt.maxEquiv) return; t = clone(m); t.radicals[q].nuclei.push({ el: 'C', n: c, A: [n.A[0]] }); t.radicals.splice(q2, 1); out.push([t, '13C satellites', 'down']); }); }); });
      if (m.radicals.length > 1) { t = clone(m); t.radicals.splice(q, 1); out.push([t, 'remove radical', 'down']); }
      var big = -1, ba = 0; r.nuclei.forEach(function (n, j) { if (n.el !== 'C' && n.A[0] * ELEMENTS[n.el || 'N'][0][0] > ba) { ba = n.A[0] * ELEMENTS[n.el || 'N'][0][0]; big = j; } });
      if ((opt.regime === 'solution' || opt.regime === 'auto') && !r.kiv && big >= 0 && !isPowder(r)) { t = clone(m); t.radicals[q].kiv = { q: big, B: -0.03 * r.w, C: 0.03 * r.w }; out.push([t, 'm-dependent width', 'up']); }
      if (r.kiv) { t = clone(m); t.radicals[q].kiv = null; out.push([t, 'uniform width', 'down']); }
      if (opt.regime === 'powder' || opt.regime === 'auto') {
        var dg = Math.max(0.0004, 0.8 * r.w * r.g[0] / P.B0(r.g[0]));
        if (r.g.length === 1 && !r.kiv) [1, -1].forEach(function (s) { t = clone(m); t.radicals[q].g = [r.g[0] + s * dg / 3, r.g[0] - s * 2 * dg / 3]; t.radicals[q].w *= 0.7; out.push([t, 'axial g', 'up']); });
        if (r.g.length === 2) { t = clone(m); var e = Math.abs(r.g[0] - r.g[1]) / 4 + 1e-4; t.radicals[q].g = [r.g[0] + e, r.g[0] - e, r.g[1]]; out.push([t, 'rhombic g', 'up']); t = clone(m); t.radicals[q].g = [(2 * r.g[0] + r.g[1]) / 3]; out.push([t, 'isotropic g', 'down']); }
        if (r.g.length === 3) { t = clone(m); t.radicals[q].g = [(r.g[0] + r.g[1]) / 2, r.g[2]]; out.push([t, 'axial g', 'down']); }
        r.nuclei.forEach(function (n, j) { if (n.el === 'C') return;
          if (n.A.length === 1 && !r.kiv && n.A[0] * ELEMENTS[n.el][0][0] > 1.5 * r.w) [[0.7, 1.6], [1.3, 0.4], [0.3, 2.3]].forEach(function (v) { t = clone(m); t.radicals[q].nuclei[j].A = [n.A[0] * v[0], n.A[0] * v[1]]; t.radicals[q].w *= 0.7; out.push([t, 'axial A', 'up']); });
          if (n.A.length === 2) { t = clone(m); t.radicals[q].nuclei[j].A = [n.A[0] * 1.15 + 0.3, n.A[0] * 0.85, n.A[1]]; out.push([t, 'rhombic A', 'up']); t = clone(m); t.radicals[q].nuclei[j].A = [(2 * n.A[0] + n.A[1]) / 3]; out.push([t, 'isotropic A', 'down']); }
          if (n.A.length === 3) { t = clone(m); t.radicals[q].nuclei[j].A = [(n.A[0] + n.A[1]) / 2, n.A[2]]; out.push([t, 'axial A', 'down']); }
        });
      }
    });
    if (m.radicals.length < cap) propose(f.ev.res, Math.max(lim.wMin, Math.min.apply(0, m.radicals.map(function (r) { return r.w; }))), 7).forEach(function (s) { var t = clone(m); t.radicals.push(toRad(s)); out.push([t, 'add radical', 'up']); });
    if (opt.regime === 'powder' || opt.regime === 'auto') { // immobilised radicals: add one, or replace a broad stand-in by one
      var wn = Math.min.apply(0, m.radicals.map(function (r) { return r.w; }));
      if (m.radicals.length < cap) powderSeeds(f.ev.res, Math.max(wn, we.med)).forEach(function (r) { t = clone(m); t.radicals.push(r); out.push([t, 'add powder radical', 'up']); });
      m.radicals.forEach(function (r, q) { if (m.radicals.length < 2 || r.w < 1.8 * wn) return; var yq = new Float64Array(P.N); for (var i = 0; i < P.N; i++) yq[i] = f.ev.res[i] + f.ev.c[2 * q] * f.ev.cols[2 * q][i] + f.ev.c[2 * q + 1] * f.ev.cols[2 * q + 1][i]; powderSeeds(yq, Math.max(wn, r.w / 2.5)).forEach(function (p) { t = clone(m); t.radicals[q] = p; out.push([t, 'replace by powder radical', 'side']); }); });
    }
    return out;
  }
  function powderSeeds(yv, w) {
    var c = P.dataSpectrum(yv), l = [];
    [1.5, 4].forEach(function (k) { var B = P.match(c, [], w * k).B, d = w * k / 2; [[1, -2], [-1, 2]].forEach(function (v) { l.push({ g: [P.gOf(B - v[0] * d / 2), P.gOf(B - v[1] * d / 2)], w: w, nuclei: [], kiv: null }); }); });
    if (spins.indexOf('N') >= 0) [[6, 34], [8, 22]].forEach(function (a) { var B = P.match(c, [], 2 * w).B; [-3, 0, 3].forEach(function (s) { l.push({ g: [P.gOf(B + s - 2), P.gOf(B + s + 4)], w: w, nuclei: [{ el: 'N', n: 1, A: a.slice() }], kiv: null }); }); });
    return l;
  }

  /* tasks do not depend on each other: they can run here or in helper workers, with the same result */
  function runTask(t) {
    if (t.k === 'moves') { cap = t.cap; return moves(t.f); }
    if (t.k === 'propose') P.phase = t.ph || 0;
    if (t.k === 'propose') return propose(t.y, t.w, t.n, t.must);
    P.coarse = t.c || 1; var f = fitIt(t.m, t.it); P.coarse = 1; return f;
  }
  function* steps() {
  // ----- start models
  say(0.02, 'scanning hyperfine patterns');
  var start = opt.start ? [P.refine(opt.start, { maxIter: 25, lim: lim, tol: 1e-6 })] : [], got;
  if (opt.start) reg(start[0], 'user model');
  if (!opt.start || opt.alsoScan) {
    var T = [{ k: 'propose', y: P.y, w: we.med, n: 16 }]; if (we.min < 0.7 * we.med) T.push({ k: 'propose', y: P.y, w: we.min, n: 12 });
    got = yield { tasks: T };
    T = []; got.forEach(function (l) { l.forEach(function (s) { T.push({ k: 'fit', m: { radicals: [toRad(s)] }, it: 15, how: 'scan' }); }); });
    if (opt.regime === 'powder' || opt.regime === 'auto') { // broad powder starting shapes
      var c = P.dataSpectrum(P.y); [2, 4, 8].forEach(function (k) { var m0 = P.match(c, [], we.med * k / 2); [[1, -2], [-1, 2]].forEach(function (v) { var B = m0.B, wd = we.med * k / 4, t = { radicals: [{ g: [P.gOf(B - v[0] * wd / 2), P.gOf(B - v[1] * wd / 2)], w: Math.max(lim.wMin, we.med * 0.8), nuclei: [], kiv: null }] }; T.push({ k: 'fit', m: t, it: 20, how: 'powder seed' }); if (spins.indexOf('N') >= 0) [[6, 34], [8, 20]].forEach(function (a) { var u = clone(t); u.radicals[0].nuclei = [{ el: 'N', n: 1, A: a.slice() }]; T.push({ k: 'fit', m: u, it: 25, how: 'powder seed' }); }); }); });
    }
    got = yield { tasks: T, each: function (i, n) { say(0.02 + 0.03 * i / n, 'fitting start models'); } };
    got.forEach(function (f, i) { if (sane(f)) start.push(reg(f, T[i].how)); });
  }
  var ne0; function rank(list) { if (!list.length) return list; var u = {}, l = []; list.forEach(function (f) { var k = label(f.model); if (!u[k]) { u[k] = 1; l.push(f); } }); ne0 = neffOf(l.reduce(function (a, b) { return b.rss < a.rss ? b : a; })); return l.sort(function (a, b) { return bic(P, a, ne0) - bic(P, b, ne0); }); }
  var best, round = 0, tag = '';
  /* one ascent from a set of models. perCount: also follow the best models of every number of radicals, not only the overall best */
  function* climb(from0, perCount, maxRounds, frac, only) {
    var seenMv = {}, done = {}, still = 0, top, r = 0;
    function cut(list) { var l = rank(list), b = l.slice(0, opt.beam); if (perCount) for (var n = 1; n <= cap; n++) l.filter(function (f) { return f.model.radicals.length === n; }).slice(0, perCount).forEach(function (f) { if (b.indexOf(f) < 0) b.push(f); }); return b; }
    var beam = cut(from0); top = beam[0]; if (!best || rank([best, top])[0] === top) best = top;
    while (!stop() && r < maxRounds) {
      r++; round++;
      var next = [], cand = 0, all = [];
      var from = beam.filter(function (f) { var k = label(f.model) + '|' + f.rss.toPrecision(5); if (done[k]) return false; done[k] = 1; return true; });
      if (!from.length) break;
      var got = yield { tasks: from.map(function (f) { return { k: 'moves', cap: cap, f: { model: f.model, ev: { res: f.ev.res, c: f.ev.c, cols: f.ev.cols, amp: f.ev.amp } } }; }) };
      got.forEach(function (l, i) { l.forEach(function (mv) { var key = JSON.stringify(mv[0], function (_, v) { return typeof v === 'number' ? +v.toPrecision(3) : v; }); if (seenMv[key]) return; seenMv[key] = 1; if (only && !only(mv[0])) return; all.push([from[i], mv]); }); });
      if (!all.length) break;
      // quick refinement of every neighbour, full refinement of the promising ones
      got = yield { quick: true, tasks: all.map(function (a) { return { k: 'fit', m: a[1][0], it: 6, c: 2.5 }; }), each: function (i, n) { if (i % 10 === 0) say(Math.min(0.97, frac + (r - 1 + i / n) / 9 * (0.97 - frac)), tag + 'round ' + round + ': ' + label(best.model), best); } };
      var quick = []; got.forEach(function (fq, i) { cand++; if (fq.ev.amp.every(function (a) { return a > 0; })) quick.push({ f: fq, how: all[i][1][1] }); });
      if (!quick.length) break;
      var nq = neffOf(quick.reduce(function (a, b) { return b.f.rss < a.f.rss ? b : a; }).f); quick.sort(function (a, b) { return bic(P, a.f, nq) - bic(P, b.f, nq); });
      var pick = quick.slice(0, 14); if (perCount) for (var n = 1; n <= cap; n++) quick.filter(function (q) { return q.f.model.radicals.length === n; }).slice(0, 4).forEach(function (q) { if (pick.indexOf(q) < 0) pick.push(q); });
      got = yield { tasks: pick.map(function (q) { return { k: 'fit', m: q.f.model, it: 40 }; }) };
      got.forEach(function (f, i) { if (!sane(f)) return; next.push(reg(f, pick[i].how)); });
      var prev = top; beam = cut(beam.concat(next)); top = beam[0]; if (rank([best, top])[0] === top) best = top;
      log.push({ round: round, tried: cand, best: label(best.model), r2: 1 - best.rss / P.tss });
      say(Math.min(0.97, frac + r / 9 * (0.97 - frac)), tag + 'round ' + round + ': ' + label(best.model), best);
      still = top === prev ? still + 1 : 0; if (still >= 3) break;
      if (top === prev && r > 1 && beam.every(function (f) { return done[label(f.model) + '|' + f.rss.toPrecision(5)]; })) break;
      if (enough(best) && still >= 1) break;
    }
  }
  /* the fit has reached the noise of the data: nothing systematic is left to explain */
  function enough(f) { if (Math.sqrt(f.rss / P.N) > 1.12 * noise) return false; var m = Math.max(3, Math.min(20, Math.round(Math.min.apply(0, f.model.radicals.map(function (r) { return r.w; })) / P.dx))); return structure(f.ev.res, m) < 1.3; }
  var noise = noiseOf(P.y), restarts = [];
  /* a nitroxide has one nitrogen with a large coupling; further nitrogens couple weakly */
  function nitroxide(m) { return m.radicals.every(function (r) { return r.nuclei.filter(function (n) { return n.el === 'N' && Math.max.apply(0, n.A) >= 4; }).reduce(function (s, n) { return s + n.n; }, 0) === 1; }); }
  yield* climb(start, 0, opt.maxRounds || 14, 0);
  // ----- the first ascent can end in a wrong model: rebuild it from other starting points until nothing better is found
  if (opt.restarts > 0 && spins.indexOf('N') >= 0 && !enough(best) && !stop()) {      // an ascent through nitroxides only; its models compete with all others
    tag = 'nitroxides, '; var S0 = [];
    got = yield { tasks: [{ k: 'propose', y: P.y, w: we.med, n: 24, must: 'N' }, { k: 'propose', y: P.y, w: we.min, n: 16, must: 'N' }] };
    var T1 = []; got.forEach(function (l) { l.forEach(function (s) { var r = toRad(s); if (nitroxide({ radicals: [r] })) T1.push({ k: 'fit', m: { radicals: [r] }, it: 15 }); }); });
    got = yield { tasks: T1 }; got.forEach(function (f) { if (sane(f) && nitroxide(f.model)) S0.push(reg(f, 'nitroxide start')); });
    if (S0.length) { yield* climb(S0, 1, opt.maxRounds || 14, 0.4, nitroxide); restarts.push({ turn: 0, best: label(best.model), r2: 1 - best.rss / P.tss }); }
  }
  function* turns() {
  for (var turn = 1; turn <= opt.restarts && !stop() && !enough(best); turn++) {
    var before = bic(P, best, neffOf(best)), b0 = best, R0 = b0.model.radicals, seeds = [], T2 = []; tag = 'restart ' + turn + ', ';
    // (a) take radicals out of the best model, one or two at a time, and look again at what they leave
    var outs = []; R0.forEach(function (_, q) { outs.push([q]); R0.forEach(function (_, q2) { if (q2 > q && R0.length > 2) outs.push([q, q2]); }); }); if (R0.length > 1) outs.push(R0.map(function (_, q) { return q; }));
    var pr = outs.map(function (o) { var yq = Float64Array.from(b0.ev.res); o.forEach(function (q) { for (var i = 0; i < P.N; i++) yq[i] += b0.ev.c[2 * q] * b0.ev.cols[2 * q][i] + b0.ev.c[2 * q + 1] * b0.ev.cols[2 * q + 1][i]; }); return { k: 'propose', y: yq, w: Math.max(lim.wMin, Math.min.apply(0, R0.map(function (r) { return r.w; }))), n: 14, ph: b0.model.phase || 0, must: turn % 2 === 1 && spins.indexOf('N') >= 0 ? 'N' : null }; });
    got = yield { tasks: pr };
    got.forEach(function (l, i) { var keep = R0.filter(function (_, q) { return outs[i].indexOf(q) < 0; }); l.forEach(function (s) { T2.push({ k: 'fit', m: Object.assign({ radicals: clone(keep).concat([toRad(s)]) }, b0.model.phase === undefined ? {} : { phase: b0.model.phase }), it: 20, how: 'restart' }); }); });
    got = yield { tasks: T2 }; got.forEach(function (f) { if (sane(f)) seeds.push(reg(f, 'restart')); });
    // (b) extend the best smaller models by one more radical, from a longer list of candidates than an ordinary round tries
    var pl = Object.keys(pool).map(function (k) { return pool[k]; }), sm = [];
    for (var c = 1; c < cap; c++) sm = sm.concat(rank(pl.filter(function (f) { return f.model.radicals.length === c; }).slice()).slice(0, turn === 1 ? 1 : 2));
    if (sm.length) {
      got = yield { tasks: sm.map(function (f) { return { k: 'propose', y: f.ev.res, w: Math.max(lim.wMin, Math.min.apply(0, f.model.radicals.map(function (r) { return r.w; }))), n: 24, ph: f.model.phase || 0 }; }) };
      T2 = []; got.forEach(function (l, i) { l.forEach(function (s) { var t = clone(sm[i].model); t.radicals.push(toRad(s)); T2.push({ k: 'fit', m: t, it: 20 }); }); });
      got = yield { tasks: T2 }; got.forEach(function (f) { if (sane(f)) seeds.push(reg(f, 'restart')); });
      pl = Object.keys(pool).map(function (k) { return pool[k]; });
    }
    if (seeds.length) yield* climb(turn === 1 ? seeds : seeds.concat(pl), 2, 10, 0.5);
    var gain = before - bic(P, best, neffOf(best)); restarts.push({ turn: turn, best: label(best.model), r2: 1 - best.rss / P.tss });
    if (best === b0 && turn >= 2) break;
  }
  }
  yield* turns();
  // with a limit of five, the search is repeated with a limit of four, so that a good smaller model is not lost among larger ones
  for (cap = 4; cap < opt.maxRadicals && !stop() && !enough(best); cap++) { tag = 'up to ' + cap + ' radicals, '; yield* climb(Object.keys(pool).map(function (k) { return pool[k]; }).filter(function (f) { return f.model.radicals.length <= cap; }), 1, opt.maxRounds || 14, 0.6); yield* turns(); }
  cap = opt.maxRadicals;
  // ----- Occam step: simplest model whose evidence deficit is below the threshold
  var arr = Object.keys(pool).map(function (k) { return pool[k]; }), lowest = arr.reduce(function (a, b) { return b.rss < a.rss ? b : a; }), ne = neffOf(best);
  arr = arr.map(function (f) { return { fit: f, label: label(f.model), dBIC: 0, bic: bic(P, f, ne), k: countParams(f.model), radicals: f.model.radicals.length, groups: nGroups(f.model), atoms: nAtoms(f.model), aniso: nAniso(f.model), r2: 1 - f.rss / P.tss }; });
  var bmin = Math.min.apply(0, arr.map(function (a) { return a.bic; })); arr.forEach(function (a) { a.dBIC = a.bic - bmin; }); arr.sort(function (a, b) { return a.bic - b.bic; });
  var ok = arr.filter(function (a) { return a.dBIC <= opt.threshold; }).sort(function (a, b) { return a.radicals - b.radicals || a.k - b.k || a.atoms - b.atoms || a.bic - b.bic; });
  var sel = ok[0]; ok.forEach(function (a) { if (a.radicals === ok[0].radicals && a.k === ok[0].k && a.bic < sel.bic) sel = a; });   // same size: best evidence,
  var ok0 = sel.bic; ok.forEach(function (a) { if (a.radicals === sel.radicals && a.k === sel.k && a.bic < ok0 + 2 && (a.atoms < sel.atoms || (a.atoms === sel.atoms && a.groups < sel.groups))) sel = a; });   // near ties: fewest nuclei
  var fin = finish(x, ys, freqHz, sel.fit.model, opt, lim, ym);
  say(1, 'finished', sel.fit);
  fin.ranking = arr.slice(0, 40).map(function (a) { return { label: a.label, radicals: a.radicals, groups: a.groups, atoms: a.atoms, k: a.k, r2: a.r2, dBIC: a.dBIC, selected: a === sel, model: a.fit.model }; });
  fin.log = log; fin.restarts = restarts; fin.noise = noise; fin.atNoise = enough(sel.fit); fin.warning = warning; fin.ms = Date.now() - t0; fin.modelsTried = Object.keys(pool).length; fin.fits = log.reduce(function (s, l) { return s + l.tried; }, 0); fin.searchPoints = P.N; fin.evaluations = P.nfev; fin.neffSearch = ne;
  return fin;
  }
  return { steps: steps, runTask: runTask, stop: stop };
}
/* everything in this thread */
function autoFit(x, y, freqHz, opt) {
  var S = makeSearch(x, y, freqHz, opt), g = S.steps(), r = g.next();
  while (!r.done) { var b = r.value, out = []; for (var i = 0; i < b.tasks.length; i++) { if (i && S.stop()) break; out.push(S.runTask(b.tasks[i])); if (b.each) b.each(i, b.tasks.length); } r = g.next(out); }
  return r.value;
}
/* the same search with helper workers (ports of threads that run serve()); resolves to the same result as autoFit */
function autoFitParallel(x, y, freqHz, opt, ports) {
  if (!ports || !ports.length) return Promise.resolve().then(function () { return autoFit(x, y, freqHz, opt); });
  var o = {}; Object.keys(opt).forEach(function (k) { if (typeof opt[k] !== 'function') o[k] = opt[k]; });
  return new Promise(function (resolve, reject) {
    var S = makeSearch(x, y, freqHz, opt), g = S.steps(), b, out, sent, back, load = ports.map(function () { return 0; });
    function feed(p) { while (load[p] < 2 && sent < b.tasks.length) { load[p]++; ports[p].postMessage({ i: sent, t: b.tasks[sent], quick: !!b.quick }); sent++; } }
    function step(v) { try { var r = g.next(v); if (r.done) { resolve(r.value); return; } b = r.value; if (!b.tasks.length) { step([]); return; } out = new Array(b.tasks.length); sent = back = 0; for (var k = 0; k < 2; k++) ports.forEach(function (_, p) { if (load[p] === k && sent < b.tasks.length) { load[p]++; ports[p].postMessage({ i: sent, t: b.tasks[sent], quick: !!b.quick }); sent++; } }); } catch (e) { reject(e); } }
    ports.forEach(function (port, p) {
      port.onmessage = function (e) { var m = e.data; if (m.err) { reject(new Error(m.err)); return; } load[p]--; out[m.i] = m.r; if (b.each) b.each(back, b.tasks.length); if (++back === b.tasks.length) step(out); else feed(p); };
      port.postMessage({ init: [x, y, freqHz, o] });
    });
    step();
  });
}
/* helper side of autoFitParallel */
function serve(port) {
  var S = null;
  port.onmessage = function (e) {
    var m = e.data; try {
      if (m.init) { S = makeSearch(m.init[0], m.init[1], m.init[2], m.init[3]); return; }
      var r = S.runTask(m.t); if (m.t.k === 'fit') r = { model: r.model, rss: r.rss, iter: r.iter, ev: m.quick ? { rss: r.rss, amp: r.ev.amp, res: r.ev.res } : { rss: r.rss, amp: r.ev.amp, lor: r.ev.lor, res: r.ev.res, c: r.ev.c, cols: r.ev.cols } };
      port.postMessage({ i: m.i, r: r });
    } catch (err) { port.postMessage({ err: String(err && err.stack || err) }); }
  };
}

/* final refinement on the full data, uncertainties, export */
function finish(x, y, freqHz, model, opt, lim, ym) {
  var P = new Problem(x, y, freqHz, opt), f = P.refine(model, { maxIter: 40, lim: lim, tol: 1e-9 }), n = f.desc.length, i, j, tau = corrLength(f.ev.res), neff = Math.max(P.N / tau, 20);
  var JJ = new Float64Array(n * n); for (i = 0; i < n; i++) for (j = 0; j <= i; j++) JJ[i * n + j] = JJ[j * n + i] = dot(f.ev.J[i], f.ev.J[j], P.N);
  var k = countParams(f.model) + P.base.length, s2 = f.rss / P.N * neff / Math.max(1, neff - k), se = [], sc = []; for (i = 0; i < n; i++) sc.push(Math.sqrt(JJ[i * n + i]) || 1);
  for (i = 0; i < n; i++) { var A = JJ.slice(), e = new Float64Array(n); for (var a = 0; a < n; a++) for (var b = 0; b < n; b++) A[a * n + b] /= sc[a] * sc[b]; for (a = 0; a < n; a++) A[a * n + a] += 1e-10; e[i] = 1; var c = cholSolve(A, e, n); se.push(c ? Math.sqrt(Math.max(0, c[i]) * s2 * tau) / sc[i] : NaN); }
  return report(P, f, se, ym || 1, neff);
}
function report(P, f, se, ym, neff) {
  var tot = f.ev.amp.reduce(function (a, b) { return a + b; }, 0) || 1, idx = 0;
  var mx = 0, mn = 0; for (var i = 0; i < P.N; i++) { if (f.ev.fit[i] > mx) mx = f.ev.fit[i]; if (f.ev.fit[i] < mn) mn = f.ev.fit[i]; }
  var rad = f.model.radicals.map(function (r, q) {
    var o = { amount: 100 * f.ev.amp[q] / tot, lor: 100 * f.ev.lor[q], g: r.g.slice(), gErr: [], w: r.w, nuclei: [], kiv: null };
    r.g.forEach(function () { o.gErr.push(se[idx++]); }); o.wErr = se[idx++];
    r.nuclei.forEach(function (n) { var e = []; n.A.forEach(function () { e.push(se[idx++]); }); o.nuclei.push({ el: n.el, I: n.el ? ELEMENTS[n.el][ELEMENTS[n.el].length - 1][0] : n.I, n: n.n, A: n.A.slice(), err: e }); });
    if (r.kiv) o.kiv = { q: r.kiv.q, B: r.kiv.B, C: r.kiv.C, BErr: se[idx++], CErr: se[idx++] };
    return o;
  });
  var base = new Float64Array(P.N), nb = P.base.length, c0 = f.ev.cols.length - nb; for (var b = 0; b < nb; b++) for (i = 0; i < P.N; i++) base[i] += f.ev.c[c0 + b] * P.base[b][i] * ym;
  var comps = f.model.radicals.map(function (r, q) { var v = new Float64Array(P.N); for (var i = 0; i < P.N; i++) v[i] = ym * (f.ev.c[2 * q] * f.ev.cols[2 * q][i] + f.ev.c[2 * q + 1] * f.ev.cols[2 * q + 1][i]); return v; });
  var nz = noiseOf(P.y);
  return { model: f.model, label: label(f.model), radicals: rad, excess: nz > 0 ? Math.sqrt(f.rss / P.N) / nz : NaN, r2: 1 - f.rss / P.tss, nrmsd: Math.sqrt(f.rss / P.N) / (Math.max.apply(0, P.y) - Math.min.apply(0, P.y)), neff: neff, k: countParams(f.model), phase: f.model.phase === undefined ? 0 : f.model.phase * 180 / Math.PI, phaseErr: f.model.phase === undefined ? null : se[idx] * 180 / Math.PI,
    x: P.x, fit: f.ev.fit.map(function (v) { return v * ym; }), residual: f.ev.res.map(function (v) { return v * ym; }), baseline: base, components: comps, iterations: f.iter };
}
/* refine a given model only (no change of structure) */
function refineOnly(x, y, freqHz, model, opt) {
  opt = Object.assign({ baseline: 1 }, opt || {}); var ym = 0, i; for (i = 0; i < y.length; i++) ym = Math.max(ym, Math.abs(y[i])); ym = ym || 1;
  var ys = Array.prototype.map.call(y, function (v) { return v / ym; });
  return finish(x, ys, freqHz, model, opt, opt.lim, ym);
}
/* forward simulation for the page: radicals carry amount (area) and lor (%) */
function simulate(x, freqHz, radicals, opt) {
  var P = new Problem(x, new Float64Array(x.length), freqHz, Object.assign({ baseline: 0 }, opt || {})), out = new Float64Array(P.N); P.phase = (opt && opt.phase || 0) * Math.PI / 180;
  radicals.forEach(function (r) { var s = P.radical({ g: r.g, w: r.w, nuclei: r.nuclei, kiv: r.kiv || null }), l = r.lor === undefined ? 1 : r.lor / 100, v = P.toField([lin(s.L, l * r.amount, s.G, (1 - l) * r.amount, P.K)])[0]; for (var i = 0; i < P.N; i++) out[i] += v[i]; });
  return out;
}

/* ---------- exchange with the visualEPR text format ---------- */
function toVisual(rep) {
  return rep.radicals.map(function (r) {
    var o = { percent: +r.amount.toFixed(2), g: r.g.length === 1 ? r.g[0].toFixed(6) : r.g.map(function (v) { return v.toFixed(6); }), equiv: [], hfc: [], spin: [], lor: r.lor.toFixed(1), width: r.w.toFixed(4) };
    var el = []; r.nuclei.forEach(function (n) { o.equiv.push(String(n.n)); o.hfc.push(n.A.length === 1 ? n.A[0].toFixed(4) : n.A.map(function (v) { return v.toFixed(4); })); o.spin.push(String(n.I)); el.push(n.el || ''); });
    o.element = el; if (r.kiv) o.kivelson = { nucleus: r.kiv.q, B: +r.kiv.B.toFixed(4), C: +r.kiv.C.toFixed(4) };
    return o;
  });
}
function fromVisual(arr) {
  var guess = { '0.5': 'H', '1': 'N' };
  return arr.map(function (r) {
    var num = function (v) { return Array.isArray(v) ? v.map(Number) : [Number(v)]; };
    return { amount: Number(r.percent), lor: Number(r.lor), w: Number(r.width), g: num(r.g), kiv: r.kivelson ? { q: r.kivelson.nucleus, B: Number(r.kivelson.B), C: Number(r.kivelson.C) } : null,
      nuclei: r.hfc.map(function (a, j) { var el = r.element && r.element[j]; el = el === undefined || el === '' ? guess[String(Number(r.spin[j]))] : el; var n = { n: Number(r.equiv[j]), I: Number(r.spin[j]), A: num(a) }; if (el && ELEMENTS[el]) n.el = el; return n; }) };
  });
}

return { autoFit: autoFit, autoFitParallel: autoFitParallel, serve: serve, refineOnly: refineOnly, simulate: simulate, Problem: Problem, label: label, toVisual: toVisual, fromVisual: fromVisual, ELEMENTS: ELEMENTS, descriptors: descriptors, getP: getP, setP: setP, clone: clone, corrLength: corrLength, estimateWidth: estimateWidth, version: '1.2.0' };
});
