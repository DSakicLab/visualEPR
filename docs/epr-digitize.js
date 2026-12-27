/* epr-digitize.js - reads an EPR spectrum from a picture of a plot.
   Works on plain RGBA pixels, in the browser and in Node.js.
   The curve is not averaged per pixel column, because this would cut the tips of narrow lines. The upper and the lower edge of the
   drawn line are followed separately, the pen width is removed from both, and the edge that is not hidden by a neighboring flank is used. */
(function (root, make) { if (typeof module === 'object' && module.exports) module.exports = make(); else root.EPRdigit = make(); })(this, function () {
'use strict';
var HMU = 6.626069e-34 / 9.274010e-28;                               // h / Bohr magneton, G / Hz, as in visualEPR

function px(img, x, y) { var i = 4 * (y * img.width + x), a = img.data[i + 3] / 255, d = img.data; return [255 + a * (d[i] - 255), 255 + a * (d[i + 1] - 255), 255 + a * (d[i + 2] - 255)]; }
function dist(a, b) { return Math.sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2])); }
function hex(c) { return '#' + c.map(function (v) { return ('0' + Math.round(Math.max(0, Math.min(255, v))).toString(16)).slice(-2); }).join(''); }
function rgb(h) { if (Array.isArray(h)) return h; var m = /^#?([0-9a-f]{6})$/i.exec(String(h).trim()); if (!m) throw new Error('Color must look like #1f77b4'); var n = parseInt(m[1], 16); return [n >> 16, n >> 8 & 255, n & 255]; }
function clampBox(img, b) {
  b = b || { left: 0, top: 0, right: img.width - 1, bottom: img.height - 1 };
  var o = { left: Math.max(0, Math.round(Math.min(b.left, b.right))), right: Math.min(img.width - 1, Math.round(Math.max(b.left, b.right))), top: Math.max(0, Math.round(Math.min(b.top, b.bottom))), bottom: Math.min(img.height - 1, Math.round(Math.max(b.top, b.bottom))) };
  if (!(o.right - o.left > 9 && o.bottom - o.top > 9)) throw new Error('The plot area is too small.'); return o;
}
/* most frequent color of an area */
function background(img, box) {
  box = clampBox(img, box); var H = {}, best = 0, k = 0, sx = Math.max(1, Math.floor((box.right - box.left) / 300)), sy = Math.max(1, Math.floor((box.bottom - box.top) / 300));
  for (var y = box.top; y <= box.bottom; y += sy) for (var x = box.left; x <= box.right; x += sx) { var c = px(img, x, y), q = (c[0] >> 3) << 10 | (c[1] >> 3) << 5 | c[2] >> 3, h = H[q] || (H[q] = [0, 0, 0, 0]); h[0]++; h[1] += c[0]; h[2] += c[1]; h[3] += c[2]; if (h[0] > best) { best = h[0]; k = q; } }
  var b = H[k]; return [b[1] / b[0], b[2] / b[0], b[3] / b[0]];
}
/* plot frame: the outermost long, straight, neutral lines */
function findFrame(img) {
  var W = img.width, H = img.height, bg = background(img), dark = new Uint8Array(W * H), x, y, c;
  for (y = 0; y < H; y++) for (x = 0; x < W; x++) { c = px(img, x, y); if (dist(c, bg) > 90 && Math.max(c[0], c[1], c[2]) - Math.min(c[0], c[1], c[2]) < 60) dark[y * W + x] = 1; }
  var run = function (n, at) { var best = [0, 0, 0], s = -1, miss = 0, i; for (i = 0; i <= n; i++) { if (i < n && at(i)) { if (s < 0) s = i; miss = 0; } else if (s >= 0 && (i === n || ++miss > 1)) { var e = i - miss; if (i === n) e = n - 1 - miss; if (e - s + 1 > best[0]) best = [e - s + 1, s, e]; s = -1; miss = 0; } } return best; };
  var rows = [], cols = [], r; for (y = 0; y < H; y++) { r = run(W, function (i) { return dark[y * W + i]; }); if (r[0] > .45 * W) rows.push([y, r[1], r[2]]); }
  for (x = 0; x < W; x++) { r = run(H, function (i) { return dark[i * W + x]; }); if (r[0] > .45 * H) cols.push([x, r[1], r[2]]); }
  var group = function (L) { var g = []; L.forEach(function (q) { var l = g[g.length - 1]; if (l && q[0] - l.b <= 1) { l.b = q[0]; l.s = Math.min(l.s, q[1]); l.e = Math.max(l.e, q[2]); } else g.push({ a: q[0], b: q[0], s: q[1], e: q[2] }); }); return g.filter(function (q) { return q.b - q.a < 12; }); };
  rows = group(rows); cols = group(cols); var box = null, axis = null;
  if (rows.length) { axis = rows[rows.length - 1]; box = { left: axis.s, right: axis.e, top: rows.length > 1 ? rows[0].b + 1 : cols.length ? cols[0].s : 0, bottom: axis.a - 1 }; }
  if (cols.length) { if (!box) box = { left: 0, right: W - 1, top: cols[0].s, bottom: cols[0].e }; box.left = cols[0].b + 1; if (cols.length > 1) box.right = cols[cols.length - 1].a - 1; }
  if (!box || box.right - box.left < 30 || box.bottom - box.top < 30) {   // no frame: everything that is drawn
    var a = W, b = 0, t = H, u = 0; for (y = 0; y < H; y++) for (x = 0; x < W; x++) if (dist(px(img, x, y), bg) > 60) { if (x < a) a = x; if (x > b) b = x; if (y < t) t = y; if (y > u) u = y; }
    if (b - a < 30 || u - t < 30) { a = 0; b = W - 1; t = 0; u = H - 1; } return { box: { left: a, right: b, top: t, bottom: u }, found: false, ticks: [] };
  }
  return { box: box, found: true, ticks: axis ? ticks(img, dark, axis, box) : [], axisRow: axis ? (axis.a + axis.b) / 2 : null };
}
/* tick marks of the field axis: short lines that start at the axis, below or above it */
function ticks(img, dark, axis, box) {
  var W = img.width, H = img.height, side = function (dir) {
    var len = [], x, k, y0 = dir > 0 ? axis.b + 1 : axis.a - 1, lim = Math.max(8, Math.round(H * .05)); for (x = Math.max(0, axis.s - 2); x <= Math.min(W - 1, axis.e + 2); x++) { for (k = 0; k < lim; k++) { var y = y0 + dir * k; if (y < 0 || y >= H || !dark[y * W + x]) break; } len.push(k >= lim ? 0 : k); }
    var T = [], s = -1, i; for (i = 0; i <= len.length; i++) { if (i < len.length && len[i] >= 3) { if (s < 0) s = i; } else if (s >= 0) { var m = 0, j; for (j = s; j < i; j++) m = Math.max(m, len[j]); if (i - s <= 6) T.push({ x: Math.max(0, axis.s - 2) + (s + i - 1) / 2, length: m }); s = -1; } } return T;
  };
  var a = side(1), b = side(-1), T = a.length >= 2 ? a : b; if (T.length < 2) return [];
  var L = Math.max.apply(null, T.map(function (t) { return t.length; })); T.forEach(function (t) { t.major = t.length > .8 * L; }); return T;
}
/* colors of the drawn curves, most frequent first */
function colors(img, box) {
  box = clampBox(img, box); var bg = background(img, box), C = [], x, y, c;
  for (y = box.top + 1; y < box.bottom; y++) for (x = box.left + 1; x < box.right; x++) {
    c = px(img, x, y); var d = dist(c, bg); if (d < 70) continue; if (dist(px(img, x, y - 1), bg) > d + 8 || dist(px(img, x, y + 1), bg) > d + 8 || dist(px(img, x - 1, y), bg) > d + 8 || dist(px(img, x + 1, y), bg) > d + 8) continue;   // edges of a line are paler than its core
    for (var k = 0; k < C.length; k++) if (dist(C[k].c, c) < 48) break; if (k === C.length) { if (C.length > 40) continue; C.push({ c: c.slice(), n: 0, cols: {} }); }
    var q = C[k]; q.n++; q.cols[x] = 1; for (var i = 0; i < 3; i++) q.c[i] += (c[i] - q.c[i]) / Math.min(q.n, 400);
  }
  var w = box.right - box.left; return C.map(function (q) { return { color: hex(q.c), share: Object.keys(q.cols).length / w, pixels: q.n }; }).filter(function (q) { return q.share > .15; }).sort(function (a, b) { return b.share - a.share || b.pixels - a.pixels; }).slice(0, 8);
}
/* share of the curve color in every pixel, 0 to 1 */
function coverage(img, box, color, tol, skip) {
  var bg = background(img, box), v = [color[0] - bg[0], color[1] - bg[1], color[2] - bg[2]], n = v[0] * v[0] + v[1] * v[1] + v[2] * v[2], w = box.right - box.left + 1, h = box.bottom - box.top + 1, M = new Float32Array(w * h), lim = tol * 255;
  if (n < 900) throw new Error('The chosen color is too close to the background.');
  for (var y = 0; y < h; y++) for (var x = 0; x < w; x++) {
    if (skip && skip.some(function (s) { return x + box.left >= s.left && x + box.left <= s.right && y + box.top >= s.top && y + box.top <= s.bottom; })) continue;
    var c = px(img, x + box.left, y + box.top), u = [c[0] - bg[0], c[1] - bg[1], c[2] - bg[2]], a = (u[0] * v[0] + u[1] * v[1] + u[2] * v[2]) / n, r = Math.sqrt(Math.pow(u[0] - a * v[0], 2) + Math.pow(u[1] - a * v[1], 2) + Math.pow(u[2] - a * v[2], 2));
    if (a > .08 && r < lim && (a < 1.6 || Math.sqrt(n) > 300)) M[y * w + x] = Math.min(1, a);
  }
  return { M: M, w: w, h: h };
}
/* vertical pieces of the line in every column, with edges finer than a pixel */
function pieces(cov) {
  var out = [], M = cov.M, w = cov.w, h = cov.h;
  for (var x = 0; x < w; x++) { var L = [], s = -1, y; for (y = 0; y <= h; y++) { var on = y < h && M[y * w + x] >= .5; if (on && s < 0) s = y; if (!on && s >= 0) { var e = y - 1, t = s > 0 ? M[(s - 1) * w + x] : 0, b = y < h ? M[y * w + x] : 0; L.push([s - t, e + 1 + b]); s = -1; } } out.push(L); }
  return out;                                                        // [upper edge, lower edge] in pixels from the top of the box
}
/* the chain of pieces that belongs to one continuous curve */
function follow(P) {
  var w = P.length, S = [], LOOK = 60, x, i, best = null;
  for (x = 0; x < w; x++) S.push(P[x].map(function (p) {
    var o = { p: p, cost: 2.5 * x, from: null }; for (var b = x - 1; b >= Math.max(0, x - LOOK); b--) { var skip = x - b - 1; S[b].forEach(function (q) { var g = Math.max(0, p[0] - q.p[1], q.p[0] - p[1]), c = q.cost + 2.5 * skip + g * (skip ? .6 : 1); if (c < o.cost) { o.cost = c; o.from = [b, q]; } }); }
    return o;
  }));
  for (x = 0; x < w; x++) S[x].forEach(function (o) { var c = o.cost + 2.5 * (w - 1 - x); if (!best || c < best.c) best = { c: c, x: x, o: o }; });
  if (!best) return null; var R = []; x = best.x; i = best.o; while (i) { R.push([x, i.p[0], i.p[1]]); if (!i.from) break; x = i.from[0]; i = i.from[1]; } return R.reverse();
}
/* thickness of the drawn line: the shorter one of the vertical and the horizontal extent, over all pixels of the curve */
function penWidth(cov, R) {
  var M = cov.M, w = cov.w, h = cov.h, T = [], sum = function (x, y, dx, dy) { var s = 0; x += dx; y += dy; while (x >= 0 && x < w && y >= 0 && y < h) { var v = M[y * w + x]; if (v < .08) break; s += v; if (s > 60) break; x += dx; y += dy; } return s; };
  R.forEach(function (q) { var a = Math.max(0, Math.round(q[1])), b = Math.min(h - 1, Math.round(q[2]) - 1), st = Math.max(1, Math.floor((b - a) / 12)); for (var y = a; y <= b; y += st) { var c = M[y * w + q[0]]; if (c < .5) continue; T.push(c + Math.min(sum(q[0], y, 1, 0) + sum(q[0], y, -1, 0), sum(q[0], y, 0, 1) + sum(q[0], y, 0, -1))); } });
  T.sort(function (p, q) { return p - q; }); return T.length ? Math.max(1, T[Math.floor(.25 * T.length)]) : 1;
}
function interp(X, Y, x) { var n = X.length, a = 0, b = n - 1; if (x <= X[0]) return Y[0]; if (x >= X[b]) return Y[b]; while (b - a > 1) { var m = a + b >> 1; if (X[m] <= x) a = m; else b = m; } return Y[a] + (Y[b] - Y[a]) * (x - X[a]) / (X[b] - X[a]); }

/* curve in pixels: y for every column of the plot area
   opt: box, color, tolerance (0.02 to 0.5), skip [boxes to ignore] */
function curve(img, opt) {
  opt = opt || {}; var box = clampBox(img, opt.box), cov = coverage(img, box, rgb(opt.color || '#000000'), opt.tolerance || .22, opt.skip), R = follow(pieces(cov)), i, k;
  if (!R || R.length < 20) throw new Error('No curve of this color was found in the plot area.');
  var a = R[0][0], b = R[R.length - 1][0], n = b - a + 1, U = new Float64Array(n), L = new Float64Array(n), xs = R.map(function (q) { return q[0]; }), us = R.map(function (q) { return q[1]; }), ls = R.map(function (q) { return q[2]; });
  for (i = 0; i < n; i++) { U[i] = interp(xs, us, a + i); L[i] = interp(xs, ls, a + i); }
  var pen = penWidth(cov, R), r = pen / 2, m = Math.floor(r);
  // remove a round pen from both edges (pixels grow downwards: the upper edge is the smaller number)
  var fu = new Float64Array(n), fl = new Float64Array(n);
  for (i = 0; i < n; i++) { var hi = -Infinity, lo = Infinity; for (k = -m; k <= m; k++) { var j = i + k, s = Math.sqrt(Math.max(0, r * r - k * k)); if (j < 0 || j >= n) continue; hi = Math.max(hi, U[j] + s); lo = Math.min(lo, L[j] - s); } if (hi > lo) hi = lo = (hi + lo) / 2; fu[i] = hi; fl[i] = lo; }
  // turning points: maxima are read from the upper edge, minima from the lower edge
  var E = [], up = null, pa = 0, pb = 0, D = Math.max(1.5, .6 * pen);
  for (i = 1; i < n; i++) { if (fu[i] < fu[pa]) pa = i; if (fl[i] > fl[pb]) pb = i; if (up !== false && fl[i] - fu[pa] > D && i > pa) { E.push([pa, 1]); up = false; pb = i; } else if (up !== true && fl[pb] - fu[i] > D && i > pb) { E.push([pb, -1]); up = true; pa = i; } }
  E.push([n - 1, up === false ? -1 : 1]); if (E[0][0] > 0) E.unshift([0, -E[0][1]]);
  var y = new Float64Array(n), at = function (F, x) { x = Math.max(0, Math.min(n - 1, x)); var c = Math.floor(x), f = x - c; return c + 1 < n ? F[c] * (1 - f) + F[c + 1] * f : F[c]; };
  for (k = 0; k + 1 < E.length; k++) {
    var p = E[k], q = E[k + 1], fall = p[1] === 1, top = fall ? fu[p[0]] : fu[q[0]], bot = fall ? fl[q[0]] : fl[p[0]], half = fall ? .5 : -.5;
    for (i = p[0]; i <= q[0]; i++) { var hu = at(fu, i + half), hl = at(fl, i - half), v = (hu + hl) / 2; for (var it = 0; it < 6; it++) { var t = bot - top > .5 ? Math.max(0, Math.min(1, (v - top) / (bot - top))) : .5; v = hu * (1 - t) + hl * t; } y[i] = i === p[0] ? (p[1] === 1 ? fu[i] : fl[i]) : i === q[0] ? (q[1] === 1 ? fu[i] : fl[i]) : v; }
  }
  // narrowest line, as distance between neighboring turning points
  var span = Math.max.apply(null, Array.from(y)) - Math.min.apply(null, Array.from(y)), w = []; for (k = 0; k + 1 < E.length; k++) if (Math.abs(y[E[k + 1][0]] - y[E[k][0]]) > .1 * span) w.push(E[k + 1][0] - E[k][0]);
  var X = new Float64Array(n); for (i = 0; i < n; i++) X[i] = box.left + a + i + .5; for (i = 0; i < n; i++) y[i] += box.top;
  return { x: X, y: y, pen: pen, missing: 1 - R.length / n, heightPx: span, narrowestPx: w.length ? Math.min.apply(null, w) : null, box: box };
}
/* field axis from two known points; unit: G, mT, T or g */
function fieldAxis(cal, freqGHz) {
  var p = cal.x1, q = cal.x2, a = Number(cal.v1), b = Number(cal.v2), u = cal.unit || 'G'; if (!isFinite(p) || !isFinite(q) || Math.abs(p - q) < 5) throw new Error('The two points on the field axis must be at least 5 pixels apart.'); if (!isFinite(a) || !isFinite(b) || a === b) throw new Error('Enter two different values for the field axis.');
  var k = { G: 1, mT: 10, T: 1e4 }[u]; if (!k && u !== 'g') throw new Error('Unit must be G, mT, T or g.'); if (u === 'g' && !(freqGHz > 0)) throw new Error('A g axis needs the microwave frequency.');
  return function (x) { var v = a + (b - a) * (x - p) / (q - p); return u === 'g' ? HMU * freqGHz * 1e9 / v : v * k; };
}
/* complete digitization; the result is a uniform grid in gauss
   opt: box, color, tolerance, skip, axis { x1, v1, x2, v2, unit }, freqGHz, points, invert, yAxis { y1, v1, y2, v2 } */
function digitize(img, opt) {
  var c = curve(img, opt), F = fieldAxis(opt.axis || {}, opt.freqGHz), n = c.x.length, P = [], i, warn = [];
  var Y = opt.yAxis && isFinite(opt.yAxis.y1) ? function (y) { var a = opt.yAxis; return a.v1 + (a.v2 - a.v1) * (y - a.y1) / (a.y2 - a.y1); } : function (y) { return -y; };
  for (i = 0; i < n; i++) P.push([F(c.x[i]), Y(c.y[i]) * (opt.invert ? -1 : 1)]); P.sort(function (a, b) { return a[0] - b[0]; });
  if (!(P[0][0] > 0)) throw new Error('The field values are not positive. Check the two points on the axis.');
  var X = P.map(function (p) { return p[0]; }), V = P.map(function (p) { return p[1]; }), N = Math.max(256, Math.min(4096, Math.round(opt.points || 1024))), x = new Array(N), y = new Array(N), dx = (X[n - 1] - X[0]) / (N - 1), z;
  for (i = 0; i < N; i++) { x[i] = X[0] + i * dx; y[i] = interp(X, V, x[i]); }
  if (!opt.yAxis) { z = V.slice(0, Math.max(3, n * .03 | 0)).concat(V.slice(-Math.max(3, n * .03 | 0))).sort(function (a, b) { return a - b; }); z = z[z.length >> 1]; var m = Math.max.apply(null, y.map(function (v) { return Math.abs(v - z); })) || 1; y = y.map(function (v) { return (v - z) / m; }); }
  var gpp = (X[n - 1] - X[0]) / (n - 1);
  if (n < 400) warn.push('The curve covers only ' + n + ' pixels in width. Use a larger picture if you can.');
  if (c.heightPx < 150) warn.push('The curve is only ' + Math.round(c.heightPx) + ' pixels high. Weak lines will be lost.');
  if (c.narrowestPx !== null && c.narrowestPx < Math.max(4, 1.5 * c.pen)) warn.push('The narrowest line is ' + c.narrowestPx + ' pixels wide and the drawn line is ' + c.pen.toFixed(1) + ' pixels thick. Linewidths and heights of such lines are uncertain.');
  if (c.missing > .03) warn.push(Math.round(100 * c.missing) + '% of the curve was hidden or interrupted and was interpolated.');
  return { x: x, y: y, gaussPerPixel: gpp, readingErrorPercent: 50 / c.heightPx, pen: c.pen, widthPx: n, heightPx: c.heightPx, narrowestPx: c.narrowestPx, missing: c.missing, warnings: warn, curve: c };
}
return { findFrame: findFrame, colors: colors, background: background, curve: curve, digitize: digitize, fieldAxis: fieldAxis, hex: hex, rgb: rgb, pixel: px, version: '1.0.0' };
});
