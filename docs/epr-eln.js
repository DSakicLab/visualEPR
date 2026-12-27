/* epr-eln.js - saves an EPR analysis for electronic laboratory notebooks and reads it back.
   .eln   archive of The ELN Consortium (specification 1.2+20260923, RO-Crate 1.2), for eLabFTW, Kadi4Mat, RSpace and others
   .html  one page with figure and tables, for notebooks without .eln import
   .ipynb Jupyter notebook with the data and a plotting cell
   Works in the browser and in Node.js, without packages. Nothing is sent anywhere. */
(function (root, make) { if (typeof module === 'object' && module.exports) module.exports = make(); else root.EPReln = make(); })(this, function () {
'use strict';
var SITE = 'https://dsakiclab.github.io/visualEPR/', REPO = 'https://github.com/DSakicLab/visualEPR';
function utf8(s) { return new TextEncoder().encode(s); }
function esc(s) { return String(s === undefined || s === null ? '' : s).replace(/[&<>"']/g, function (c) { return { '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]; }); }
function safe(s, d) { s = String(s || '').normalize('NFKD').replace(/[\u0300-\u036f]/g, '').replace(/đ/g, 'd').replace(/Đ/g, 'D').replace(/[^A-Za-z0-9._-]+/g, '_').replace(/^[._]+|[._]+$/g, '').slice(0, 80); return s || d; }
function fix(v, d) { return typeof v === 'number' && isFinite(v) ? v.toFixed(d) : '–'; }

/* ---------- checksums ---------- */
var CRC = null;
function crc32(b) { if (!CRC) { CRC = new Uint32Array(256); for (var n = 0; n < 256; n++) { var c = n; for (var k = 0; k < 8; k++) c = c & 1 ? 0xedb88320 ^ c >>> 1 : c >>> 1; CRC[n] = c >>> 0; } } var r = 0xffffffff; for (var i = 0; i < b.length; i++) r = CRC[(r ^ b[i]) & 255] ^ r >>> 8; return (r ^ 0xffffffff) >>> 0; }
function sha256(b) {                                                 // own version, because crypto.subtle is missing on pages opened from a folder
  var K = sha256.K, H = [0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19], i, j;
  if (!K) { K = sha256.K = []; for (i = 2; K.length < 64; i++) { for (j = 2; j * j <= i && i % j; j++); if (j * j > i) { var f = Math.pow(i, 1 / 3); K.push((f - Math.floor(f)) * 4294967296 | 0); } } }
  var n = b.length, L = ((n + 8 >> 6) + 1) * 64, m = new Uint8Array(L), v = new DataView(m.buffer), w = new Int32Array(64); m.set(b); m[n] = 128; v.setUint32(L - 8, Math.floor(n / 536870912)); v.setUint32(L - 4, n << 3 >>> 0);
  var R = function (x, k) { return x >>> k | x << 32 - k; };
  for (var o = 0; o < L; o += 64) {
    for (i = 0; i < 16; i++) w[i] = v.getInt32(o + 4 * i); for (; i < 64; i++) w[i] = (R(w[i - 2], 17) ^ R(w[i - 2], 19) ^ w[i - 2] >>> 10) + w[i - 7] + (R(w[i - 15], 7) ^ R(w[i - 15], 18) ^ w[i - 15] >>> 3) + w[i - 16] | 0;
    var h = H.slice(); for (i = 0; i < 64; i++) { var t = h[7] + (R(h[4], 6) ^ R(h[4], 11) ^ R(h[4], 25)) + (h[4] & h[5] ^ ~h[4] & h[6]) + K[i] + w[i] | 0, u = (R(h[0], 2) ^ R(h[0], 13) ^ R(h[0], 22)) + (h[0] & h[1] ^ h[0] & h[2] ^ h[1] & h[2]) | 0; h = [t + u | 0, h[0], h[1], h[2], h[3] + t | 0, h[4], h[5], h[6]]; }
    for (i = 0; i < 8; i++) H[i] = H[i] + h[i] | 0;
  }
  return H.map(function (x) { return ('0000000' + (x >>> 0).toString(16)).slice(-8); }).join('');
}

/* ---------- ZIP, stored without compression ---------- */
function zip(files, date) {
  var d = date || new Date(), tm = d.getHours() << 11 | d.getMinutes() << 5 | d.getSeconds() >> 1, dt = Math.max(0, d.getFullYear() - 1980) << 9 | d.getMonth() + 1 << 5 | d.getDate(), P = [], C = [], off = 0;
  files.forEach(function (f) {
    var nm = utf8(f.name), c = crc32(f.bytes), h = new DataView(new ArrayBuffer(30)), q = new DataView(new ArrayBuffer(46)); h.setUint32(0, 0x04034b50, true); q.setUint32(0, 0x02014b50, true); q.setUint16(4, 20, true);
    [[h, 4], [q, 6]].forEach(function (z) { var v = z[0], o = z[1]; v.setUint16(o, 20, true); v.setUint16(o + 2, 0x800, true); v.setUint16(o + 4, 0, true); v.setUint16(o + 6, tm, true); v.setUint16(o + 8, dt, true); v.setUint32(o + 10, c, true); v.setUint32(o + 14, f.bytes.length, true); v.setUint32(o + 18, f.bytes.length, true); v.setUint16(o + 22, nm.length, true); });
    q.setUint32(42, off, true); P.push(new Uint8Array(h.buffer), nm, f.bytes); C.push(new Uint8Array(q.buffer), nm); off += 30 + nm.length + f.bytes.length;
  });
  var cs = C.reduce(function (s, a) { return s + a.length; }, 0), e = new DataView(new ArrayBuffer(22)); e.setUint32(0, 0x06054b50, true); e.setUint16(8, files.length, true); e.setUint16(10, files.length, true); e.setUint32(12, cs, true); e.setUint32(16, off, true);
  var all = P.concat(C, [new Uint8Array(e.buffer)]), out = new Uint8Array(off + cs + 22), p = 0; all.forEach(function (a) { out.set(a, p); p += a.length; }); return out;
}
async function inflate(b, size) {
  var s = new Blob([b]).stream().pipeThrough(new DecompressionStream('deflate-raw')).getReader(), out = [], n = 0, r; while (!(r = await s.read()).done) { n += r.value.length; if (n > size) throw new Error('The archive is damaged.'); out.push(r.value); }
  var a = new Uint8Array(n), p = 0; out.forEach(function (q) { a.set(q, p); p += q.length; }); return a;
}
async function unzip(b) {
  var LIMIT = 300e6, v = new DataView(b.buffer, b.byteOffset, b.byteLength), e = b.length - 22, F = [], tot = 0; while (e >= 0 && v.getUint32(e, true) !== 0x06054b50) e--; if (e < 0) throw new Error('This is not a ZIP archive.');
  var n = v.getUint16(e + 10, true), p = v.getUint32(e + 16, true);
  for (var i = 0; i < n; i++) {
    if (v.getUint32(p, true) !== 0x02014b50) throw new Error('The archive is damaged.');
    var flag = v.getUint16(p + 8, true), m = v.getUint16(p + 10, true), cs = v.getUint32(p + 20, true), us = v.getUint32(p + 24, true), nl = v.getUint16(p + 28, true), o = v.getUint32(p + 42, true), name = new TextDecoder().decode(b.subarray(p + 46, p + 46 + nl)); p += 46 + nl + v.getUint16(p + 30, true) + v.getUint16(p + 32, true);
    if (/\/$/.test(name)) continue; if (flag & 1) throw new Error('The archive is encrypted.'); if (m !== 0 && m !== 8) throw new Error('Unknown compression in the archive.'); tot += us; if (tot > LIMIT) throw new Error('The archive is larger than 300 MB.');
    var s = o + 30 + v.getUint16(o + 26, true) + v.getUint16(o + 28, true), d = b.subarray(s, s + cs); F.push({ name: name, bytes: m ? await inflate(d, us) : d.slice() });
  }
  return F;
}

/* ---------- content ---------- */
/* entry: { title, author {name, orcid, affiliation}, date, tags [], sample, notes, license, spectrum { name, x, y, freqGHz, modG, origin },
            fit { r2, misfitPercent, misfitOverNoise, phase, phaseErr, radicals [engine format], settings, engine, automatic, curves {fit, residual, baseline, components} }, simulation [text input], figure Uint8Array (PNG), files [{name, bytes, type, description}] } */
function csv(e) {
  var s = e.spectrum, f = e.fit && e.fit.curves, h = ['field_G', 'intensity'], n = s.x.length, g = f && f.fit && f.fit.length === n; if (g) { h.push('fit', 'residual', 'baseline'); (f.components || []).forEach(function (_, i) { h.push('radical_' + (i + 1)); }); }
  var L = [h.join(',')]; for (var i = 0; i < n; i++) { var r = [+Number(s.x[i]).toFixed(5), +Number(s.y[i]).toPrecision(9)]; if (g) { r.push(+f.fit[i].toPrecision(7), +f.residual[i].toPrecision(7), +f.baseline[i].toPrecision(7)); (f.components || []).forEach(function (c) { r.push(+c[i].toPrecision(7)); }); } L.push(r.join(',')); } return L.join('\n') + '\n';
}
function rows(fit) {
  var pm = function (v, s, d) { return fix(v, d) + (isFinite(s) && s !== null ? ' ± ' + fix(Math.max(s, Math.pow(10, -d)), d) : ''); };
  return (fit.radicals || []).map(function (q, i) { return [String(i + 1), fix(q.amount, 1), q.g.map(function (g, k) { return pm(g, q.gErr && q.gErr[k], 5); }).join('; '), q.nuclei.map(function (n) { return (n.n > 1 ? n.n + ' × ' : '') + (n.el || 'I = ' + n.I) + ': ' + n.A.map(function (a, k) { return pm(a, n.err && n.err[k], 3); }).join('; '); }).join(', ') || '–', pm(q.w, q.wErr, 3), fix(q.lor, 0), q.kiv ? 'B ' + fix(q.kiv.B, 3) + ', C ' + fix(q.kiv.C, 3) : '']; });
}
/* author and license as text, because notebooks assign an imported entry to the user who imports it */
function credit(e, noAuthor) {
  var A = e.author || {}, o = /(\d{4}-\d{4}-\d{4}-\d{3}[\dX])/.exec(String(A.orcid || '')), t = [], link = function (u, n) { return '<a href="' + esc(u) + '">' + esc(n) + '</a>'; };
  if (A.name && !noAuthor) t.push('<strong>Author:</strong> ' + esc([A.name, A.affiliation].filter(Boolean).join(', ')) + (o ? ', ORCID ' + link('https://orcid.org/' + o[1], o[1]) : ''));
  if (e.license) t.push('<strong>License:</strong> ' + link(e.license.url, e.license.name)); return t.length ? '<p>' + t.join('<br>') + '</p>' : '';
}
function body(e, withFigure, noAuthor) {
  var s = e.spectrum, f = e.fit, t = '', T = function (h, R) { return '<table border="1" cellpadding="4" style="border-collapse:collapse"><thead><tr>' + h.map(function (c) { return '<th>' + c + '</th>'; }).join('') + '</tr></thead><tbody>' + R.map(function (r) { return '<tr>' + r.map(function (c) { return '<td>' + esc(c) + '</td>'; }).join('') + '</tr>'; }).join('') + '</tbody></table>'; };
  t += credit(e, noAuthor); if (e.sample) t += '<h2>Sample</h2><p>' + esc(e.sample).replace(/\n/g, '<br>') + '</p>'; if (e.notes) t += '<h2>Notes</h2><p>' + esc(e.notes).replace(/\n/g, '<br>') + '</p>'; if (withFigure) t += withFigure;
  t += '<h2>Spectrum</h2>' + T(['Quantity', 'Value'], [['Name', s.name], ['Microwave frequency', s.freqGHz ? fix(s.freqGHz, 6) + ' GHz' : 'not given'], ['Modulation amplitude', s.modG ? s.modG + ' G' : 'not given'], ['Field range', fix(+s.x[0], 2) + ' to ' + fix(+s.x[s.x.length - 1], 2) + ' G'], ['Points', s.x.length]].concat(s.origin ? [['Origin', s.origin]] : []));
  if (f) {
    t += '<h2>' + (f.automatic ? 'Automatic fit' : 'Fit') + '</h2><p>R² = ' + fix(f.r2, 5) + ', misfit ' + fix(f.misfitPercent, 2) + '% of the spectrum height' + (f.misfitOverNoise ? ', ' + fix(f.misfitOverNoise, 2) + ' times the noise' : '') + (f.phase ? '. Phase error ' + fix(f.phase, 1) + '°' : '') + '.</p>' + T(['Radical', 'Amount (%)', '<i>g</i>', 'Hyperfine couplings (G)', 'Linewidth (G)', 'Lorentzian (%)', 'Width law (G)'], rows(f));
    t += '<p>Uncertainties are statistical. The field may contain an offset, which shifts all <i>g</i> values. The fit describes the spectrum and does not identify the radicals.</p>';
  }
  return t + '<p>Made with visualEPR ' + esc(e.program || '') + ', <a href="' + SITE + '">' + SITE + '</a></p>';
}
function props(e) {
  var s = e.spectrum, P = [], add = function (id, name, v, u) { if (v === undefined || v === null || v === '' || typeof v === 'number' && !isFinite(v)) return; var o = { '@id': '#' + id, '@type': 'PropertyValue', propertyID: id, name: name, value: v }; if (u) o.unitText = u; P.push(o); };
  add('epr.microwave_frequency', 'Microwave frequency', s.freqGHz, 'GHz'); add('epr.modulation_amplitude', 'Modulation amplitude', s.modG || undefined, 'G'); add('epr.field.start', 'Field start', +Number(s.x[0]).toFixed(4), 'G'); add('epr.field.end', 'Field end', +Number(s.x[s.x.length - 1]).toFixed(4), 'G'); add('epr.points', 'Points', s.x.length); add('epr.sample', 'Sample', e.sample);
  var f = e.fit; if (f) { add('fit.r_squared', 'R²', +Number(f.r2).toFixed(6)); add('fit.phase', 'Phase error', f.phase ? +f.phase.toFixed(2) : undefined, '°'); add('fit.engine', 'Fitting engine', f.engine);
    (f.radicals || []).forEach(function (q, i) { var R = 'Radical ' + (i + 1), p = 'radicals.' + i + '.'; add(p + 'amount', R + ', amount', +q.amount.toFixed(2), '%'); q.g.forEach(function (g, k) { add(p + 'g' + (q.g.length > 1 ? '.' + k : ''), R + ', g' + (q.g.length > 1 ? ' ' + (k + 1) : ''), +g.toFixed(6)); }); add(p + 'linewidth', R + ', linewidth', +q.w.toFixed(4), 'G'); q.nuclei.forEach(function (n, j) { n.A.forEach(function (a, k) { add(p + 'nuclei.' + j + '.coupling' + (n.A.length > 1 ? '.' + k : ''), R + ', ' + (n.n > 1 ? n.n + ' ' : '') + (n.el || 'I=' + n.I) + ' coupling' + (n.A.length > 1 ? ' ' + (k + 1) : ''), +a.toFixed(4), 'G'); }); }); }); }
  return P;
}
function session(e) { var s = e.spectrum; return { type: 'visualEPR-session', format: 1, program: 'visualEPR ' + (e.program || ''), title: e.title, author: e.author || null, license: e.license ? e.license.name : '', sample: e.sample || '', notes: e.notes || '', tags: e.tags || [], spectrum: { name: s.name, freqGHz: s.freqGHz || null, modG: s.modG || 0, origin: s.origin || '', x: Array.from(s.x, function (v) { return +Number(v).toFixed(6); }), y: Array.from(s.y, Number) }, simulation: e.simulation || null }; }
function report(e) { var f = Object.assign({}, e.fit); delete f.curves; return f; }

function eln(e) {
  var date = e.date ? new Date(e.date) : new Date(), iso = date.toISOString(), base = safe(e.title, 'EPR_spectrum') + '_' + iso.slice(0, 10), root = base + '.eln', dir = safe(e.title, 'EPR_spectrum'), F = [], used = {};
  var put = function (name, bytes, type, description) { name = safe(name, 'file'); while (used[name.toLowerCase()]) name = name.replace(/(_\d+)?(\.[^.]*)?$/, function (_, a, b) { return '_' + (Number((a || '_1').slice(1)) + 1) + (b || ''); }); used[name.toLowerCase()] = 1; F.push({ name: name, bytes: bytes, type: type, description: description }); };
  put('spectrum.csv', utf8(csv(e)), 'text/csv', e.fit && e.fit.curves ? 'Spectrum, fit, residual, baseline and single radicals' : 'Spectrum, field in G'); if (e.figure) put('figure.png', e.figure, 'image/png', 'Figure'); if (e.fit) put('fit_report.json', utf8(JSON.stringify(report(e), null, 1)), 'application/json', 'Fit report with all parameters and settings');
  put('visualEPR_session.json', utf8(JSON.stringify(session(e))), 'application/json', 'Opens this entry in visualEPR'); (e.files || []).forEach(function (f) { put(f.name, f.bytes, f.type || 'application/octet-stream', f.description || 'Original file'); });
  var D = './' + dir + '/', A = e.author || {}, orcid = /(\d{4}-\d{4}-\d{4}-\d{3}[\dX])/.exec(String(A.orcid || '')), aid = A.name ? orcid ? 'https://orcid.org/' + orcid[1] : '#author' : null, P = props(e), refs = function (L) { return L.map(function (i) { return { '@id': i }; }); }, ids = F.map(function (f) { return D + f.name; });
  var G = [{ '@id': 'ro-crate-metadata.json', '@type': 'CreativeWork', about: { '@id': './' }, conformsTo: { '@id': 'https://w3id.org/ro/crate/1.2' }, dateCreated: iso, sdPublisher: { '@id': SITE } },
    { '@id': './', '@type': 'Dataset', conformsTo: { '@id': 'https://purl.org/elnconsortium/eln-spec/1.2+20260923' }, name: root, description: 'EPR spectrum and analysis: ' + (e.title || e.spectrum.name), datePublished: iso, hasPart: refs([D].concat(ids)) },
    { '@id': SITE, '@type': 'Organization', name: 'visualEPR', url: SITE },
    { '@id': REPO, '@type': 'SoftwareApplication', name: 'visualEPR', version: e.program || '', url: REPO }];
  if (e.license) { G[1].license = { '@id': e.license.url }; G.push({ '@id': e.license.url, '@type': 'CreativeWork', name: e.license.name, url: e.license.url }); }
  if (aid) { var nm = A.name.trim().split(/\s+/), pe = { '@id': aid, '@type': 'Person', name: A.name.trim(), familyName: nm.length > 1 ? nm.pop() : nm[0], givenName: nm.join(' ') }; if (A.affiliation) { pe.affiliation = { '@id': '#affiliation' }; G.push({ '@id': '#affiliation', '@type': 'Organization', name: A.affiliation }); } G.push(pe); G[1].author = { '@id': aid }; }
  var ds = { '@id': D, '@type': 'Dataset', name: e.title || e.spectrum.name, genre: 'experiment', dateCreated: iso, dateModified: iso, encodingFormat: 'text/html', text: body(e), keywords: ['EPR'].concat(e.tags || []).join(', '), hasPart: refs(ids), variableMeasured: refs(P.map(function (p) { return p['@id']; })) }; if (aid) ds.author = { '@id': aid }; G.push(ds);
  F.forEach(function (f, i) { G.push({ '@id': ids[i], '@type': 'File', name: f.name, description: f.description, encodingFormat: f.type, contentSize: String(f.bytes.length), sha256: sha256(f.bytes), dateModified: iso }); }); G = G.concat(P);
  var Z = [{ name: root + '/ro-crate-metadata.json', bytes: utf8(JSON.stringify({ '@context': 'https://w3id.org/ro/crate/1.2/context', '@graph': G }, null, 2)) }].concat(F.map(function (f) { return { name: root + '/' + dir + '/' + f.name, bytes: f.bytes }; }));
  return { name: root, bytes: zip(Z, date) };
}
function b64(b) { var s = '', i; for (i = 0; i < b.length; i += 8190) s += String.fromCharCode.apply(null, b.subarray(i, i + 8190)); return btoa(s); }
function html(e) {
  var A = e.author || {}, d = (e.date ? new Date(e.date) : new Date()).toISOString().slice(0, 10), fig = e.figure ? '<p><img alt="Spectrum" style="max-width:100%" src="data:image/png;base64,' + b64(e.figure) + '"></p>' : '';
  return { name: safe(e.title, 'EPR_spectrum') + '_' + d + '.html', bytes: utf8('<!DOCTYPE html>\n<html lang="en"><head><meta charset="utf-8"><title>' + esc(e.title || e.spectrum.name) + '</title><style>body{font:15px/1.5 system-ui,sans-serif;max-width:900px;margin:32px auto;padding:0 20px;color:#17212b}th{text-align:left;background:#f4f6f8}h2{font-size:18px;margin-top:28px}</style></head><body><h1>' + esc(e.title || e.spectrum.name) + '</h1><p>' + esc([A.name, A.affiliation, d].filter(Boolean).join(', ')) + (e.tags && e.tags.length ? '<br>Keywords: ' + esc(e.tags.join(', ')) : '') + '</p>' + body(e, fig, true) + '</body></html>\n') };
}
function md(s) { return String(s === undefined || s === null ? '' : s).replace(/([\\`*_{}\[\]<>#|$])/g, '\\$1').replace(/\n/g, '  \n'); }
function ipynb(e) {
  var A = e.author || {}, s = e.spectrum, d = (e.date ? new Date(e.date) : new Date()).toISOString().slice(0, 10), lines = function (t) { var L = t.split('\n'); return L.map(function (l, i) { return i < L.length - 1 ? l + '\n' : l; }); }, py = function (v) { return JSON.stringify(String(v)); };
  var M = '# ' + md(e.title || s.name) + '\n\n' + md([A.name, A.affiliation, d].filter(Boolean).join(', ')) + (e.license ? '\n\n**License:** [' + md(e.license.name) + '](' + e.license.url + ')' : '') + (e.sample ? '\n\n**Sample:** ' + md(e.sample) : '') + (e.notes ? '\n\n' + md(e.notes) : '') + '\n\nFrequency ' + (s.freqGHz ? fix(s.freqGHz, 6) + ' GHz' : 'not given') + ', modulation ' + (s.modG ? s.modG + ' G' : 'not given') + '. Made with [visualEPR](' + SITE + ') ' + md(e.program || '') + '.';
  if (e.fit) M += '\n\n| Radical | Amount (%) | g | Couplings (G) | Linewidth (G) | Lorentzian (%) | Width law |\n|---|---|---|---|---|---|---|\n' + rows(e.fit).map(function (r) { return '| ' + r.map(md).join(' | ') + ' |'; }).join('\n') + '\n\nR² = ' + fix(e.fit.r2, 5) + '. The fit describes the spectrum and does not identify the radicals.';
  var c1 = 'import io\nimport pandas as pd\nimport matplotlib.pyplot as plt\n\n# Data exported by visualEPR. Field in gauss.\nspectrum = pd.read_csv(io.StringIO("""' + csv(e).trim() + '\n"""))\nspectrum.head()';
  var c2 = 'fig, ax = plt.subplots(figsize=(8, 4.5))\nax.plot(spectrum["field_G"], spectrum["intensity"], color="0.25", lw=1, label=' + py(s.name) + ')\nif "fit" in spectrum:\n    height = spectrum["intensity"].max() - spectrum["intensity"].min()\n    ax.plot(spectrum["field_G"], spectrum["fit"], color="#d55e00", lw=1, label="fit")\n    ax.plot(spectrum["field_G"], spectrum["residual"] + spectrum["intensity"].min() - 0.15 * height, color="0.6", lw=0.8, label="residual")\nax.set_xlabel("Magnetic field (G)")\nax.set_ylabel("EPR signal (a.u.)")\nax.set_yticks([])\nax.legend(frameon=False)\nplt.show()';
  var cell = function (id, src) { return { cell_type: 'code', id: id, execution_count: null, metadata: {}, outputs: [], source: lines(src) }; }, C = [{ cell_type: 'markdown', id: 'summary', metadata: {}, source: lines(M) }, cell('data', c1), cell('plot', c2)];
  if (e.fit) C.push(cell('parameters', 'import json\n\nfit = json.loads(' + py(JSON.stringify(report(e))) + ')\nfit["radicals"]'));
  return { name: safe(e.title, 'EPR_spectrum') + '_' + d + '.ipynb', bytes: utf8(JSON.stringify({ cells: C, metadata: { kernelspec: { display_name: 'Python 3', language: 'python', name: 'python3' }, language_info: { name: 'python' } }, nbformat: 4, nbformat_minor: 5 }, null, 1)) };
}
/* reads an .eln archive: entries made by visualEPR are returned as sessions, spectra of other notebooks as files */
async function read(bytes) {
  var F = await unzip(bytes), dec = function (f) { return new TextDecoder().decode(f.bytes); }, S = [], O = [], M = F.find(function (f) { return /^[^\/]+\/ro-crate-metadata\.json$/.test(f.name); }); if (!M) throw new Error('This archive has no ro-crate-metadata.json, so it is not an .eln file.');
  var n = function (v) { return typeof v === 'number' && isFinite(v); }, root = M.name.split('/')[0] + '/', names = new Map();
  try { JSON.parse(dec(M))['@graph'].forEach(function (g) { if (!g || typeof g['@id'] !== 'string' || typeof g.name !== 'string' || [].concat(g['@type']).indexOf('File') < 0) return; var id = g['@id'].replace(/^\.\//, ''), nm = g.name.split('/').pop(); names.set(root + id, nm); try { names.set(root + decodeURIComponent(id), nm); } catch (err) { } }); } catch (err) { }   // eLabFTW stores files under other names and keeps the original name in the metadata
  F.forEach(function (f) {
    var nm = names.get(f.name) || f.name.split('/').pop(); if (/^visualEPR_session(_\d+)?\.json$/.test(nm)) { try { var j = JSON.parse(dec(f)), s = j && j.spectrum; if (j.type === 'visualEPR-session' && s && Array.isArray(s.x) && Array.isArray(s.y) && s.x.length === s.y.length && s.x.length > 1 && s.x.every(n) && s.y.every(n)) S.push(j); } catch (err) { } }
    else if (/\.(dsc|dta|ygf|par|spc|ascii|jdx|dx)$/i.test(nm)) O.push({ name: nm, bytes: f.bytes });
  });
  return { sessions: S, spectra: O, files: F.map(function (f) { return f.name; }) };
}
return { eln: eln, html: html, ipynb: ipynb, read: read, csv: csv, zip: zip, unzip: unzip, sha256: sha256, crc32: crc32, safe: safe, version: '1.0.1' };
});
