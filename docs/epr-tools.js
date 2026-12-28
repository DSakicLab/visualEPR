/* epr-tools.js - connects two tools to the visualEPR page: the picture digitizer (epr-digitize.html) and the electronic notebook files (epr-eln.js) */
var VISUALEPR_VERSION = '1.3.1';

/* ---- digitizer, in a separate window ---- */
var digi = { win: null, file: null, names: {} };
function digiOpen(file) {
  if (file) digi.file = file; if (digi.win && !digi.win.closed) { digi.win.focus(); digiInit(); return; }
  digi.win = window.open('epr-digitize.html', 'visualEPRdigitize', 'width=1240,height=900,resizable=yes,scrollbars=yes'); if (!digi.win) alert('The browser blocked the window. Allow pop-ups for this page and press “Digitize a picture” again.');
}
/* a name of its own for this window, so that the other windows can bring it to the front */
function mainName() { if (!window.name) window.name = 'visualEPR' + Math.random().toString(36).slice(2, 10); return window.name; }
function digiInit() { digi.win.postMessage({ type: 'visualEPR-init', freqGHz: Number(document.getElementById('freqGHz').value), file: digi.file }, '*'); digi.file = null; }
window.addEventListener('message', function (e) {
  if (!digi.win || e.source !== digi.win || !e.data) return; if (e.data.type === 'visualEPR-ready') digiInit(); if (e.data.type !== 'visualEPR-digitized') return;
  var d = e.data, t = 'The data could not be loaded.'; if (nbSpectrum(d) && d.freqGHz > 0) { nbLoad(d); digi.names[String(d.name)] = true; t = 'Loaded in visualEPR as “' + d.name + '”.'; } digi.win.postMessage({ type: 'visualEPR-done', text: t }, '*');
});

/* ---- electronic notebook ---- */
function nb(id) { return document.getElementById('nb_' + id); }
function nbMsg(t, bad) { var m = nb('msg'); m.textContent = t || ''; m.classList.toggle('bad', !!bad); }
function nbSpectrum(s) { var ok = function (a) { return Array.isArray(a) && a.length > 15 && a.length <= 1e6 && a.every(function (v) { return typeof v === 'number' && isFinite(v); }); }; return !!s && ok(s.x) && ok(s.y) && s.x.length === s.y.length; }
function nbLoad(s) { autofit.modPending = Number(s.modG) || 0; autofit.example = null; reportData(s.x, [s.y], Number(s.freqGHz) * 1e9, [String(s.name || 'spectrum').slice(0, 200)], [0]); openTab(1); }
var NB_KEEP = ['author', 'orcid', 'affiliation', 'format', 'license'];
var NB_LICENSE = { 'CC-BY-4.0': 'https://creativecommons.org/licenses/by/4.0/', 'CC0-1.0': 'https://creativecommons.org/publicdomain/zero/1.0/' };
function nbStore(w) { NB_KEEP.forEach(function (k) { try { if (w) localStorage.setItem('visualEPR_nb_' + k, nb(k).value); else { var v = localStorage.getItem('visualEPR_nb_' + k); if (v) nb(k).value = v; } } catch (e) { } }); }
/* what is saved: the shown automatic fit with its spectrum, or a trace of the graph */
var nbSeen = null;
function nbFit() { var S = autofit.session, v = S && S.list[S.current]; return v && v.res && autofit.result === v.res && (graphDiv.data || []).some(function (t) { return t.name === S.data.name; }) ? { data: S.data, opt: S.opt, res: v.res, ranking: S.ranking } : null; }
/* a new fit is selected by itself; otherwise the chosen content stays, as long as it is still shown */
function nbSources() {
  var s = nb('source'), old = s.selectedIndex >= 0 ? s.options[s.selectedIndex].text : '', F = nbFit(), add = function (v, t) { var o = document.createElement('option'); o.value = v; o.text = t; s.appendChild(o); }; s.innerHTML = '';
  if (F) add('fit', 'Automatic fit of ' + F.data.name); Array.prototype.forEach.call(graphDiv.data || [], function (t, i) { add(String(i), 'Trace ' + (i + 1) + ': ' + t.name); });
  var k = F && F.res !== nbSeen ? 0 : Array.prototype.findIndex.call(s.options, function (o) { return o.text === old; }); nbSeen = F ? F.res : null; if (s.options.length) s.selectedIndex = Math.max(0, k); nb('save').disabled = !s.options.length; if (!s.options.length) add('', 'Load a spectrum first');
}
function nbBytes(url) { var b = atob(url.slice(url.indexOf(',') + 1)), u = new Uint8Array(b.length); for (var i = 0; i < b.length; i++) u[i] = b.charCodeAt(i); return u; }
function nbSave() {
  var shown = nb('source').selectedIndex >= 0 ? nb('source').options[nb('source').selectedIndex].text : ''; nbSources(); var src = nb('source').value, q = null, s, F = null; if (!src) return; if (nb('source').options[nb('source').selectedIndex].text !== shown) { nbMsg('The content has changed. Check it and click “Save entry” again.', true); return; } var title = nb('title').value.trim(); if (!title) { nbMsg('Type a title.', true); nb('title').focus(); return; } var orcid = nb('orcid').value.trim(); if (orcid && !/^(https:\/\/orcid\.org\/)?\d{4}-\d{4}-\d{4}-\d{3}[\dX]$/.test(orcid)) { nbMsg('The ORCID must look like 0000-0002-1825-0097.', true); nb('orcid').focus(); return; } if (orcid && !nb('author').value.trim()) { nbMsg('Type the name that belongs to the ORCID.', true); nb('author').focus(); return; }
  if (src === 'fit') { F = nbFit(); q = F.res; s = { name: F.data.name, x: F.data.x, y: F.data.y, freqGHz: F.data.freq / 1e9, modG: F.opt.modG }; }
  else { var t = graphDiv.data[Number(src)]; if (!t) { nbSources(); return; } s = { name: String(t.name), x: Array.prototype.map.call(t.x, Number), y: Array.prototype.map.call(t.y, Number), freqGHz: Number(document.getElementById('freqGHz').value), modG: Number(af('mod').value) || 0 }; }
  if (digi.names[s.name]) s.origin = 'digitized from a picture'; var lic = nb('license').value, sim = q ? EPRfit.toVisual(q) : typeof r !== 'undefined' && r && r.length ? JSON.parse(JSON.stringify(r)) : null, files = [];
  if (graphDiv.data.length > 1) files.push({ name: 'graph_traces.json', type: 'application/json', description: 'All traces of the graph', bytes: new TextEncoder().encode(JSON.stringify(Array.prototype.map.call(graphDiv.data, function (t) { return { name: t.name, x: Array.prototype.map.call(t.x, Number), y: Array.prototype.map.call(t.y, Number) }; }))) });
  var e = { program: VISUALEPR_VERSION, title: title, author: nb('author').value.trim() ? { name: nb('author').value.trim(), orcid: orcid, affiliation: nb('affiliation').value.trim() } : null, sample: nb('sample').value.trim(), notes: nb('notes').value.trim(), tags: nb('tags').value.split(',').map(function (v) { return v.trim(); }).filter(Boolean), license: NB_LICENSE[lic] ? { name: lic, url: NB_LICENSE[lic] } : null, spectrum: s, simulation: sim, files: files };
  if (q) e.fit = { r2: q.r2, misfitPercent: 100 * q.nrmsd, misfitOverNoise: q.excess, phase: q.phase || 0, phaseErr: q.phaseErr, radicals: q.radicals, settings: F.opt, engine: 'eprfit ' + EPRfit.version, automatic: true, alternatives: (F.ranking || []).map(function (a) { return { model: a.label, parameters: a.k, R2: a.r2, dBIC: a.dBIC, selected: a.selected }; }), curves: { fit: Array.from(q.fit), residual: Array.from(q.residual), baseline: Array.from(q.baseline), components: q.components.map(function (c) { return Array.from(c); }) } };
  nbStore(true); nbMsg('Saving …'); nb('save').disabled = true; var L = JSON.parse(JSON.stringify(graphDiv.layout)); L.paper_bgcolor = L.plot_bgcolor = '#fff';
  return pngImage({ data: graphDiv.data, layout: L }, { width: 1000, height: 600, scale: 2 }).then(function (u) { e.figure = nbBytes(u); }, function () { }).then(function () { var o = EPReln[nb('format').value](e); nbDownload(o.name, o.bytes); nbMsg('Saved: ' + o.name); }).catch(function (x) { console.error(x); nbMsg('The file could not be made: ' + x.message, true); }).then(function () { nb('save').disabled = false; });
}
function nbDownload(name, bytes) { var b = new Blob([bytes], { type: 'application/octet-stream' }); if (HOSTED) { hostedSave(name, b, null, null); return; } var a = document.createElement('a'); a.href = URL.createObjectURL(b); a.download = name; document.body.appendChild(a); a.click(); a.remove(); setTimeout(function () { URL.revokeObjectURL(a.href); }, 10000); }
/* .eln: entries of visualEPR come back with all fields, instrument files of other notebooks are opened as usual */
function nbOpen(file) {
  return file.arrayBuffer().then(function (b) { return EPReln.read(new Uint8Array(b)); }).then(function (a) {
    var S = a.sessions.filter(function (j) { return nbSpectrum(j.spectrum); }), keep = {}; S.forEach(function (j) { keep[j.spectrum.name] = 1; if (/digitized/.test(j.spectrum.origin)) digi.names[String(j.spectrum.name)] = true; j.spectrum.freqGHz = j.spectrum.freqGHz || Number(document.getElementById('freqGHz').value); nbLoad(j.spectrum); });
    if (S.length) {
      var j = S[S.length - 1], T = function (v) { return typeof v === 'string' ? v : ''; }, A = j.author || {}; nb('title').value = T(j.title); nb('sample').value = T(j.sample); nb('notes').value = T(j.notes); nb('tags').value = Array.isArray(j.tags) ? j.tags.filter(function (v) { return typeof v === 'string'; }).join(', ') : ''; if (A.name) { nb('author').value = T(A.name); nb('orcid').value = T(A.orcid); nb('affiliation').value = T(A.affiliation); } if (j.license === '' || NB_LICENSE.hasOwnProperty(j.license)) nb('license').value = j.license;
      var P = Array.isArray(j.simulation) ? j.simulation : [], ok = P.length > 0 && P.length <= 12 && P.every(qcValid); if (ok) { fillManual(P); simMode('maneprinput'); }
      fileMsg('Loaded from ' + file.name + ': ' + S.map(function (q) { return q.spectrum.name; }).join(', ') + '.' + (ok ? ' The fitted or simulated parameters are under Simulate.' : '')); return;
    }
    if (a.spectra.length) { openFiles(a.spectra.map(function (f) { return new File([f.bytes], f.name); })); return; } fileMsg(file.name + ' contains no EPR spectra that visualEPR can read.', true);
  }).catch(function (e) { fileMsg(file.name + ' could not be read. ' + e.message, true); });
}
window.addEventListener('DOMContentLoaded', function () { nbStore(false); var old = window.openTab; window.openTab = function (n) { old(n); if (n === 5) nbSources(); }; var show = window.afShow; window.afShow = function () { show.apply(this, arguments); nbSources(); }; });
