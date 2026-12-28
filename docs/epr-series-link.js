/* epr-series-link.js - connects visualEPR-kinetics (visualEPR-kinetics.html) to the visualEPR page.
   A loaded time series is recognized and offered to visualEPR-kinetics. From there, one or several spectra come back with the radicals of
   the series fit; they are refined on one spectrum at a time, and the improved radicals can return to the series.
   Only the window opened by this page, or the one that opened it, is listened to. */
var serie = { win: null, sent: {}, give: null, ready: false, from: null };
function serieOpen() { if (serieLive()) { serie.win.focus(); serieGive(); return true; } serie.ready = false; serie.win = window.open('visualEPR-kinetics.html', 'visualEPRkinetics', 'width=1340,height=940,resizable=yes,scrollbars=yes'); if (!serie.win) alert('The browser blocked the window. Allow pop-ups for this page and press “visualEPR-kinetics” again.'); return !!serie.win; }
function serieLive() { return !!(serie.win && !serie.win.closed); }
function serieGive() { if (serie.give && serie.ready && serieLive()) { serie.win.postMessage(serie.give, '*'); serie.give = null; } }

/* ---- a time series among the loaded files ---- */
/* spectra on one field axis with increasing or decreasing numbers in the second dimension */
function serieSeen(x, Y, z) {
  var L = x && x.length, n = Y && Y.length; if (!(L > 49) || !n) return null; if (n === 1 && Y[0].length >= 3 * L && Y[0].length % L === 0) { n = Y[0].length / L; return { n: n, t: null, Y: Array.from({ length: n }, function (_, k) { return Y[0].slice(k * L, (k + 1) * L); }) }; }
  if (n < 3 || !Array.isArray(z) || z.length !== n || !Y.every(function (y) { return y && y.length === L; })) return null; var t = z.map(Number), up = t[1] > t[0]; return t.every(function (v, k) { return isFinite(v) && (!k || (up ? v > t[k - 1] : v < t[k - 1])); }) ? { n: n, t: t, Y: Y } : null;
}
function serieAsk(s, done) {
  var d = document.getElementById('serieAsk'); if (!d) { d = document.createElement('dialog'); d.id = 'serieAsk'; d.innerHTML = '<h3></h3><p id="serieWhat"></p><p class="hint" id="serieLoss"></p><div class="btns"><button class="button primary" type="button" id="serieYes">Open in visualEPR-kinetics</button><button class="button" type="button" id="serieNo">Show all spectra here</button></div>'; document.body.append(d); }
  var end = function (k) { d.oncancel = null; if (d.open) d.close(); done(k); }; d.querySelector('h3').textContent = s.time ? 'This file is a time series' : 'This file is a series of spectra'; document.getElementById('serieWhat').textContent = s.name + ': ' + s.n + ' spectra' + (s.span ? ', ' + s.span : '') + '. visualEPR-kinetics shows them as a map and a surface, and fits one set of radicals to all of them.'; document.getElementById('serieLoss').textContent = serieLive() ? 'visualEPR-kinetics is already open. This series will replace the one shown there.' : '';
  document.getElementById('serieYes').onclick = function () { end(true); }; document.getElementById('serieNo').onclick = function () { end(false); }; d.oncancel = function (e) { e.preventDefault(); end(false); }; d.showModal();
}
/* the second axis of a Bruker file: its unit and length */
function serieAxis(files) { var f = files.find(function (q) { return /\.dsc$/i.test(q.name); }); return f ? f.text().then(function (t) { var g = function (k) { var m = new RegExp('^' + k + '\\s+(.*)$', 'm').exec(t); return m ? m[1].trim().replace(/^'|'$/g, '') : ''; }, u = g('YUNI'), w = Number(g('YWID')); return { time: u === 's' || /time/i.test(g('YNAM')), span: w > 0 ? u === 's' && w > 600 ? Math.round(w / 60) + ' min' : +w.toPrecision(4) + ' ' + u : '' }; }) : Promise.resolve({ time: false, span: '' }); }
function serieHook() {
  var was = { readfileDSC: ['inputfileDSC', 'inputfileDTA', 'inputfileYGF'], readfilePAR: ['inputfilePAR', 'inputfileSPC'], readfileJEOL: ['inputfileJEOL'], readfileCSV: ['inputfileCSV'], readfileMTXML: ['inputfileMTXML'], readfileJSON: ['inputfileJSON'], readfileJCAMP: ['inputfileJCAMP'], readfile2: ['inputfile2'] };
  Object.keys(was).forEach(function (k) { var old = window[k]; if (old) window[k] = function () { serie.from = { fn: k, files: was[k].map(function (i) { var e = document.getElementById(i); return e && e.files[0]; }).filter(Boolean) }; return old.apply(this, arguments); }; });
  var old = window.reportData; window.reportData = function (x, Y, freq, names, z) {
    var me = this, A = arguments, F = serie.from, s = F && !HOSTED ? serieSeen(x, Y, z) : null; serie.from = null; if (!s) return old.apply(me, A);
    var mod = autofit.modPending || 0, base = F.files[0].name.replace(/\.[^.]*$/, ''), own = F.fn === 'readfileDSC'; autofit.modPending = 0; if (fileBusy) clearTimeout(fileBusy);
    (own ? serieAxis(F.files) : Promise.resolve({ time: false, span: '' })).then(function (a) {
      serieAsk({ name: base, n: s.n, time: a.time, span: a.span }, function (yes) {
        if (!yes) { autofit.modPending = mod; old.apply(me, A); return; }
        var files = own ? F.files : [new File(['field_G,' + (s.t || s.Y.map(function (_, k) { return k; })).join() + '\n' + Array.from(x, function (v, i) { return v + ',' + s.Y.map(function (y) { return y[i]; }).join(); }).join('\n')], base + '.csv')];
        serie.give = { type: 'visualEPR-series-data', files: files, freqGHz: Number(freq) / 1e9, modG: mod }; fileMsg(serieOpen() ? base + ' is open in visualEPR-kinetics.' : 'The window was blocked. Allow pop-ups and load the files again.'); if (fileBusy) nextFile();
      });
    });
  };
}

/* ---- spectra that come from visualEPR-kinetics ---- */
function serieName() { var t = (graphDiv.data || [])[Number(af('trace').value)]; return t && t.name; }
function serieBox() {
  var b = document.getElementById('serieBox'), s = serie.sent[serieName()]; if (!b) { b = document.createElement('div'); b.id = 'serieBox'; b.className = 'group'; b.innerHTML = '<h3>From visualEPR-kinetics</h3><p class="hint" id="serieTxt"></p><div class="btns"><button class="button" id="serieFit" type="button">Refine the series radicals on this spectrum</button><button class="button" id="serieBack" type="button">Return the shown radicals to the series</button></div>'; af('status').parentNode.insertBefore(b, af('status')); document.getElementById('serieFit').onclick = serieRefine; document.getElementById('serieBack').onclick = serieReturn; af('trace').addEventListener('change', serieBox); }
  b.style.display = Object.keys(serie.sent).length ? 'block' : 'none'; document.getElementById('serieFit').disabled = !s || !s.radicals.length; document.getElementById('serieTxt').textContent = s && !s.radicals.length ? 'The series was not fitted yet at this spectrum. Use “Find simplest model”.' : s ? 'Radicals of the series fit that are present in this spectrum: ' + s.radicals.length + '.' : 'Choose a spectrum of the series above.';
  var S = autofit.session, own = S && autofit.result && serie.sent[S.data.name]; document.getElementById('serieBack').disabled = !own || !serieLive();
}
function serieRefine() { var s = serie.sent[serieName()]; if (s) afRun({ radicals: EPRfit.fromVisual(s.radicals).map(function (q) { return { g: q.g, w: q.w, nuclei: q.nuclei, kiv: q.kiv }; }) }); }
function serieReturn() { var S = autofit.session, q = autofit.result, s = S && serie.sent[S.data.name]; if (!s || !q || !serieLive()) return; serie.win.postMessage({ type: 'visualEPR-series-back', id: s.id, radicals: EPRfit.toVisual(q) }, '*'); af('status').textContent = 'Returned to the series.'; serie.win.focus(); }
function serieTake(d) {
  if (!Array.isArray(d.spectra) || !d.spectra.length || d.spectra.length > 60 || !(d.freqGHz > 0)) return false; var ok = d.spectra.every(function (s) { return nbSpectrum(s) && Array.isArray(s.radicals) && s.radicals.length <= 12 && s.radicals.every(qcValid); }); if (!ok) return false;
  var N = d.spectra.map(function (s) { return String(s.name).slice(0, 200); }); if (graphDiv.data && graphDiv.data.length) { var old = []; graphDiv.data.forEach(function (t, i) { if (N.indexOf(t.name) >= 0 || /^(simulation|autofit|residual)/.test(t.name)) old.push(i); }); if (old.length === graphDiv.data.length) { Plotly.purge(graphDiv); graphDiv.innerHTML = ''; } else if (old.length) Plotly.deleteTraces(graphDiv, old); }
  d.spectra.forEach(function (s, i) { serie.sent[N[i]] = { id: s.id, radicals: JSON.parse(JSON.stringify(s.radicals)) }; autofit.modPending = Number(d.modG) || 0; autofit.example = null; reportData(s.x, [s.y], Number(d.freqGHz) * 1e9, [N[i]], [0]); });
  af('freq').value = d.freqGHz; openTab(4); afTraces(); var k = graphDiv.data.findIndex(function (t) { return t.name === N[0]; }); af('trace').value = String(k); serieBox(); if (d.spectra[0].radicals.length) serieRefine(); return true;
}
window.addEventListener('message', function (e) {
  if (!serieLive() || e.source !== serie.win || !e.data) return; if (e.data.type === 'visualEPR-series-hello') { serie.ready = true; e.source.postMessage({ type: 'visualEPR-series-ready', name: mainName() }, '*'); serieGive(); }
  if (e.data.type === 'visualEPR-series') { var ok = false; try { ok = serieTake(e.data); } catch (x) { console.error(x); } e.source.postMessage({ type: 'visualEPR-series-done', ok: ok, n: ok ? e.data.spectra.length : 0 }, '*'); if (ok) window.focus(); }
});
window.addEventListener('DOMContentLoaded', function () { if (window.opener && /[?&]series\b/.test(location.search)) { serie.win = window.opener; serie.ready = true; } serieHook(); var show = window.afShow; window.afShow = function () { show.apply(this, arguments); serieBox(); }; if (serieLive()) serie.win.postMessage({ type: 'visualEPR-series-ready', name: mainName() }, '*'); });
