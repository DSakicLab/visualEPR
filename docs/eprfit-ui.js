/* eprfit-ui.js - connects the automatic fitting engine (eprfit.js) to the visualEPR page */
var autofit = { worker: null, best: null, result: null, modG: 0 };

/* exact simulation replaces the stick-rounding routine; same input object r, same output layout */
function spectrum(stick) {
  if (typeof EPRfit === 'undefined') return spectrumClassic(stick);
  var rad = EPRfit.fromVisual(r), f = Number(freq), lo = Infinity, hi = -Infinity;
  rad.forEach(function (q) {
    q.g.forEach(function (g) { var B = h * f / (g * mu), s = 10 * q.w; q.nuclei.forEach(function (n) { var iso = EPRfit.ELEMENTS[n.el] || [[n.I, 1, 1]]; s += n.n * iso[iso.length - 1][0] * Math.max.apply(null, n.A) * 1.1; }); lo = Math.min(lo, B - s); hi = Math.max(hi, B + s); });
  });
  var pad = 0.05 * (hi - lo); lo -= pad; hi += pad;
  var n = No_integers, x = new Float64Array(n), st = (hi - lo) / (n - 1), i; for (i = 0; i < n; i++) x[i] = lo + st * i;
  var y = EPRfit.simulate(x, f, rad, { modG: Number(document.getElementById('af_mod').value) || 0 }), a = 0, b = 0;
  varXY[0] = []; varXYint[0] = []; varXYdoubleint[0] = [];
  for (i = 0; i < n; i++) { if (i) { var a0 = a; a += st * (y[i] + y[i - 1]) / 2; b += st * (a + a0) / 2; } varXY[0].push([x[i], y[i]]); varXYint[0].push([x[i], a]); varXYdoubleint[0].push([x[i], b]); }
  return [varXY, varXYint, varXYdoubleint];
}

/* extra inputs of the manual panel */
function parseList(s) { return String(s || '').split(/[,;\s]+/).filter(function (v) { return v !== ''; }).map(Number); }
function readAnisotropy(comp, o) {                  // called from eprsim for every radical
  var get = function (n) { return comp.querySelectorAll('[name="' + n + '"]'); }, gt = parseList(get('gtensor')[0] && get('gtensor')[0].value);
  if (gt.length === 2 || gt.length === 3) o.g = gt;
  o.element = Array.prototype.map.call(get('element'), function (e) { return e.value; });
  Array.prototype.forEach.call(get('Atensor'), function (e, j) { var a = parseList(e.value); if (a.length === 2 || a.length === 3) o.hfc[j] = a; });
  var bc = parseList(get('widthBC')[0] && get('widthBC')[0].value);
  if (bc.length === 2 && (bc[0] || bc[1])) { var big = -1, v = 0; o.hfc.forEach(function (a, j) { var z = (Array.isArray(a) ? Math.max.apply(null, a) : Number(a)) * Number(o.spin[j]); if (z > v && o.element[j] !== 'C') { v = z; big = j; } }); if (big >= 0) o.kivelson = { nucleus: big, B: bc[0], C: bc[1] }; }
}
function elementSelect(spin) {
  var s = document.createElement('select'); s.name = 'element'; s.title = 'Cl, Br, Cu and C use the natural isotope mixture';
  [['', 'by spin'], ['H', '1H'], ['N', '14N'], ['C', 'C (natural, 1.07 % 13C)'], ['Cl', 'Cl (35/37)'], ['Br', 'Br (79/81)'], ['Cu', 'Cu (63/65)'], ['F', '19F'], ['P', '31P'], ['D', '2H'], ['Mn', '55Mn'], ['V', '51V']].forEach(function (o) { var e = document.createElement('option'); e.value = o[0]; e.text = o[1]; s.appendChild(e); });
  s.onchange = function () { if (s.value) { var I = EPRfit.ELEMENTS[s.value]; spin.value = I[I.length - 1][0]; } eprsim(); }; return s;
}
/* fill the manual panel from a text-format parameter list */
function fillManual(list) {
  var box = document.getElementById('simparam'); box.innerHTML = '';
  list.forEach(function (o, i) {
    addcomp(); var c = document.getElementById('component' + i), set = function (n, v, k) { c.querySelectorAll('[name="' + n + '"]')[k || 0].value = v; };
    set('percent', o.percent); set('lor', o.lor); set('width', o.width);
    if (Array.isArray(o.g)) { set('gtensor', o.g.join(', ')); set('gfactor', (o.g.reduce(function (a, b) { return a + Number(b); }, 0) / o.g.length).toFixed(5)); } else set('gfactor', o.g);
    if (o.kivelson) set('widthBC', o.kivelson.B + ', ' + o.kivelson.C);
    o.hfc.forEach(function (a, j) { addAtom(i); set('equiv', o.equiv[j], j); set('spin', o.spin[j], j); if (o.element) set('element', o.element[j], j); if (Array.isArray(a)) { set('Atensor', a.join(', '), j); set('hfc', (a.reduce(function (x, y) { return x + Number(y); }, 0) / a.length).toFixed(3), j); } else set('hfc', a, j); });
  });
}

/* ---- auto-fit panel ---- */
function af(id) { return document.getElementById('af_' + id); }
function afNum(id) { var v = af(id).value; return v === '' ? undefined : Number(v); }
function afTraces() {                               // offer experimental traces only
  var s = af('trace'), old = s.value; s.innerHTML = '';
  if (!graphDiv.data) return;
  graphDiv.data.forEach(function (t, i) { if (/^(simulation|sim |autofit|residual|baseline line)/.test(t.name)) return; var o = document.createElement('option'); o.value = i; o.text = 'Trace ' + (i + 1) + ': ' + t.name; s.appendChild(o); });
  if (s.options.length) s.selectedIndex = s.options.length - 1; if (old !== '' && s.querySelector('option[value="' + old + '"]')) s.value = old;
  if (af('freq').value === '') af('freq').value = document.getElementById('freqGHz').value;
}
function afOptions() {
  var el = Array.prototype.filter.call(document.querySelectorAll('[name="af_el"]'), function (e) { return e.checked; }).map(function (e) { return e.value; });
  return { elements: el, maxRadicals: Math.min(5, afNum('maxrad') || 3), maxNuclei: afNum('maxnuc') || 4, maxEquiv: afNum('maxeq') || 12, regime: af('regime').value, modG: afNum('mod') || 0, baseline: afNum('base'), tolerance: (afNum('tol') || 0) / 100, threshold: afNum('thr'), gMin: afNum('gmin'), gMax: afNum('gmax'), phase: af('phase').checked };
}
/* more than three radicals: warn about time and overfitting, and search more widely */
function afCost() {
  var n = afNum('maxrad'), b = af('cost'), narrow = afNum('maxnuc') <= 2 && afNum('maxeq') <= 3; b.style.display = n > 3 ? 'block' : 'none'; if (!(n > 3)) return;
  b.innerHTML = '<p><b>Caution: up to ' + n + ' radicals.</b> The search takes about ' + (n === 4 ? '2 times' : '2 to 5 times') + ' longer, up to several minutes, and keeps all processor cores busy. Keep this tab open. <b>Stop</b> shows the best model so far.</p><p>More radicals almost always improve <i>R</i>², also when they do not exist. The search can also settle on a wrong combination. Use this only with chemical evidence for more than three species, compare with a limit of 3, and check that the residual looks like noise.</p>' +
    (narrow ? '' : '<p>Limiting the nuclei makes the search faster and more reliable.</p><button type="button" class="button" onclick="afNarrow()">Use at most 2 nuclear groups, 3 equivalent nuclei</button>');
}
function afNarrow() { af('maxnuc').value = 2; af('maxeq').value = 3; afCost(); }
function afData() {                                 // selected trace, restricted to the zoomed field window, on a uniform grid
  var t = graphDiv.data[Number(af('trace').value)]; if (!t) { alert('Load an experimental spectrum first.'); return null; }
  var X = Array.prototype.map.call(t.x, Number), Y = Array.prototype.map.call(t.y, Number), p = [], i; for (i = 0; i < X.length; i++) if (isFinite(X[i]) && isFinite(Y[i])) p.push([X[i], Y[i]]);
  p.sort(function (a, b) { return a[0] - b[0]; });
  if (af('zoom').checked && graphDiv.layout.xaxis.range) { var rg = graphDiv.layout.xaxis.range.map(Number); p = p.filter(function (v) { return v[0] >= rg[0] && v[0] <= rg[1]; }); }
  if (p.length < 64) { alert('Fewer than 64 points in the selected range.'); return null; }
  var n = p.length, x = new Array(n), y = new Array(n), j = 0, x0 = p[0][0], dx = (p[n - 1][0] - x0) / (n - 1);
  for (i = 0; i < n; i++) { x[i] = x0 + i * dx; while (j < n - 2 && p[j + 1][0] < x[i]) j++; var w = (x[i] - p[j][0]) / ((p[j + 1][0] - p[j][0]) || 1); y[i] = p[j][1] + Math.max(0, Math.min(1, w)) * (p[j + 1][1] - p[j][1]); }
  return { x: x, y: y, freq: Number(af('freq').value) * 1e9, name: t.name };
}
function afBusy(on) { clearInterval(autofit.clock); af('time').textContent = ''; if (on) { var t0 = Date.now(); autofit.clock = setInterval(function () { var s = Math.round((Date.now() - t0) / 1000); if (s > 4) af('time').textContent = 'Elapsed: ' + (s < 60 ? s + ' s' : Math.floor(s / 60) + ' min ' + s % 60 + ' s'); }, 1000); } af('run').disabled = af('refine').disabled = on; af('stop').style.display = on ? 'inline-block' : 'none'; af('bar').parentNode.style.display = on ? 'block' : 'none'; }
/* one worker leads the search, the others refine models for it; their results are combined in a fixed order */
var afUrl = null;
function afWorker() {
  afUrl = afUrl || URL.createObjectURL(new Blob(['var EPRfit=(' + EPRfit._factory.toString() + ')();onmessage=function(e){if(e.data==="help"){EPRfit.serve(e.ports[0]);return;}var d=e.data,o=d.opt,fail=function(err){postMessage({err:String(err&&err.stack||err)});};try{if(d.start){postMessage({res:EPRfit.refineOnly(d.x,d.y,d.freq,d.start,o)});return;}o.onProgress=function(f,t,b){postMessage({p:f,t:t,m:b?b.model:null});};EPRfit.autoFitParallel(d.x,d.y,d.freq,o,e.ports).then(function(r){postMessage({res:r});}).catch(fail);}catch(err){fail(err);}};'], { type: 'text/javascript' }));
  return new Worker(afUrl);
}
function afKill() { (autofit.team || []).forEach(function (w) { w.terminate(); }); autofit.team = []; }
/* all models of one search stay in autofit.session; a model is refined on the full data when it is first shown and then kept */
function afRun(start, pick) {
  var S = pick === undefined ? null : autofit.session, d = S ? S.data : afData(); if (!d) return; if (!(d.freq > 0)) { alert('Enter the microwave frequency.'); return; }
  var o = S ? S.opt : afOptions(); if (!S && o.maxRadicals > 3) { o.maxRounds = 20; if (o.maxRadicals > 4) o.beam = 6; } if (!o.elements.length && !start) { alert('Select at least one element.'); return; }
  afKill(); autofit.data = d; autofit.best = null; autofit.opt = o; afBusy(true); af('status').textContent = start ? 'refining ...' : 'starting ...'; af('bar').style.width = '0';
  var w = afWorker(), n = navigator.hardwareConcurrency || 2, ports = []; autofit.team = [w]; n = start ? 0 : n > 2 ? Math.min(n - 1, 12) : n;
  for (var i = 0; i < n; i++) { var c = new MessageChannel(), k = afWorker(); autofit.team.push(k); k.postMessage('help', [c.port2]); ports.push(c.port1); }
  w.onmessage = function (e) {
    var m = e.data; if (m.err) { afBusy(false); af('status').textContent = 'Fit failed: ' + m.err.split('\n')[0]; afKill(); return; }
    if (m.res) { afKill(); afBusy(false); afKeep(m.res, start ? 'Refined.' : 'Finished.', pick, !!start); return; }
    af('bar').style.width = Math.round(100 * m.p) + '%'; af('status').textContent = m.t; if (m.m) autofit.best = m.m;
  };
  w.postMessage({ x: d.x, y: d.y, freq: d.freq, opt: o, start: start || null }, ports);
}
function afStop() { afKill(); afBusy(false); if (autofit.best) afKeep(EPRfit.refineOnly(autofit.data.x, autofit.data.y, autofit.data.freq, autofit.best, autofit.opt), 'Stopped; showing the best model so far.'); else { af('status').textContent = 'Stopped.'; if (autofit.session) { autofit.data = autofit.session.data; autofit.opt = autofit.session.opt; } } }
function afRefineManual() {
  if (document.getElementById('simparam').children.length) eprsim();
  if (typeof r === 'undefined' || !r || !r.length) { alert('Set up a simulation in MANUAL INPUT or TEXT INPUT first.'); return; }
  afRun({ radicals: EPRfit.fromVisual(r).map(function (q) { return { g: q.g, w: q.w, nuclei: q.nuclei, kiv: q.kiv }; }) });
}
function fmtErr(v, e, d) { return v.toFixed(d) + (isFinite(e) ? ' ± ' + (e < Math.pow(10, -d) ? '<' + Math.pow(10, -d).toFixed(d) : e.toFixed(d)) : ''); }
function afKeep(res, msg, k, mine) {                 // store a fitted model in the list and show it
  var S = autofit.session, d = autofit.data, same = S && S.data.name === d.name && S.data.freq === d.freq && S.data.x.length === d.x.length && S.data.x[0] === d.x[0] && S.data.x[d.x.length - 1] === d.x[d.x.length - 1];
  if (k !== undefined) S.list[k].res = res;
  else if (res.ranking) {
    S = autofit.session = { data: d, opt: autofit.opt, ranking: res.ranking, list: res.ranking.filter(function (a, i) { return i < 10 || a.selected; }).map(function (a) { return { label: a.label, k: a.k, r2: a.r2, dBIC: a.dBIC, selected: a.selected, model: a.model, res: null }; }) };
    k = Math.max(0, S.list.findIndex(function (v) { return v.selected; })); S.list[k].res = res;
  } else {
    if (!mine || !same) S = autofit.session = { data: d, opt: autofit.opt, ranking: null, list: [] };
    S.list.push({ label: res.label, k: res.k, r2: res.r2, dBIC: null, mine: mine, res: res }); k = S.list.length - 1;
  }
  af('status').textContent = msg; afShow(k); showResult();
}
function afVariant(k) {                              // switch to another model of the list
  var S = autofit.session; if (!S || !S.list.length) return; k = (k + S.list.length) % S.list.length;
  if (!(graphDiv.data || []).some(function (t) { return t.name === S.data.name; })) { alert('These models belong to the spectrum “' + S.data.name + '”, which is no longer shown. Load it again or start a new search.'); return; }
  if (S.list[k].res) { if (af('stop').style.display !== 'none') { afKill(); afBusy(false); } autofit.data = S.data; autofit.opt = S.opt; af('status').textContent = 'Showing model ' + (k + 1) + ' of ' + S.list.length + '.'; afShow(k); } else afRun(S.list[k].model, k);
}
function afShow(cur) {
  var S = autofit.session, res = S.list[cur].res; S.current = cur; autofit.result = res;
  // plot: fit, residual, single species
  var B = Array.from(res.x), mk = function (y, name, vis, col) { return { line: { color: col, width: 1.6 }, x: B, y: Array.from(y), text: B.map(function (b) { return (6.626069e-34 * autofit.data.freq / (b * 9.274010e-28)).toPrecision(7); }), mode: 'lines', type: 'scatter', name: name, visible: vis }; };
  var span = Math.max.apply(null, res.fit) - Math.min.apply(null, res.fit), low = Math.min.apply(null, autofit.data.y), tr = [mk(res.fit, 'simulation autofit', true, '#d55e00'), mk(res.residual.map(function (v) { return v + low - 0.12 * span; }), 'residual (shifted)', true, '#8a96a3')];
  if (res.components.length > 1) res.components.forEach(function (c, k) { tr.push(mk(c, 'autofit radical ' + (k + 1), 'legendonly')); });
  // the other models that were already fitted stay in the legend; what the user switched on or off is remembered
  S.list.forEach(function (v, k) { if (v.res && k !== cur) tr.push(mk(v.res.fit, 'autofit model ' + (k + 1) + ': ' + v.label, 'legendonly', ['#7a4fa3', '#2a7f62', '#b8860b', '#c2185b', '#00838f'][k % 5])); });
  graphDiv.data.forEach(function (o) { tr.forEach(function (n) { if (n.name === o.name && /^autofit model|^residual/.test(n.name)) n.visible = o.visible; }); });
  swapTraces(/^(simulation|autofit|residual)/, tr);
  // tables
  var row = function (a, b) { return '<dt>' + a + '</dt><dd>' + b + '</dd>'; }, t = '<p class="sum"><b>' + res.radicals.length + (res.radicals.length > 1 ? ' radicals' : ' radical') + '</b>, R² = ' + res.r2.toFixed(5) + ', misfit ' + (100 * res.nrmsd).toFixed(2) + ' % of the spectrum height';
  if (res.ms) t += '<br><small>' + (res.ms / 1000).toFixed(res.ms < 9950 ? 1 : 0) + ' s, ' + res.fits + ' fits</small>'; t += '</p>';
  if (res.phase) t += '<p class="msg">Phase error of the lock-in detection: <b>' + fmtErr(res.phase, res.phaseErr, 1) + '°</b>. It was fitted together with the spectrum and applies to all radicals.' + (Math.abs(res.phase) > 5 ? ' Correct the phase of the measurement if you can.' : '') + ' <small>“Copy to manual input” does not transfer it.</small></p>';
  if (res.excess > 1.12) t += res.excess > 3 ? '<div class="caution">The misfit is ' + res.excess.toFixed(1) + ' times the random noise of the data, so this model does not describe everything in the spectrum. Look for structure in the residual. Possible reasons: another radical, a different set of nuclei, overmodulation, saturation, field drift during accumulation, or smoothed data.</div>' : '<p><small>The misfit is ' + res.excess.toFixed(2) + ' times the random noise of the data. Look for structure in the residual.</small></p>';
  if (autofit.opt && autofit.opt.modG && res.radicals.some(function (q) { return autofit.opt.modG > 0.5 * q.w; })) t += '<p><small>The modulation amplitude (' + autofit.opt.modG + ' G) is more than half of the narrowest line width. The fit corrects for it, but the widths depend on this correction.</small></p>';
  if (res.warning) t += '<p class="msg bad">' + res.warning + '</p>';
  if (res.radicals.length > 3) t += '<div class="caution">This model has ' + res.radicals.length + ' radicals. Check that every one of them makes chemical sense, that the residual looks like noise, and how a search limited to 3 compares. Extra radicals can compensate for a wrong line shape or baseline.</div>';
  if (S.list.length > 1) {
    t += '<div class="spec"><h3><span>Models</span><span>' + (cur + 1) + ' of ' + S.list.length + '</span></h3><div class="btns"><button class="button" onclick="afVariant(' + (cur - 1) + ')">Previous</button><button class="button" onclick="afVariant(' + (cur + 1) + ')">Next</button></div><table><thead><tr><th>Model</th><th>Par.</th><th>R²</th><th>ΔBIC</th></tr></thead><tbody>';
    S.list.forEach(function (a, k) { t += '<tr' + (k === cur ? ' class="sel" aria-current="true"' : '') + ' onclick="afVariant(' + k + ')"><td>' + (k + 1) + '. ' + a.label + (a.selected ? ' <small>(automatic choice)</small>' : a.mine ? ' <small>(your model)</small>' : '') + '</td><td>' + (a.k || '') + '</td><td>' + a.r2.toFixed(4) + '</td><td>' + (a.dBIC === null ? '–' : a.dBIC.toFixed(1)) + '</td></tr>'; });
    t += '</tbody></table><small>Click a model to show it; the list stays, and models already shown remain in the plot legend. With ΔBIC below 10 a model cannot be excluded.<br>| separates radicals; * m-dependent width (partly averaged anisotropy); C = carbon at natural <sup>13</sup>C abundance</small></div>';
  }
  res.radicals.forEach(function (q, k) {
    t += '<div class="spec"><h3><span>Radical ' + (k + 1) + '</span><span>' + q.amount.toFixed(1) + ' %</span></h3><dl>' + row('g' + (q.g.length > 1 ? (q.g.length === 2 ? ' (⊥, ∥)' : ' (x, y, z)') : ''), q.g.map(function (g, i) { return fmtErr(g, q.gErr[i], 5); }).join('<br>')) + row('width', fmtErr(q.w, q.wErr, 3) + ' G') + row('Lorentzian', q.lor.toFixed(0) + ' %');
    q.nuclei.forEach(function (n) { t += row('a (' + (n.n > 1 ? n.n + ' ' : '') + (n.el || 'I=' + n.I) + ')', n.A.map(function (a, i) { return fmtErr(a, n.err[i], 3); }).join('<br>') + ' G'); });
    if (autofit.opt && autofit.opt.elements && autofit.opt.elements.indexOf('N') >= 0) { var nN = q.nuclei.reduce(function (s, n) { return s + (n.el === 'N' ? n.n : 0); }, 0); if (nN !== 1) t += row('note', nN ? nN + ' nitrogen nuclei: possible for some adducts, but check the chemistry' : 'no nitrogen: not a nitroxide or a nitrone spin adduct'); }
    if (q.kiv) t += row('B', fmtErr(q.kiv.B, q.kiv.BErr, 3) + ' G') + row('C', fmtErr(q.kiv.C, q.kiv.CErr, 3) + ' G'); t += '</dl></div>';
  });
  af('result').innerHTML = t; af('after').style.display = 'block';
}
function afToManual() {
  var res = autofit.result; if (!res) return; var list = EPRfit.toVisual(res), amp = 0, i; for (i = 0; i < res.fit.length; i++) amp = Math.max(amp, Math.abs(res.fit[i] - res.baseline[i]));
  document.getElementById('freqGHz2').value = af('freq').value; document.getElementById('freqGHz3').value = af('freq').value; document.getElementById('intensity').value = +amp.toPrecision(5);
  simMode('maneprinput'); fillManual(list); openTab(3); eprsim();
}
function afReport() {
  var q = autofit.result; if (!q) return; var d = autofit.data, S = autofit.session;
  download(document.getElementById('filename').value + '_autofit.json', JSON.stringify({ program: 'visualEPR / eprfit ' + EPRfit.version, spectrum: d.name, frequencyGHz: d.freq / 1e9, fieldRangeG: [d.x[0], d.x[d.x.length - 1]], settings: autofit.opt, R2: q.r2, misfitPercent: 100 * q.nrmsd, misfitOverNoise: q.excess, phaseDegrees: q.phase || 0, phaseError: q.phaseErr, shownModel: S.list[S.current].label, radicals: q.radicals, textInput: EPRfit.toVisual(q), otherFittedModels: S.list.filter(function (v, k) { return v.res && k !== S.current; }).map(function (v) { return { model: v.label, R2: v.res.r2, misfitPercent: 100 * v.res.nrmsd, radicals: v.res.radicals }; }), alternatives: (S.ranking || []).map(function (a) { return { model: a.label, parameters: a.k, R2: a.r2, dBIC: a.dBIC, selected: a.selected }; }) }, null, 1));
}


/* ---- anisotropy panel: function used, parameters, plot, downloads ---- */
var anisoData = null;
function anTensor(v) { return v.length === 1 ? [v[0], v[0], v[0]] : v.length === 2 ? [v[0], v[0], v[1]] : v.slice(); }
function anField(g, f) { return 6.626069e-34 * f / (g * 9.274010e-28); }
/* effective g, splitting and line fields for one orientation (same expressions as the fitting engine) */
function anOrient(q, th, ph, f) {
  var g = anTensor(q.g), l2 = [Math.pow(Math.sin(th) * Math.cos(ph), 2), Math.pow(Math.sin(th) * Math.sin(ph), 2), Math.pow(Math.cos(th), 2)];
  var g2 = 0, i; for (i = 0; i < 3; i++) g2 += g[i] * g[i] * l2[i];
  return { g: Math.sqrt(g2), B: anField(Math.sqrt(g2), f), a: q.nuclei.map(function (n) { var A = anTensor(n.A), s = 0; for (var i = 0; i < 3; i++) s += Math.pow(g[i], 4) * A[i] * A[i] * l2[i]; return Math.sqrt(s) / g2; }) };
}
function anMs(n) { var iso = EPRfit.ELEMENTS[n.el], I = iso ? iso[0][0] || iso[1][0] : n.I, F = n.n * I, m = []; for (var k = F; k >= -F - 1e-9; k--) m.push(k); return m; }
function anMain(q) { var b = -1, v = 0; q.nuclei.forEach(function (n, j) { if (n.el === 'C') return; var z = Math.max.apply(null, n.A) * Math.max.apply(null, anMs(n)); if (z > v) { v = z; b = j; } }); return b; }
function anKind(q) { return q.g.length > 1 || q.nuclei.some(function (n) { return n.A.length > 1; }) ? 'powder' : q.kiv ? 'width' : 'none'; }
/* collect everything that is shown and saved */
function anCollect(src) {
  var rad, f, name;
  if (src === 'fit') { if (!autofit.result) return null; rad = autofit.result.radicals; f = autofit.data.freq; name = 'automatic fit of ' + autofit.data.name; }
  else { if (typeof r === 'undefined' || !r || !r.length) return null; rad = EPRfit.fromVisual(r); f = Number(freq); name = 'current simulation'; }
  var P = [], T = [], out = { source: name, freq: f, radicals: rad, params: P, tables: T };
  rad.forEach(function (q, k) {
    var kind = anKind(q), R = 'Radical ' + (k + 1), add = function (p, v, e, u, d) { P.push([R, p, d === undefined ? v : v.toFixed(d), e === undefined || !isFinite(e) ? '' : e.toPrecision(2), u]); };
    add('model', kind === 'powder' ? 'orientation-dependent resonance field' : kind === 'width' ? 'm-dependent line width' : 'isotropic, constant line width', undefined, '');
    add('amount', q.amount, undefined, '%', 2);
    var gn = q.g.length === 1 ? ['g(iso)'] : q.g.length === 2 ? ['g perpendicular', 'g parallel'] : ['gx', 'gy', 'gz'], g3 = anTensor(q.g);
    q.g.forEach(function (g, i) { add(gn[i], g, q.gErr && q.gErr[i], '', 6); add('field of ' + gn[i], anField(g, f), undefined, 'G', 3); });
    if (q.g.length > 1) { add('g average', (g3[0] + g3[1] + g3[2]) / 3, undefined, '', 6); add('g anisotropy (max - min)', Math.max.apply(null, g3) - Math.min.apply(null, g3), undefined, '', 6); }
    q.nuclei.forEach(function (n, j) {
      var A3 = anTensor(n.A), lab = n.n + ' x ' + (n.el || 'I=' + n.I), an = n.A.length === 1 ? ['a'] : n.A.length === 2 ? ['A perpendicular', 'A parallel'] : ['Ax', 'Ay', 'Az'], gi = n.A.length === 1 ? [(g3[0] + g3[1] + g3[2]) / 3] : n.A.length === 2 ? [(g3[0] + g3[1]) / 2, g3[2]] : g3;
      n.A.forEach(function (a, i) { add(an[i] + ' (' + lab + ')', a, n.err && n.err[i], 'G', 4); add(an[i] + ' (' + lab + ')', a * gi[i] * 9.274010e-24 / 6.626069e-34 * 1e-10, undefined, 'MHz', 3); });
      if (n.A.length > 1) add('A average (' + lab + ')', (A3[0] + A3[1] + A3[2]) / 3, undefined, 'G', 4);
    });
    if (kind === 'width') { add('A (width of the line m = 0)', q.w, q.wErr, 'G', 4); add('B', q.kiv.B, q.kiv.BErr, 'G', 4); add('C', q.kiv.C, q.kiv.CErr, 'G', 4); } else add('line width (peak to peak)', q.w, q.wErr, 'G', 4);
    add('Lorentzian share', q.lor, undefined, '%', 1);
    if (kind === 'width') {
      var n = q.nuclei[q.kiv.q], t = { radical: R, kind: kind, head: ['m', 'field / G', 'width / G', 'relative line height'], rows: [] }, B0 = anField(q.g[0], f), I2 = anMs(n), W = I2.map(function (m) { return Math.max(q.w + q.kiv.B * m + q.kiv.C * m * m, 0.1 * q.w); }), wmin = Math.min.apply(null, W);
      I2.forEach(function (m, i) { t.rows.push([m, +(B0 - n.A[0] * m).toFixed(3), +W[i].toFixed(4), +Math.pow(wmin / W[i], 2).toFixed(4)]); });
      if (n.n > 1) t.head[3] += ' (without multiplicity)'; T.push(t);
    }
    if (kind === 'powder') {
      var jm = anMain(q), nm = jm >= 0 ? q.nuclei[jm] : null, ms = nm ? anMs(nm) : [0], tt = { radical: R, kind: kind, ms: ms, head: ['plane', 'theta / deg', 'g effective'].concat(nm ? ['a effective / G'] : [], ms.map(function (m) { return 'field m=' + m + ' / G'; })), rows: [] };
      [['z-x', 0], ['z-y', Math.PI / 2]].forEach(function (pl) { for (var d = 0; d <= 90; d++) { var o = anOrient(q, d * Math.PI / 180, pl[1], f); tt.rows.push([pl[0], d, +o.g.toFixed(6)].concat(nm ? [+o.a[jm].toFixed(4)] : [], ms.map(function (m) { return +(o.B - (nm ? o.a[jm] * m : 0)).toFixed(3); }))); } });
      T.push(tt);
    }
  });
  return out;
}
var anFormula = {
  width: '<b>Function used:</b> &Delta;<i>B</i><sub>pp</sub>(<i>m</i>) = <i>A</i> + <i>B&thinsp;m</i> + <i>C&thinsp;m</i><sup>2</sup> &nbsp; (Kivelson; fast tumbling in solution)',
  powder: '<b>Function used:</b> <i>B</i><sub>res</sub>(&theta;,&phi;) = <i>h&nu;</i> / (<i>g</i><sub>eff</sub> <i>&mu;</i><sub>B</sub>) &minus; &Sigma; <i>a</i><sub>eff</sub> <i>m</i>, averaged over all orientations<br><i>g</i><sub>eff</sub><sup>2</sup> = <i>g</i><sub>x</sub><sup>2</sup> sin<sup>2</sup>&theta; cos<sup>2</sup>&phi; + <i>g</i><sub>y</sub><sup>2</sup> sin<sup>2</sup>&theta; sin<sup>2</sup>&phi; + <i>g</i><sub>z</sub><sup>2</sup> cos<sup>2</sup>&theta;<br><i>a</i><sub>eff</sub><sup>2</sup> = (<i>g</i><sub>x</sub><sup>4</sup><i>A</i><sub>x</sub><sup>2</sup> sin<sup>2</sup>&theta; cos<sup>2</sup>&phi; + <i>g</i><sub>y</sub><sup>4</sup><i>A</i><sub>y</sub><sup>2</sup> sin<sup>2</sup>&theta; sin<sup>2</sup>&phi; + <i>g</i><sub>z</sub><sup>4</sup><i>A</i><sub>z</sub><sup>2</sup> cos<sup>2</sup>&theta;) / <i>g</i><sub>eff</sub><sup>4</sup>',
  none: '<b>No anisotropy function:</b> one <i>g</i> value, one coupling per nucleus and the same width for every line'
};
var anHelpText = '<p><b>In short:</b> use <i>B</i> and <i>C</i> for solutions, and the <i>g</i> and <i>A</i> tensors for frozen or powder samples.</p>' +
'<h5><i>g</i> tensor</h5><p>The <i>g</i> value sets the field at which a radical absorbs: <i>B</i> = <i>h&nu;</i> / (<i>g&mu;</i><sub>B</sub>). It depends on how the molecule is turned in the magnetic field, so one number is not enough. <i>g</i><sub>x</sub>, <i>g</i><sub>y</sub> and <i>g</i><sub>z</sub> are the values with the field along the three axes of the radical.</p>' +
'<ul><li><b>Isotropic:</b> three equal values. <b>Axial:</b> two equal values (<i>g</i>&perp;, <i>g</i>&parallel;). <b>Rhombic:</b> three different values.</li><li><b>Powder or frozen sample:</b> all orientations are present, so all three values shape the spectrum. Example at 9.86 GHz: <i>g</i><sub>x</sub> = 2.0088 absorbs at 3506.9 G and <i>g</i><sub>z</sub> = 2.0022 at 3518.5 G.</li><li><b>Liquid:</b> fast tumbling leaves only the average.</li></ul><p>The <i>A</i> tensor describes the hyperfine splitting in the same way.</p>' +
'<h5><i>A</i>, <i>B</i> and <i>C</i>: line widths in solution</h5><p>In a liquid, tumbling does not average the anisotropy completely. What remains broadens each hyperfine line differently: width(<i>m</i>) = <i>A</i> + <i>Bm</i> + <i>Cm</i><sup>2</sup>.</p>' +
'<ul><li><b><i>A</i></b> is the width of the middle line (<i>m</i> = 0). It is not the hyperfine coupling.</li><li><b><i>B</i></b> makes the low-field and high-field lines differ. It comes from the <i>g</i> and hyperfine anisotropy acting together. Here <i>m</i> = +1 is the low-field line, so a negative <i>B</i> means that the high-field line is the broadest.</li><li><b><i>C</i></b> broadens both outer lines equally. It comes from the hyperfine anisotropy.</li></ul><p>For fast tumbling, <i>B</i> and <i>C</i> grow with the rotational correlation time: a colder or more viscous sample gives larger values. They are widths in gauss, not parts of a tensor.</p>' +
'<p><b>Example: a nitroxide in solution</b> (built-in example)</p><table class="aniso"><tr><th><i>A</i> / G</th><th><i>B</i> / G</th><th><i>C</i> / G</th><th>width <i>m</i> = +1</th><th><i>m</i> = 0</th><th><i>m</i> = &minus;1</th></tr><tr><td>1.666</td><td>&minus;1.069</td><td>1.752</td><td>2.348 G</td><td>1.666 G</td><td>4.487 G</td></tr></table>';
var anHelp = '<details><summary>What do <i>B</i>, <i>C</i> and the <i>g</i> tensor mean?</summary>' + anHelpText + '</details>';
function anShow(src) {
  var d = anisoData = anCollect(src); if (!d) { alert(src === 'fit' ? 'Run a fit first.' : 'Set up a simulation first.'); return; }
  var box = document.getElementById('anisoPanel'), t = '<h3>Anisotropy</h3>Source: ' + d.source.replace(/[&<>]/g, '') + ', ' + (d.freq / 1e9).toFixed(6) + ' GHz'; box.style.display = 'block';
  var kinds = d.radicals.map(anKind); ['width', 'powder', 'none'].forEach(function (k) { var who = kinds.map(function (x, i) { return x === k ? i + 1 : 0; }).filter(Boolean); if (who.length) t += '<p><small>Radical ' + who.join(', ') + '</small><br>' + anFormula[k] + '</p>'; });
  t += '<div id="anisoPlot"></div><table class="aniso"><tr><th>Radical</th><th>Parameter</th><th>Value</th><th>Std. error</th><th>Unit</th></tr>';
  d.params.forEach(function (p, i) { var nw = !i || d.params[i - 1][0] !== p[0]; t += '<tr' + (nw ? ' class="new"' : '') + '><td>' + (nw ? p[0].replace('Radical ', '') : '') + '</td><td>' + p[1] + '</td><td>' + p[2] + '</td><td>' + p[3] + '</td><td>' + p[4] + '</td></tr>'; }); t += '</table>';
  d.tables.filter(function (x) { return x.kind === 'width'; }).forEach(function (x) { t += '<p><b>' + x.radical + ': lines</b></p><table class="aniso"><tr>' + x.head.map(function (c) { return '<th>' + c + '</th>'; }).join('') + '</tr>' + x.rows.map(function (w) { return '<tr>' + w.map(function (c) { return '<td>' + c + '</td>'; }).join('') + '</tr>'; }).join('') + '</table>'; });
  t += anHelp + '<p><button class="button" onclick="anSaveParams()">Download parameters (CSV)</button> ' + (d.tables.length ? '<button class="button" onclick="anSaveFunction()">Download function (CSV)</button> <button class="button" onclick="anSavePlot()">Download plot (SVG)</button> ' : '') + '<button class="button" onclick="document.getElementById(\'anisoPanel\').style.display=\'none\'">Close</button></p>';
  box.innerHTML = t; anPlot(d); box.scrollIntoView({ behavior: 'smooth', block: 'start' });
}
function anPlot(d) {
  var el = document.getElementById('anisoPlot'); if (!d.tables.length) return;
  var col = ['#1f77b4', '#d55e00', '#2a7f62', '#7a4fa3', '#8c6d1f'], tr = [], anyP = d.tables.some(function (t) { return t.kind === 'powder'; }), anyW = d.tables.some(function (t) { return t.kind === 'width'; });
  d.tables.forEach(function (t) {
    var k = Number(t.radical.replace('Radical ', '')) - 1, c = col[k % 5];
    if (t.kind === 'width') {
      var q = d.radicals[k], M = t.rows.map(function (x) { return x[0]; }), mx = Math.max.apply(null, M), X = [], Y = []; for (var i = 0; i <= 60; i++) { var m = -mx + 2 * mx * i / 60; X.push(m); Y.push(q.w + q.kiv.B * m + q.kiv.C * m * m); }
      tr.push({ x: X, y: Y, mode: 'lines', line: { color: c, width: 1.5 }, name: t.radical + ': A + Bm + Cm²', xaxis: 'x', yaxis: 'y' }, { x: M, y: t.rows.map(function (x) { return x[2]; }), mode: 'markers', marker: { color: c, size: 10 }, name: t.radical + ': lines', xaxis: 'x', yaxis: 'y' });
    } else {
      var o = t.head.length - t.ms.length;
      [['z-x', 'solid'], ['z-y', 'dash']].forEach(function (p) { t.ms.forEach(function (m, j) { var R = t.rows.filter(function (x) { return x[0] === p[0]; }); tr.push({ x: R.map(function (x) { return x[1]; }), y: R.map(function (x) { return x[o + j]; }), mode: 'lines', line: { color: c, dash: p[1], width: 1.8 }, name: t.radical + ', ' + p[0] + ' plane', showlegend: j === 0, legendgroup: t.radical + p[0], hovertemplate: 'θ %{x}°, %{y:.2f} G, m = ' + m, xaxis: anyW ? 'x2' : 'x', yaxis: anyW ? 'y2' : 'y' }); }); });
    }
  });
  var wx = { title: 'm (positive = low field)', dtick: 1, zeroline: false, autorange: 'reversed' }, wy = { title: 'line width / G', rangemode: 'tozero' }, px = { title: 'angle θ between field and z axis / degrees', range: [0, 90], dtick: 15, zeroline: false }, py = { title: 'resonance field / G' }, L = { height: 380, margin: { t: 30, r: 20 }, legend: { orientation: 'h', y: 1.15 } };
  if (anyW && anyP) { L.xaxis = Object.assign(wx, { domain: [0, 0.42] }); L.yaxis = wy; L.xaxis2 = Object.assign(px, { domain: [0.56, 1] }); L.yaxis2 = Object.assign(py, { anchor: 'x2' }); } else { L.xaxis = anyP ? px : wx; L.yaxis = anyP ? py : wy; }
  Plotly.newPlot(el, tr, L, { responsive: true });
}
function anCsv(v) { v = String(v); return /[",\n]/.test(v) ? '"' + v.replace(/"/g, '""') + '"' : v; }
function anName(s) { return document.getElementById('filename').value + s; }
function anSaveParams() { var d = anisoData, L = [['source', d.source], ['microwave frequency (GHz)', d.freq / 1e9], [], ['radical', 'parameter', 'value', 'standard error', 'unit']].concat(d.params); download(anName('_anisotropy_parameters.csv'), L.map(function (x) { return x.map(anCsv).join(','); }).join('\n')); }
function anSaveFunction() {
  var d = anisoData, L = [['source', d.source], ['microwave frequency (GHz)', d.freq / 1e9]];
  d.tables.forEach(function (t) { L.push([], [t.radical, t.kind === 'width' ? 'width(m) = A + B*m + C*m^2' : 'field(theta,phi) = h*nu/(g_eff*muB) - a_eff*m'], t.head); L = L.concat(t.rows); });
  download(anName('_anisotropy_function.csv'), L.map(function (x) { return x.map(anCsv).join(','); }).join('\n'));
}
function anSavePlot() { saveImage(document.getElementById('anisoPlot'), { format: 'svg', width: 900, height: 450, filename: anName('_anisotropy') }); }


/* ---- layout, separate window, help, examples ---- */
var panelWin = null, panelIds = null;
/* the scripts look elements up by id, name or selector; while the panel lives in its own window, look there as well */
(function () {
  var D = document, gi = D.getElementById.bind(D), gn = D.getElementsByName.bind(D), qs = D.querySelector.bind(D), qa = D.querySelectorAll.bind(D);
  function P() { return panelWin && !panelWin.closed ? panelWin.document : null; }
  D.getElementById = function (i) { return gi(i) || (P() ? P().getElementById(i) : null); };
  D.getElementsByName = function (n) { var a = gn(n); return P() ? Array.from(a).concat(Array.from(P().getElementsByName(n))) : a; };
  D.querySelector = function (s) { return qs(s) || (P() ? P().querySelector(s) : null); };
  D.querySelectorAll = function (s) { var a = qa(s); return P() ? Array.from(a).concat(Array.from(P().querySelectorAll(s))) : a; };
})();
function keepIdGlobals(root) {                      // a few old functions use element ids as global variables
  root.querySelectorAll('[id]').forEach(function (e) {
    var id = e.id; if (Object.prototype.hasOwnProperty.call(window, id) || !/^[A-Za-z_$][\w$]*$/.test(id)) return;
    Object.defineProperty(window, id, { configurable: true, get: function () { return document.getElementById(id); }, set: function (v) { Object.defineProperty(window, id, { value: v, writable: true, configurable: true, enumerable: true }); } });
  });
}
/* inline handlers belong to the window that first ran them: renew them after every move */
function renewHandlers(root) { [root].concat(Array.from(root.querySelectorAll('*'))).forEach(function (e) { Array.from(e.attributes).forEach(function (a) { if (/^on/.test(a.name)) e.setAttribute(a.name, a.value); }); }); }
function detachPanel() {
  if (panelWin && !panelWin.closed) { panelWin.focus(); return; }
  var w = window.open('', 'visualEPR_panel', 'popup=yes,width=480,height=' + Math.min(900, screen.availHeight - 60)); if (!w) { alert('The browser blocked the new window. Allow pop-ups for this page and try again.'); return; }
  var d = w.document, panel = document.getElementById('input_stuff'); d.title = 'visualEPR – processing'; d.head.innerHTML = '<meta name="viewport" content="width=device-width, initial-scale=1">'; d.body.innerHTML = '';
  document.head.querySelectorAll('style').forEach(function (s) { d.head.appendChild(d.importNode(s, true)); });
  d.body.className = 'panelWindow'; dropTarget(d); keepIdGlobals(panel);
  Object.keys(window).forEach(function (k) { if (!(k in w)) try { Object.defineProperty(w, k, { configurable: true, get: function () { return window[k]; } }); } catch (e) { /* not needed */ } });
  panelWin = w; d.body.appendChild(d.adoptNode(panel)); renewHandlers(panel); document.body.classList.add('detached');
  w.addEventListener('pagehide', attachPanel); d.getElementById('detachBtn').textContent = 'Back to main window';
  var t = setInterval(function () { if (!panelWin) clearInterval(t); else if (panelWin.closed) { clearInterval(t); attachPanel(); } }, 700);
  fitGraph();
}
function attachPanel() {
  if (!panelWin) return; var w = panelWin, p = w.document && w.document.getElementById('input_stuff'); panelWin = null;
  if (p) { document.getElementById('wsPanel').appendChild(document.adoptNode(p)); renewHandlers(p); }
  document.body.classList.remove('detached'); var b = document.getElementById('detachBtn'); if (b) b.textContent = 'Open in separate window'; if (!w.closed) w.close(); fitGraph();
}
function togglePanelWindow() { if (panelWin && !panelWin.closed) attachPanel(); else detachPanel(); }
function reloadApp() { if (panelWin) attachPanel(); window.location.reload(); }
function fitGraph() { clearTimeout(fitGraph.t); fitGraph.t = setTimeout(function () { ['graphDiv', 'anisoPlot'].forEach(function (i) { var g = document.getElementById(i); if (g && g.data && g.offsetWidth) Plotly.Plots.resize(g); }); }, 80); }
window.addEventListener('beforeunload', function () { if (panelWin && !panelWin.closed) panelWin.close(); });
document.addEventListener('DOMContentLoaded', function () {
  // section headings are links to '#input_stuff': do not let them scroll the spectrum away
  document.getElementById('input_stuff').addEventListener('click', function (e) { var a = e.target.closest && e.target.closest('a'); if (a && /^#/.test(a.getAttribute('href') || '')) e.preventDefault(); });
  if (window.ResizeObserver) new ResizeObserver(fitGraph).observe(document.getElementById('wsView'));
  ['reportData', 'show_spectra'].forEach(function (n) { var old = window[n]; window[n] = function () { if (!document.body.classList.contains('loaded')) setTimeout(function () { window.scrollTo(0, 0); }, 0); autofit.modG = autofit.modPending || 0; autofit.modPending = 0; document.body.classList.add('loaded'); var v = old.apply(this, arguments); af('mod').value = autofit.modG || ''; af('freq').value = document.getElementById('freqGHz').value; af('trace').innerHTML = ''; afTraces(); fitGraph(); fileDone(n === 'reportData' ? arguments[3].map(String) : arguments[1].map(function (q) { return q.title; })); return v; }; });
  var oldReplot = window.replot; window.replot = function () { var some = Array.prototype.some.call(document.querySelectorAll('#input_stuff input[type=file]'), function (e) { return e.files.length; }); if (some || !autofit.example) oldReplot(); else loadExample(autofit.example); }; var oldShow = window.show; window.show = function (i) { if (i === 'graphDiv') { document.body.classList.add('loaded'); document.getElementById(i).style.cssText = 'display:block;position:relative'; } else oldShow(i); };
  if (window.EPR_EXAMPLES) { var s = document.getElementById('exampleSel'); Object.keys(EPR_EXAMPLES).forEach(function (k) { var o = document.createElement('option'); o.value = k; o.text = EPR_EXAMPLES[k].title; s.appendChild(o); }); }
  var q = /[?&]example=(\w+)/.exec(location.search); if (q && window.EPR_EXAMPLES && EPR_EXAMPLES[q[1]]) loadExample(q[1]);
});
function loadExample(k) {
  var e = window.EPR_EXAMPLES && EPR_EXAMPLES[k]; if (!e) return; autofit.modPending = e.modG;
  if (graphDiv.data) Plotly.purge(graphDiv); annotations.length = 0; autofit.example = k;
  reportData(e.y.map(function (_, i) { return +(e.x0 + i * e.dx).toFixed(4); }), [e.y.slice()], e.freqGHz * 1e9, [e.name], [0]);
  document.querySelectorAll('[name="af_el"]').forEach(function (b) { b.checked = e.elements.indexOf(b.value) >= 0; }); af('regime').value = e.regime; af('maxrad').value = e.maxRadicals; af('maxnuc').value = e.maxNuclei || 4; af('maxeq').value = e.maxEquiv || 12; af('tol').value = e.tolerance || 0.5; af('zoom').checked = false; afCost();
  openTab(4); af('status').textContent = 'Example loaded with suitable settings. Click “Find simplest model”.'; af('result').innerHTML = ''; autofit.session = autofit.result = null; af('after').style.display = 'none'; document.getElementById('anisoPanel').style.display = 'none';
}
function helpAnisotropy() {
  var b = document.getElementById('anisoPanel'); b.style.display = 'block'; b.innerHTML = '<h3>Anisotropy: what the parameters mean</h3>' + anHelpText + '<p><button class="button" onclick="document.getElementById(\'anisoPanel\').style.display=\'none\'">Close</button></p>'; b.scrollIntoView({ behavior: 'smooth', block: 'start' }); if (panelWin) window.focus();
}

/* ---- page behaviour: tabs, opening files, forms, plotting helpers ---- */
var TABS = ['', 'eprspectra_input_param', 'spectraoptions_param', 'eprsim_param', 'autofit_param', 'export_options'];
function openTab(n) {
  hidename('inputbox', n); document.getElementById(TABS[n]).style.display = 'block'; if (n === 4) afTraces();
  document.querySelectorAll('[data-tab]').forEach(function (b) { var on = Number(b.dataset.tab) === n; b.setAttribute('aria-selected', on); b.tabIndex = on ? 0 : -1; });
}
function simMode(id) {
  ['maneprinput', 'texteprinput', 'vizeprinput'].forEach(function (i) { document.getElementById(i).style.display = i === id ? 'block' : 'none'; });
  document.querySelectorAll('[data-m]').forEach(function (b) { b.setAttribute('aria-pressed', b.dataset.m === id); });
}

/* ---- open files: the format follows from the file name; several data sets are read one after the other ---- */
var fileQueue = [], fileBusy = null, filePending = [];
function fileMsg(t, bad) { ['startMsg', 'loadMsg'].forEach(function (i) { var e = document.getElementById(i); e.textContent = t || ''; if (i === 'loadMsg') e.classList.toggle('bad', !!bad); }); }
function putFile(id, f) { var e = document.getElementById(id); if (!f) { e.value = ''; return; } var d = new DataTransfer(); d.items.add(f); e.files = d.files; }
/* two-column text (field, intensity) becomes the three-column layout that viz_spectra reads; everything else is unchanged */
function threeColumns(s) {
  var L = s.split(/\r?\n/).map(function (l) { return l.trim().split(/\s*[\s;,]\s*/); }), num = function (a) { return a.every(function (v) { return v !== '' && isFinite(Number(v)); }); }, D = L.filter(num);
  if (D.length < 16 || D.filter(function (a) { return a.length === 2; }).length < 0.95 * D.length) return s;
  return 'field (G), intensity\n\n' + D.filter(function (a) { return a.length === 2; }).map(function (a, i) { return (i + 1) + ' ' + a[0] + ' ' + a[1]; }).join('\n');
}
function openFiles(list) {
  var F = filePending.concat(Array.from(list || [])), sets = {}, jobs = [], bad = [], miss = [], calc = []; filePending = [];
  F.forEach(function (f) {
    var m = /^(.*?)(?:\.([^.]{1,5}))?$/.exec(f.name), b = m[1], e = (m[2] || '').toLowerCase(), S = sets[b] = sets[b] || {};
    if (/^(dsc|dta|ygf|par|spc)$/.test(e)) S[e] = f;
    else if (/^(ascii|txt|asc|dat)$/.test(e)) jobs.push([[['inputfile2', f]], 'readfile2']);
    else if (/^(out|log)$/.test(e)) calc.push(f);                    // ORCA or Gaussian output
    else if (/^(png|jpe?g|webp|gif|bmp)$/.test(e)) digiOpen(f);          // picture of a spectrum
    else if (e === 'eln') nbOpen(f);                                  // electronic notebook archive
    else if (e === 'csv') jobs.push([[['inputfileCSV', f]], 'readfileCSV']);
    else if (/^(jdx|dx|jcamp)$/.test(e)) jobs.push([[['inputfileJCAMP', f]], 'readfileJCAMP']);
    else if (e === 'xml') jobs.push([[['inputfileMTXML', f]], 'readfileMTXML']);
    else if (e === 'json') jobs.push([[['inputfileJSON', f]], 'readfileJSON']);
    else if (e === '') jobs.push([[['inputfileJEOL', f]], 'readfileJEOL']);
    else bad.push(f.name);
  });
  Object.keys(sets).forEach(function (b) { var S = sets[b];
    if (S.dsc && S.dta) jobs.push([[['inputfileDSC', S.dsc], ['inputfileDTA', S.dta], ['inputfileYGF', S.ygf]], 'readfileDSC']);
    else if (S.dsc || S.dta || S.ygf) { ['dsc', 'dta', 'ygf'].forEach(function (k) { if (S[k]) filePending.push(S[k]); }); miss.push(b + (S.dsc ? '.DTA' : '.DSC')); }
    if (S.par && S.spc) jobs.push([[['inputfilePAR', S.par], ['inputfileSPC', S.spc]], 'readfilePAR']);
    else if (S.par || S.spc) { filePending.push(S.par || S.spc); miss.push(b + (S.par ? '.SPC' : '.PAR')); }
  });
  if (calc.length) qcOpen(calc);
  fileQueue = fileQueue.concat(jobs);
  fileMsg((miss.length ? 'Now add ' + miss.join(', ') + '. ' : '') + (bad.length ? 'Format not recognized: ' + bad.join(', ') + '. Choose the format yourself under Load.' : ''), true);
  if (!fileBusy) nextFile();
}
function nextFile() {
  clearTimeout(fileBusy); fileBusy = null; var j = fileQueue.shift(); if (!j) return;
  var n = j[0][0][1].name; j[0].forEach(function (p) { putFile(p[0], p[1]); });
  fileBusy = setTimeout(function () { fileMsg(n + ' could not be read. Check that the file is complete and that its format matches its name.', true); nextFile(); }, 6000);
  try { window[j[1]](); } catch (e) { fileMsg(n + ' could not be read.', true); nextFile(); }
}
function fileDone(names) { if (!filePending.length) fileMsg('Loaded: ' + names.slice(0, 3).join(', ') + (names.length > 3 ? ' and ' + (names.length - 3) + ' more' : '')); if (fileBusy) setTimeout(nextFile, 0); }
function dropTarget(d) {
  var n = 0, has = function (e) { return e.dataTransfer && Array.from(e.dataTransfer.types).indexOf('Files') >= 0; };
  d.addEventListener('dragenter', function (e) { if (has(e)) { e.preventDefault(); n++; document.body.classList.add('dragging'); } });
  d.addEventListener('dragleave', function (e) { if (has(e) && --n <= 0) { n = 0; document.body.classList.remove('dragging'); } });
  d.addEventListener('dragover', function (e) { if (has(e)) e.preventDefault(); });
  d.addEventListener('drop', function (e) { if (has(e)) { e.preventDefault(); n = 0; document.body.classList.remove('dragging'); openFiles(e.dataTransfer.files); } });
}

/* ---- plot ---- */
function epLayout() {
  var jc = document.getElementById('inputfileJCAMP').files.length;   // JCAMP-DX files may have another axis
  return { showlegend: true, legend: { orientation: 'h', xanchor: 'center', x: 0.5, yanchor: 'bottom', y: 1.01, font: { size: 13 } }, modebar: { orientation: 'v', color: '#93a1ae', activecolor: '#0b5c7d' }, hovermode: 'closest', annotations: annotations, margin: { l: 60, r: 40, t: 40, b: 46 }, font: { family: 'system-ui, -apple-system, "Segoe UI", Roboto, sans-serif', size: 13, color: '#17212b' },
    colorway: ['#1f77b4', '#2a7f62', '#7a4fa3', '#b8860b', '#c2185b', '#00838f', '#5d6d7e', '#8c564b'], xaxis: { title: { text: jc ? '' : 'magnetic field / G', standoff: 8 }, gridcolor: '#edf0f3', zeroline: false, ticks: 'outside', tickcolor: '#93a1ae', tickformat: 'd' }, yaxis: { gridcolor: '#edf0f3', zerolinecolor: '#d9dfe5', exponentformat: 'power' } };
}
/* exchange all traces whose name matches re for new ones with a single redraw */
function swapTraces(re, add) { return Plotly.react(graphDiv, graphDiv.data.filter(function (t) { return !re.test(t.name); }).concat(add), graphDiv.layout); }
function dwngraph() {
  var g = function (i) { return document.getElementById(i); }, full = g('legend_show').checked, L = JSON.parse(JSON.stringify(graphDiv.layout));
  delete L.width; delete L.height; L.showlegend = full; ['xaxis', 'yaxis'].forEach(function (a) { L[a] = Object.assign(L[a] || {}, { showgrid: false, zeroline: false }); });
  Object.assign(L.xaxis, { ticks: 'outside', linewidth: 1, showline: true }); Object.assign(L.yaxis, { ticks: '', showticklabels: false });
  saveImage({ data: graphDiv.data, layout: L }, { format: g('png').checked ? 'png' : 'svg', width: Number(g('PICwidth').value), height: Number(g('PICheight').value), scale: Number(g('PICscale').value), filename: g('filename_graph').value });
}
function selecttraces() { document.getElementById('traces').innerHTML = '<ol style="padding-left:22px;margin:4px 0 12px">' + (graphDiv.data || []).map(function (t) { return '<li>' + String(t.name).replace(/[&<>]/g, '') + '</li>'; }).join('') + '</ol>'; }

/* ---- manual simulation: forms and live update ---- */
var simTimer = 0;
function simLive() {                                // simulate while typing, as soon as all numbers are valid
  cancelAnimationFrame(simTimer); simTimer = requestAnimationFrame(function () {
    var box = document.getElementById('simparam'); if (!box.children.length) return;
    var pos = { gfactor: 1, width: 1 }, ok = Array.prototype.every.call(box.querySelectorAll('input[type=number]'), function (e) { return e.value !== '' && isFinite(e.value) && (!pos[e.name] || Number(e.value) > 0.001); });
    var lists = Array.prototype.every.call(box.querySelectorAll('input[type=text]'), function (e) { return parseList(e.value).every(isFinite); });
    if (ok && lists) eprsim();
  });
}
function mkField(label, el, cls) { var l = document.createElement('label'), s = document.createElement('span'); l.className = 'field' + (cls ? ' ' + cls : ''); s.textContent = label; l.append(s, el); return l; }
function mkNum(name, value, step, min, max) { var e = document.createElement('input'); e.type = 'number'; e.name = name; if (min !== undefined) e.min = min; if (max !== undefined) e.max = max; e.step = step; e.value = value; e.oninput = simLive; return e; }
function smallInput(name, title, ph) { var e = document.createElement('input'); e.type = 'text'; e.name = name; e.placeholder = ph; e.title = title; e.oninput = simLive; return e; }
function mkButton(text, name, fn, cls) { var b = document.createElement('button'); b.type = 'button'; b.className = cls || 'button'; b.name = name; b.textContent = text; b.onclick = fn; return b; }
function addcomp() {
  var box = document.getElementById('simparam'), n = box.children.length, c = document.createElement('div'), h3 = document.createElement('h3'), g = document.createElement('div'), sp = document.createElement('div'), b = document.createElement('div');
  c.className = 'rad'; c.id = 'component' + n; h3.textContent = 'Radical ' + (n + 1); g.className = 'grid2'; sp.id = 'spinners' + n; b.className = 'btns';
  g.append(mkField('Amount / %', mkNum('percent', 100, 1, 0, 100)), mkField('g (isotropic)', mkNum('gfactor', 2.0023, 0.0001)), mkField('Line width / G', mkNum('width', 0.5, 0.01, 0)), mkField('Lorentzian / %', mkNum('lor', 100, 1, 0, 100)),
    mkField('g tensor', smallInput('gtensor', 'Optional. Two values: g perpendicular, g parallel; three values: gx, gy, gz (powder average). Leave empty for isotropic.', 'empty = isotropic'), 'full'),
    mkField('Width B, C / G', smallInput('widthBC', 'Optional. Line width = width + B*m + C*m^2 for the nucleus with the largest splitting (partly averaged anisotropy)', '0, 0'), 'full'));
  b.append(mkButton('Add nucleus', 'addAtom_btn', function () { addAtom(n); eprsim(); })); c.append(h3, g, sp, b); box.append(c);
}
function addAtom(n) {
  var a = document.createElement('div'), spin = mkNum('spin', 0.5, 0.5, 0.5, 4); a.className = 'atom';
  a.append(mkField('Nuclei', mkNum('equiv', 1, 1, 1, 18)), mkField('Element', elementSelect(spin)), mkField('Spin', spin), mkField('a / G', mkNum('hfc', 5, 0.01, 0, 1000)),
    mkField('A tensor / G', smallInput('Atensor', 'Optional. Two values: A perpendicular, A parallel; three values: Ax, Ay, Az', 'empty = isotropic'), 'full'), mkButton('Remove', 'removeAtom_btn', function () { a.remove(); eprsim(); }, 'x'));
  document.getElementById('spinners' + n).append(a);
}
function removeAtom(n) { var s = document.getElementById('spinners' + n); if (s.lastChild) s.lastChild.remove(); }
function removecomp() { var b = document.getElementById('simparam'); if (b.lastChild) b.lastChild.remove(); if (!b.children.length && graphDiv.data) swapTraces(/^simulation/, []); }

function showResult() {                             // bring the result of a fit into view inside the panel, never the page
  var s = document.getElementById('af_status'), w = s.ownerDocument.defaultView, p = document.getElementById('wsPanel');
  if (w !== window) w.scrollBy({ top: s.getBoundingClientRect().top - 60, behavior: 'smooth' }); else if (p.scrollHeight > p.clientHeight + 2) p.scrollBy({ top: s.getBoundingClientRect().top - p.getBoundingClientRect().top - 60, behavior: 'smooth' });
}
/* ---- start screen ---- */
function exampleCards() {
  var box = document.getElementById('exampleCards'); if (!box || !window.EPR_EXAMPLES) return;
  Object.keys(EPR_EXAMPLES).forEach(function (k) {
    var e = EPR_EXAMPLES[k], st = Math.max(1, Math.floor(e.y.length / 360)), mx = Math.max.apply(null, e.y), mn = Math.min.apply(null, e.y), d = '', b = document.createElement('button');
    for (var i = 0; i < e.y.length; i += st) d += (i ? 'L' : 'M') + (200 * i / e.y.length).toFixed(1) + ' ' + (58 - 56 * (e.y[i] - mn) / (mx - mn)).toFixed(1);
    b.type = 'button'; b.innerHTML = '<svg viewBox="0 0 200 60" preserveAspectRatio="none" aria-hidden="true"><path d="' + d + '"/></svg>'; b.append(e.title); b.onclick = function () { loadExample(k); }; box.append(b);
  });
}
document.addEventListener('DOMContentLoaded', function () {
  exampleCards(); openTab(1); dropTarget(document);
  document.querySelector('.tabs').addEventListener('keydown', function (e) { var s = { ArrowRight: 1, ArrowLeft: -1 }[e.key]; if (!s) return; var n = Number(e.target.dataset.tab) + s; n = n < 1 ? 5 : n > 5 ? 1 : n; openTab(n); document.querySelector('[data-tab="' + n + '"]').focus(); });
});

/* ---- messages, saving files, tutorial ---- */
var HOSTED = document.documentElement.classList.contains('hosted');   // the copy published on claude.ai runs in a restricted frame
var noticeTimer = 0;
window.alert = function (text) {
  var b = document.getElementById('notice'); if (!b) { b = document.createElement('div'); b.id = 'notice'; b.setAttribute('role', 'alert'); document.body.appendChild(b); }
  b.textContent = text; clearTimeout(noticeTimer); noticeTimer = setTimeout(function () { b.textContent = ''; }, 8000); if (panelWin && !panelWin.closed) window.focus();
};
var saver = HOSTED && window.claude && window.claude.use ? window.claude.use('downloads').catch(function () { return null; }) : Promise.resolve(null);
function newDialog(cls) { var d = document.createElement('dialog'); d.className = cls || ''; d.addEventListener('close', function () { d.remove(); }); document.body.appendChild(d); return d; }
function closeButton(d) { var c = document.createElement('button'); c.className = 'button'; c.textContent = 'Close'; c.onclick = function () { d.close(); }; return c; }
/* where the browser frame does not allow downloads, show the content so that it can be copied */
function showContent(name, text, url) {
  var d = newDialog(), h = document.createElement('h3'), p = document.createElement('p'), r = document.createElement('div'); h.textContent = name; r.className = 'btns'; d.append(h, p);
  if (url) { p.textContent = 'This page cannot save files directly. Right-click the picture (on a phone, press and hold) to save or copy it.'; var m = document.createElement('img'); m.src = url; m.alt = name; d.append(m); }
  else {
    p.textContent = 'This page cannot save files directly. Copy the text and paste it into a file with this name.'; var t = document.createElement('textarea'); t.readOnly = true; t.value = text; t.setAttribute('aria-label', name); d.append(t);
    var c = document.createElement('button'); c.className = 'button primary'; c.textContent = 'Copy'; c.onclick = function () { navigator.clipboard.writeText(text).then(function () { c.textContent = 'Copied'; }, function () { t.select(); p.textContent = 'Press Ctrl+C (Cmd+C on a Mac) to copy the selected text.'; }); }; r.append(c);
  }
  r.append(closeButton(d)); d.append(r); d.showModal();
}
function hostedSave(name, data, text, url) {
  var wait = new Promise(function (ok) { setTimeout(function () { ok(null); }, 1500); });
  Promise.race([saver, wait]).then(function (s) {
    if (!s) return showContent(name, text, url);
    return s.save({ filename: name, data: data }).catch(function (e) { if (!e || !/declin|cancel|abort|denied/i.test(String(e.code) + e.name + e.message)) showContent(name, text, url); });
  });
}
var plainDownload = window.download;
window.download = function (name, text) { if (HOSTED) hostedSave(name, text, text, null); else plainDownload(name, text); };
/* PNG with the line widths of the screen: at scale > 1 plotly.js draws lines that do not grow with the picture, so the SVG is drawn on a canvas here */
function pngImage(fig, o) {
  return Plotly.toImage(fig, { format: 'svg', width: o.width, height: o.height }).then(function (u) {
    var s = decodeURIComponent(u.slice(u.indexOf(',') + 1)).replace(/vector-effect:\s*non-scaling-stroke;?/g, '');
    return new Promise(function (ok, no) { var m = new Image(); m.onload = function () { var c = document.createElement('canvas'), k = o.scale || 1; c.width = Math.round(o.width * k); c.height = Math.round(o.height * k); c.getContext('2d').drawImage(m, 0, 0, c.width, c.height); try { ok(c.toDataURL('image/png')); } catch (e) { no(e); } }; m.onerror = no; m.src = 'data:image/svg+xml;charset=utf-8,' + encodeURIComponent(s); });
  });
}
function saveImage(fig, o) {
  var png = o.format === 'png' && o.width && o.height ? pngImage(fig, o).catch(function () { return Plotly.toImage(fig, o); }) : null;
  if (!HOSTED) return png ? png.then(function (url) { var a = document.createElement('a'); a.href = url; a.download = o.filename + '.png'; document.body.appendChild(a); a.click(); a.remove(); return a.download; }) : Plotly.downloadImage(fig, o);
  return (png || Plotly.toImage(fig, o)).then(function (url) {
    var k = url.indexOf(','), raw = /;base64/.test(url.slice(0, k)) ? atob(url.slice(k + 1)) : unescape(encodeURIComponent(decodeURIComponent(url.slice(k + 1)))), u = new Uint8Array(raw.length);
    for (var i = 0; i < raw.length; i++) u[i] = raw.charCodeAt(i);
    hostedSave(o.filename + '.' + o.format, new Blob([u], { type: o.format === 'png' ? 'image/png' : 'image/svg+xml' }), null, url);
  });
}
function openTutorial() {
  if (!HOSTED) return true;
  var d = newDialog('tut'), h = document.createElement('header'), b = document.createElement('b'), f = document.createElement('iframe'); b.textContent = 'visualEPR tutorial'; f.src = 'visualEPR_tutorial.html'; f.title = 'visualEPR tutorial'; h.append(b, closeButton(d)); d.append(h, f); d.showModal(); return false;
}
