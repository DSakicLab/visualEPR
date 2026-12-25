/* epr-qc.js - reads EPR parameters from Gaussian and ORCA output files and compares the atom numbering of the structures.
   Development version. Not part of visualEPR yet. Works in the browser and in Node.js. */
(function (root, make) { if (typeof module === 'object' && module.exports) module.exports = make(); else root.EPRqc = make(); })(this, function () {
'use strict';
var SYM = ('X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi').split(' ');
/* single-bond covalent radii, Cordero et al. 2008 (Angstrom) */
var RAD = { H: .31, B: .84, C: .76, N: .71, O: .66, F: .57, Li: 1.28, Na: 1.66, Mg: 1.41, Al: 1.21, Si: 1.11, P: 1.07, S: 1.05, Cl: 1.02, K: 2.03, Ca: 1.76, Sc: 1.7, Ti: 1.6, V: 1.53, Cr: 1.39, Mn: 1.5, Fe: 1.42, Co: 1.38, Ni: 1.24, Cu: 1.32, Zn: 1.22, Ga: 1.22, Ge: 1.2, As: 1.19, Se: 1.2, Br: 1.2, Mo: 1.54, Ru: 1.46, Rh: 1.42, Pd: 1.39, Ag: 1.45, Sn: 1.39, Sb: 1.39, Te: 1.38, I: 1.39, W: 1.62, Re: 1.51, Os: 1.44, Ir: 1.41, Pt: 1.36, Au: 1.36, Hg: 1.32 };
var MAXV = { H: 1, F: 1, C: 4, N: 4, O: 3, B: 4 };
var SPIN = { H1: .5, H2: 1, B11: 1.5, B10: 3, C13: .5, N14: 1, N15: .5, O17: 2.5, F19: .5, Na23: 1.5, Al27: 2.5, Si29: .5, P31: .5, S33: 1.5, Cl35: 1.5, Cl37: 1.5, K39: 1.5, V51: 3.5, Cr53: 1.5, Mn55: 2.5, Fe57: .5, Co59: 3.5, Ni61: 1.5, Cu63: 1.5, Cu65: 1.5, Zn67: 2.5, As75: 1.5, Se77: .5, Br79: 1.5, Br81: 1.5, Mo95: 2.5, I127: 2.5 };
var MAIN = { H1: 'H', H2: 'D', C13: 'C', N14: 'N', F19: 'F', P31: 'P', Cl35: 'Cl', Cl37: 'Cl', Br79: 'Br', Br81: 'Br', Cu63: 'Cu', Cu65: 'Cu', Mn55: 'Mn', V51: 'V' };   // elements known to eprfit
var GE = 2.00231930436, MHZ_G = 1.39962449;                 // Bohr magneton / h in MHz per gauss
function toGauss(mhz, g) { return mhz / (MHZ_G * (g || GE)); }

/* ---------- small linear algebra ---------- */
function eig3(m) {                                            // Jacobi, symmetric 3x3; returns values and column vectors
  var a = m.map(function (r) { return r.slice(); }), v = [[1, 0, 0], [0, 1, 0], [0, 0, 1]], n, k;
  for (n = 0; n < 60; n++) {
    var p = 0, q = 1; if (Math.abs(a[0][2]) > Math.abs(a[p][q])) q = 2; if (Math.abs(a[1][2]) > Math.abs(a[p][q])) { p = 1; q = 2; }
    if (Math.abs(a[p][q]) < 1e-14) break;
    var t = (a[q][q] - a[p][p]) / (2 * a[p][q]); t = (t >= 0 ? 1 : -1) / (Math.abs(t) + Math.sqrt(t * t + 1)); var c = 1 / Math.sqrt(t * t + 1), s = t * c;
    for (k = 0; k < 3; k++) { var x = a[k][p], y = a[k][q]; a[k][p] = c * x - s * y; a[k][q] = s * x + c * y; }
    for (k = 0; k < 3; k++) { x = a[p][k]; y = a[q][k]; a[p][k] = c * x - s * y; a[q][k] = s * x + c * y; }
    for (k = 0; k < 3; k++) { x = v[k][p]; y = v[k][q]; v[k][p] = c * x - s * y; v[k][q] = s * x + c * y; }
  }
  return { w: [a[0][0], a[1][1], a[2][2]], v: v };
}
function fromPrincipal(w, axes) {                             // axes[k] = unit vector of principal value k
  var m = [[0, 0, 0], [0, 0, 0], [0, 0, 0]]; for (var k = 0; k < 3; k++) for (var i = 0; i < 3; i++) for (var j = 0; j < 3; j++) m[i][j] += w[k] * axes[k][i] * axes[k][j]; return m;
}
function columns(v) { return [0, 1, 2].map(function (k) { return [v[0][k], v[1][k], v[2][k]]; }); }
function dist(a, b) { return Math.sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2])); }

/* ---------- parser: feed it line by line, only the EPR data are kept ---------- */
function Parser(name) {
  var o = { name: name || '', program: null, version: '', method: '', charge: null, mult: null, energy: null, energyLevel: '', enthalpy: null, enthalpyLevel: '', temperature: null, nbf: null, s2: null, s2a: null, normal: false, error: false, opt: false, converged: false, atoms: null, g: null, A: {}, notes: [] };
  var mode = '', skip = 0, buf = [], std = null, inp = null, route = null, rec = null, block = null, tmp = null, gsnap = null, asnap = null, prev = '', jobs = 0;
  function num(s) { return parseFloat(String(s).replace(/[dD]/, 'e')); }
  function key() {                                            // level of theory without keywords that do not change the energy
    var t = o.method.toLowerCase().replace(/^[#!]\s*[npt]?\b/, '').replace(/!/g, ' ').split(/\s+/).filter(function (q) { return q && !/^(opt|freq|prop|pop|geom|guess|scf|int|integral|nosymm|output|test|density|symmetry)\b/.test(q) && !/^(\w*opt|\w*scf|\w*scfconv\d*|numfreq|anfreq|freq|nmr|pal\d+|\w*print|keep\w*|slowconv|veryslowconv|nososcf|soscf|uno|uco|xyzfile|defgrid\d|sp|energy)$/.test(q); });
    return [o.program, o.level || ''].concat(t.sort()).join(' ') + ' ' + o.nbf;
  }
  function geom() { return std || inp; }
  function gaussian(s) {
    var m, t;
    if (mode === 'geo') {
      if (skip) { skip--; return; }
      if (/^\s*-{20,}/.test(s)) { if (buf.length) { if (block === 'std') std = buf; else { inp = buf; if (block === 'inp') std = null; } } mode = ''; return; }
      t = s.trim().split(/\s+/); if (t.length >= 6 && Number(t[1]) > 0) buf.push({ el: SYM[Number(t[1])] || 'X', x: [num(t[3]), num(t[4]), num(t[5])] }); return;
    }
    if (mode === 'route') { if (/^\s*-{5,}/.test(s)) { mode = ''; o.method = route.trim(); if (/\bopt\b/i.test(route)) { o.opt = true; o.converged = false; } else o.opt = false; } else route += s.replace(/^ /, ''); return; }
    if (mode === 'fermi') {
      m = /^\s*(\d+)\s+([A-Z][a-z]?)\((\d+)\)\s*(-?\d+\.\d{5})\s*(-?\d+\.\d{5}|\*+)/.exec(s);
      if (m) { tmp[m[1]] = { n: Number(m[1]), el: m[2], iso: Number(m[3]), I: SPIN[m[2] + m[3]], aiso: m[5][0] === '*' ? NaN : Number(m[5]) }; return; }
      if (/Atom\s+a\.u\./.test(s)) return; mode = ''; o.A = tmp; asnap = geom();
    }
    if (mode === 'aniso') {
      m = /B(aa|bb|cc)\s*(-?\d+\.\d{4})\s*(-?\d+\.\d{3})\s*(-?\d+\.\d{3})\s*(-?\d+\.\d{3})\s*(-?\d\.\d{4})\s*(-?\d\.\d{4})\s*(-?\d\.\d{4})/.exec(s);
      if (m) {
        if (m[1] === 'aa') rec = { w: [], ax: [], n: 0 }; if (!rec) return; rec.w.push(Number(m[3])); rec.ax.push([Number(m[6]), Number(m[7]), Number(m[8])]);
        t = /^\s*(\d+)\s+[A-Z][a-z]?\(\d+\)/.exec(s); if (t) rec.n = t[1];
        if (m[1] === 'cc') { if (o.A[rec.n]) { var a = o.A[rec.n]; a.dip = rec.w; a.axes = rec.ax; } rec = null; } return;
      }
      if (/\S/.test(s) && !/^\s*-{20,}|Atom\s+a\.u\./.test(s)) mode = ''; else return;
    }
    if (mode === 'g') {
      var re = /([XYZ])([XYZ])=\s*(-?\d*\.\d+(?:[DE][+-]\d+)?)/g, hit = false; while ((m = re.exec(s))) { hit = true; tmp['XYZ'.indexOf(m[1])]['XYZ'.indexOf(m[2])] = num(m[3]); buf.push(1); }
      if (buf.length >= 9) { mode = ''; setG(tmp); gsnap = geom(); } else if (!hit && /\S/.test(s)) mode = ''; return;
    }
    if (s.length < 5) return;
    if (/orientation:\s*$/.test(s)) { block = /Standard/.test(s) ? 'std' : 'inp'; mode = 'geo'; skip = 4; buf = []; return; }
    if (/^ #/.test(s) && /^\s*-{5,}/.test(prev)) { route = s.replace(/^ /, ''); mode = 'route'; return; }
    if (s.indexOf('Isotropic Fermi Contact Couplings') >= 0) { mode = 'fermi'; tmp = {}; return; }
    if (s.indexOf('Anisotropic Spin Dipole Couplings in Principal Axis System') >= 0) { mode = 'aniso'; rec = null; return; }
    if (/^\s*g tensor \[g =/.test(s)) { mode = 'g'; tmp = [[0, 0, 0], [0, 0, 0], [0, 0, 0]]; buf = []; return; }
    if ((m = /Charge =\s*(-?\d+)\s+Multiplicity =\s*(\d+)/.exec(s))) { o.charge = Number(m[1]); o.mult = Number(m[2]); return; }
    if ((m = /SCF Done:\s+E\((\S+)\)\s*=\s*(-?\d+\.\d+)/.exec(s))) { o.energy = Number(m[2]); o.level = m[1]; o.energyLevel = key(); return; }
    if ((m = /(?:EUMP2\s*=|E\([A-Z0-9]+\)\s*=(?=\s*-?0?\.\d+D)|CCSD\(T\)=)\s*(-?\d*\.\d+D[+-]\d+)/.exec(s))) { o.energy = num(m[1]); return; }
    if ((m = /Sum of electronic and thermal Enthalpies=\s*(-?\d+\.\d+)/.exec(s))) { o.enthalpy = Number(m[1]); o.enthalpyLevel = key(); return; }
    if ((m = /^\s*Temperature\s+(\d+\.\d+)\s+Kelvin/.exec(s))) { o.temperature = Number(m[1]); return; }
    if ((m = /^\s*(\d+) basis functions,/.exec(s))) { o.nbf = Number(m[1]); return; }
    if ((m = /S\*\*2 before annihilation\s+(-?\d+\.\d+),\s*after\s+(-?\d+\.\d+)/.exec(s))) { o.s2 = Number(m[1]); o.s2a = Number(m[2]); return; }
    if (/Stationary point found|Optimization completed/.test(s)) { o.converged = true; return; }
    if (/Normal termination of Gaussian/.test(s)) { o.normal = true; jobs++; return; }
    if (/Error termination/.test(s)) { o.error = true; return; }
    if (/Initial command:|Link1:\s+Proceeding/.test(s)) { o.normal = false; std = inp = null; return; }
    if ((m = /^ Gaussian (\d+):\s+(\S+)/.exec(s))) o.version = 'Gaussian ' + m[1] + (/Rev(\S+)/.exec(m[2]) ? ' Rev. ' + /Rev(\S+)/.exec(m[2])[1] : '');
  }
  function setG(m) {                                          // principal values are the square roots of the eigenvalues of g gT
    var q = [0, 1, 2].map(function (i) { return [0, 1, 2].map(function (j) { return m[i][0] * m[j][0] + m[i][1] * m[j][1] + m[i][2] * m[j][2]; }); }), e = eig3(q), c = columns(e.v), k = [0, 1, 2].sort(function (a, b) { return e.w[a] - e.w[b]; });
    o.g = { v: k.map(function (i) { return Math.sqrt(e.w[i]); }), axes: k.map(function (i) { return c[i]; }) }; o.g.iso = (o.g.v[0] + o.g.v[1] + o.g.v[2]) / 3;
  }
  function orca(s) {
    var m, t;
    if (mode === 'geo') {
      if (skip) { skip--; return; }
      m = /^\s*([A-Z][a-z]?)\s*:?\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)/.exec(s);
      if (m) { buf.push({ el: m[1], x: [Number(m[2]), Number(m[3]), Number(m[4])] }); return; } if (buf.length) inp = buf; mode = ''; return;
    }
    if (block && (m = /^\s*([XYZ])\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s*$/.exec(s)) && tmp) {
      tmp.push([Number(m[2]), Number(m[3]), Number(m[4])]); if (tmp.length === 3) { block.axes = columns(tmp); tmp = null; block = null; } return;
    }
    if (/^\s*Orientation:/.test(s)) { tmp = []; return; }
    if ((m = /^\s*g\(tot\)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)(?:\s+iso=\s*(-?\d+\.\d+))?/.exec(s))) { o.g = { v: [Number(m[1]), Number(m[2]), Number(m[3])] }; o.g.iso = m[4] ? Number(m[4]) : (o.g.v[0] + o.g.v[1] + o.g.v[2]) / 3; block = o.g; tmp = null; gsnap = inp; return; }
    if ((m = /^\s*Nucleus\s+(\d+)([A-Z][a-z]?)\s*:\s*A:\s*ISTP=\s*(\d+)\s+I=\s*(\d+\.\d+)/.exec(s))) { if (asnap !== inp) { o.A = {}; asnap = inp; } rec = o.A[Number(m[1]) + 1] = { n: Number(m[1]) + 1, el: m[2], iso: Number(m[3]), I: Number(m[4]), aiso: NaN }; block = null; return; }
    if (rec && (m = /^\s*A\(Tot\)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)(?:.*A\(iso\)=\s*(-?\d+\.\d+))?/.exec(s))) {
      t = [Number(m[1]), Number(m[2]), Number(m[3])]; rec.aiso = m[4] ? Number(m[4]) : (t[0] + t[1] + t[2]) / 3; rec.dip = t.map(function (v) { return v - rec.aiso; }); block = rec; tmp = null; return; }
    if (s.indexOf('CARTESIAN COORDINATES (ANGSTROEM)') >= 0) { mode = 'geo'; skip = 1; buf = []; return; }
    if ((m = /^\|\s*\d+>\s*(!.*)$/.exec(s))) { o.method = (o.method ? o.method + ' ' : '') + m[1].trim(); if (/\b(opt|optts|copt|verytightopt|tightopt|looseopt)\b/i.test(m[1])) o.opt = true; return; }
    if ((m = /Total Charge\s+Charge\s+\.+\s+(-?\d+)/.exec(s))) { o.charge = Number(m[1]); return; }
    if ((m = /^\s*Multiplicity\s+Mult\s+\.+\s+(\d+)/.exec(s))) { o.mult = Number(m[1]); return; }
    if ((m = /FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)/.exec(s))) { o.energy = Number(m[1]); o.energyLevel = key(); return; }
    if ((m = /^\s*Total Enthalpy\s+\.+\s+(-?\d+\.\d+)\s+Eh/i.exec(s))) { o.enthalpy = Number(m[1]); o.enthalpyLevel = key(); return; }
    if ((m = /^\s*Temperature\s+\.+\s+(\d+\.\d+)\s+K/.exec(s))) { o.temperature = Number(m[1]); return; }
    if ((m = /^\s*(?:Number of basis functions|Basis Dimension\s+Dim)\s+\.+\s+(\d+)/.exec(s))) { o.nbf = Number(m[1]); return; }
    if ((m = /Expectation value of <S\*\*2>\s*:\s*(-?\d+\.\d+)/.exec(s))) { o.s2 = Number(m[1]); return; }
    if (/THE OPTIMIZATION HAS CONVERGED/.test(s)) { o.converged = true; return; }
    if (/ORCA TERMINATED NORMALLY/.test(s)) { o.normal = true; return; }
    if (/ORCA finished by error|ABORTING THE RUN|aborting the run/.test(s)) { o.error = true; return; }
    if ((m = /Program Version\s+(\S+)/.exec(s))) o.version = 'ORCA ' + m[1];
  }
  this.line = function (s) {
    if (s.charCodeAt(s.length - 1) === 13) s = s.slice(0, -1);
    if (!o.program) { if (/Entering Gaussian System|^ Gaussian \d\d:/.test(s)) o.program = 'Gaussian'; else if (/\* O   R   C   A \*/.test(s) || /Program Version \d+\.\d+.*-/.test(s)) o.program = 'ORCA'; }
    if (o.program === 'Gaussian') gaussian(s); else if (o.program === 'ORCA') orca(s); prev = s;
  };
  this.end = function () {
    this.line(''); if (mode === 'geo' && o.program === 'ORCA') this.line('');
    o.atoms = asnap || gsnap || geom();                       // the structure for which the couplings were calculated
    o.sameGeometry = !(asnap && gsnap && asnap !== gsnap);
    var g = o.g ? o.g.iso : GE; o.nuclei = Object.keys(o.A).map(function (k) { return o.A[k]; }).sort(function (a, b) { return a.n - b.n; });
    o.nuclei.forEach(function (n) { n.aG = toGauss(n.aiso, g); if (n.dip) n.tG = n.dip.map(function (v) { return toGauss(v + n.aiso, g); }); n.key = MAIN[n.el + n.iso] || null; });
    delete o.A; return finish(o);
  };
}
function parseText(name, text) { var p = new Parser(name), i = 0, j; while ((j = text.indexOf('\n', i)) >= 0) { p.line(text.slice(i, j)); i = j + 1; } if (i < text.length) p.line(text.slice(i)); return p.end(); }
function parseFile(file, onProgress) {                         // streams the file, so large outputs do not fill the memory
  var p = new Parser(file.name), dec = new TextDecoder('utf-8'), rest = '', done = 0, rd = file.stream().getReader();
  function feed(s) { s = rest + s; var i = 0, j; while ((j = s.indexOf('\n', i)) >= 0) { p.line(s.slice(i, j)); i = j + 1; } rest = s.slice(i); }
  return (function next() { return rd.read().then(function (r) { if (r.done) { feed(dec.decode()); if (rest) p.line(rest); return p.end(); } done += r.value.length; feed(dec.decode(r.value, { stream: true })); if (onProgress) onProgress(done / file.size); return next(); }); })();
}

/* ---------- structure ---------- */
function formula(els) { var c = {}; els.forEach(function (e) { c[e] = (c[e] || 0) + 1; }); var k = Object.keys(c).sort(); if (c.C) k = ['C'].concat(c.H ? ['H'] : []).concat(k.filter(function (e) { return e !== 'C' && e !== 'H'; })); return k.map(function (e) { return e + (c[e] > 1 ? c[e] : ''); }).join(''); }
function connect(atoms) {
  var n = atoms.length, nb = atoms.map(function () { return []; }), close = [], i, j;
  for (i = 0; i < n; i++) for (j = i + 1; j < n; j++) {
    var d = dist(atoms[i].x, atoms[j].x), r = (RAD[atoms[i].el] || 1.5) + (RAD[atoms[j].el] || 1.5);
    if (d < .6 * r) close.push([i, j, d]);
    if (atoms[i].el === 'H' && atoms[j].el === 'H') { if (d < .9) { nb[i].push(j); nb[j].push(i); } } else if (d < r + .4) { nb[i].push(j); nb[j].push(i); }
  }
  for (i = 0; i < n; i++) if (atoms[i].el === 'H' && nb[i].length > 1) {                                   // hydrogen: keep the relatively shortest contact
    var best = nb[i].slice().sort(function (a, b) { return dist(atoms[i].x, atoms[a].x) - (RAD[atoms[a].el] || 1.5) - dist(atoms[i].x, atoms[b].x) + (RAD[atoms[b].el] || 1.5); })[0];
    nb[i].forEach(function (k) { if (k !== best) nb[k] = nb[k].filter(function (q) { return q !== i; }); }); nb[i] = [best];
  }
  var frag = new Array(n).fill(-1), nf = 0; for (i = 0; i < n; i++) if (frag[i] < 0) { var st = [i]; frag[i] = nf; while (st.length) { nb[st.pop()].forEach(function (k) { if (frag[k] < 0) { frag[k] = nf; st.push(k); } }); } nf++; }
  return { nb: nb, frag: frag, nfrag: nf, close: close };
}
function finish(o) {
  var w = o.problems = []; if (!o.program) { w.push('Not recognized as a Gaussian or ORCA output'); return o; }
  if (!o.atoms) w.push('No structure found');
  else {
    var a = o.atoms, c = o.graph = connect(a), lab = function (i) { return a[i].el + (i + 1); }; o.formula = formula(a.map(function (q) { return q.el; }));
    o.fragments = []; for (var f = 0; f < c.nfrag; f++) o.fragments.push(formula(a.filter(function (q, i) { return c.frag[i] === f; }).map(function (q) { return q.el; })));
    if (c.close.length) w.push('Atoms too close: ' + c.close.slice(0, 4).map(function (q) { return lab(q[0]) + '–' + lab(q[1]) + ' ' + q[2].toFixed(2) + ' Å'; }).join(', '));
    var over = a.map(function (q, i) { return MAXV[q.el] && c.nb[i].length > MAXV[q.el] ? lab(i) + ' (' + c.nb[i].length + ')' : ''; }).filter(Boolean); if (over.length) w.push('Too many bonds: ' + over.join(', '));
    var lone = a.map(function (q, i) { return !c.nb[i].length && a.length > 1 ? lab(i) : ''; }).filter(Boolean); if (lone.length) w.push('Atoms without a bond: ' + lone.join(', '));
    var bad = o.nuclei.filter(function (n) { return !a[n.n - 1] || a[n.n - 1].el !== n.el; }); if (bad.length) w.push('Coupling list and structure do not match at ' + bad.slice(0, 4).map(function (n) { return n.el + n.n; }).join(', '));
  }
  if (o.error) w.push('The calculation ended with an error'); else if (!o.normal) w.push('No normal termination, the file may be incomplete');
  if (o.opt && !o.converged) w.push('Geometry optimization did not converge');
  if (o.mult === 1) w.push('Singlet, no EPR signal');
  if (o.s2 != null && o.mult > 1) { var S = (o.mult - 1) / 2, d = o.s2 - S * (S + 1); if (d > .1) w.push('Spin contamination, <S²> = ' + o.s2.toFixed(3)); }
  if (!o.nuclei.length) w.push('No hyperfine couplings found');
  if (o.nuclei.some(function (n) { return !isFinite(n.aiso); })) w.push('Some couplings could not be read');
  if (!o.sameGeometry) w.push('g and A were calculated for different geometries');
  return o;
}

/* ---------- comparison of two structures ---------- */
function refine(list) {                                         // joint colour refinement of several graphs, colours are comparable between them
  var col = list.map(function (s) { return s.els.slice(); }), n = -1;
  for (var it = 0; it < 100; it++) {
    var ids = {}, m = 0, nxt = col.map(function (c, k) { return c.map(function (q, i) { return q + '|' + list[k].nb[i].map(function (j) { return c[j]; }).sort().join(','); }); });
    nxt.forEach(function (c) { c.forEach(function (q) { if (!(q in ids)) ids[q] = 0; }); }); Object.keys(ids).sort().forEach(function (q) { ids[q] = 'c' + m++; });
    col = nxt.map(function (c) { return c.map(function (q) { return ids[q]; }); }); if (m === n) break; n = m;
  }
  return col;
}
function isomorphism(A, B) {                                    // map[i of A] = j of B or null. Keeps the numbering if most of it is unchanged, otherwise equivalent atoms are paired by geometry
  var p = match(A, B, false); if (!p) return null; var moved = p.map.filter(function (j, i) { return A.idx[i] !== B.idx[j]; }).length;
  return moved > p.map.length / 3 ? match(A, B, true) || p : p;
}
function match(A, B, geo) {
  var n = A.els.length; if (n !== B.els.length) return null;
  var c = refine([A, B]), ha = c[0].slice().sort().join(), hb = c[1].slice().sort().join(); if (ha !== hb) return null;
  var by = {}; c[1].forEach(function (q, j) { (by[q] = by[q] || []).push(j); });
  var order = [], seen = new Array(n).fill(false), i, k, size = c[0].map(function (q) { return by[q].length; });
  while (order.length < n) { var s = -1; for (i = 0; i < n; i++) if (!seen[i] && (s < 0 || size[i] < size[s])) s = i; var q = [s]; seen[s] = true; while (q.length) { i = q.shift(); order.push(i); A.nb[i].slice().sort(function (a, b) { return size[a] - size[b]; }).forEach(function (j) { if (!seen[j]) { seen[j] = true; q.push(j); } }); } }
  var map = new Array(n).fill(-1), inv = new Array(n).fill(-1), steps = 0;
  function ok(a, b) { for (var t = 0; t < A.nb[a].length; t++) { var m = map[A.nb[a][t]]; if (m >= 0 && B.nb[b].indexOf(m) < 0) return false; } for (t = 0; t < B.nb[b].length; t++) { m = inv[B.nb[b][t]]; if (m >= 0 && A.nb[a].indexOf(m) < 0) return false; } return true; }
  function go(d) {
    if (d === n) return true; if (++steps > 200000) return false;
    var a = order[d], cand = by[c[0][a]].filter(function (b) { return inv[b] < 0; }), cost = {};
    if (cand.length > 1) { cand.forEach(function (b) { var v = 0; if (geo) for (var i = 0; i < d; i++) v += Math.abs(dist(A.x[a], A.x[order[i]]) - dist(B.x[b], B.x[map[order[i]]])); else v = B.idx[b] === A.idx[a] ? 0 : 1; cost[b] = v; }); cand.sort(function (x, y) { return cost[x] - cost[y] || x - y; }); }
    for (var t = 0; t < cand.length; t++) if (ok(a, cand[t])) { map[a] = cand[t]; inv[cand[t]] = a; if (go(d + 1)) return true; map[a] = -1; inv[cand[t]] = -1; }
    return false;
  }
  return go(0) ? { map: map, cls: c[0] } : null;
}
function sub(o, f) { var idx = []; o.atoms.forEach(function (q, i) { if (f == null || o.graph.frag[i] === f) idx.push(i); }); var pos = {}; idx.forEach(function (i, k) { pos[i] = k; }); return { idx: idx, els: idx.map(function (i) { return o.atoms[i].el; }), x: idx.map(function (i) { return o.atoms[i].x; }), nb: idx.map(function (i) { return o.graph.nb[i].map(function (j) { return pos[j]; }); }) }; }
function handed(o, c, four) { var x = four.map(function (i) { return o.atoms[i].x; }), u = [0, 1, 2].map(function (k) { return [0, 1, 2].map(function (q) { return x[k][q] - x[3][q]; }); }), v = u[0][0] * (u[1][1] * u[2][2] - u[1][2] * u[2][1]) - u[0][1] * (u[1][0] * u[2][2] - u[1][2] * u[2][0]) + u[0][2] * (u[1][0] * u[2][1] - u[1][1] * u[2][0]); return Math.abs(v) < 1 ? 0 : v > 0 ? 1 : -1; }
function stereo(R, O, map, cls, res) {                          // configuration of sp3 centres, and the two hydrogens of CH2 groups
  var lab = function (i) { return R.atoms[i].el + (i + 1); }, cen = [], pairs = [];
  R.graph.nb.forEach(function (nb, i) {
    if (nb.length !== 4 || map[i] < 0 || nb.some(function (j) { return map[j] < 0; })) return; var c = nb.map(function (j) { return cls[j]; }), u = c.filter(function (q, k) { return c.indexOf(q) === k; }).length, a, b;
    a = handed(R, i, nb); b = handed(O, map[i], nb.map(function (j) { return map[j]; })); if (!a || !b) return;
    if (u === 4) cen.push([i, a !== b]);
    else if (u === 3) { var eq = nb.filter(function (j) { return c.filter(function (q) { return q === cls[j]; }).length === 2; }); if (R.graph.nb[eq[0]].length === 1) pairs.push([i, eq, a !== b]); }
  });
  var flip = cen.filter(function (q) { return q[1]; }).length, pf = pairs.filter(function (q) { return q[2]; }).length;
  res.mirror = cen.length ? flip === cen.length : pairs.length > 1 && pf === pairs.length;
  if (!res.mirror && flip) res.inverted = cen.filter(function (q) { return q[1]; }).map(function (q) { return lab(q[0]); });
  res.swapped = []; pairs.forEach(function (q) { if (q[2] !== res.mirror) { var a = q[1][0], b = q[1][1], t = map[a]; map[a] = map[b]; map[b] = t; res.swapped.push([a, b]); } });
}
/* status: same (numbering identical), renumbered, contains (reference plus other molecules), different */
function compare(R, O) {
  var res = { status: 'different', map: null, moved: [], text: '' }, lab = function (o, i) { return o.atoms[i].el + (i + 1); }; if (!R.atoms || !O.atoms) { res.text = 'No structure'; return res; }
  var n = R.atoms.length, sameEl = O.atoms.length === n && R.atoms.every(function (a, i) { return a.el === O.atoms[i].el; }), id = R.atoms.map(function (a, i) { return i; });
  var iso = isomorphism(sub(R), sub(O));
  if (iso) {
    var direct = sameEl && R.graph.nb.every(function (nb, i) { return nb.length === O.graph.nb[i].length && nb.every(function (j) { return O.graph.nb[i].indexOf(j) >= 0; }); }), map = direct ? id : iso.map; stereo(R, O, map, iso.cls, res);
    res.map = map; res.cls = iso.cls; map.forEach(function (j, i) { if (i !== j) res.moved.push(i); }); res.status = res.moved.length ? 'renumbered' : 'same';
  } else {
    var used = {}, m2 = new Array(n).fill(-1), all = true, cl = new Array(n);
    for (var f = 0; f < R.graph.nfrag; f++) { var A = sub(R, f), hit = null; for (var h = 0; h < O.graph.nfrag && !hit; h++) if (!used[h] && O.fragments[h] === R.fragments[f]) { var B = sub(O, h), t = isomorphism(A, B); if (t) { used[h] = 1; hit = 1; t.map.forEach(function (j, i) { m2[A.idx[i]] = B.idx[j]; cl[A.idx[i]] = f + t.cls[i]; }); } } if (!hit) all = false; }
    if (all) { stereo(R, O, m2, cl, res); res.status = 'contains'; res.map = m2; res.cls = cl; m2.forEach(function (j, i) { if (i !== j) res.moved.push(i); }); res.extra = O.fragments.filter(function (q, k) { return !used[k]; }); }
    else if (sameEl) {                                          // same atoms in the same order: name the bonds that changed
      var E = function (o) { var e = {}; o.graph.nb.forEach(function (nb, i) { nb.forEach(function (j) { if (i < j) e[i + '-' + j] = 1; }); }); return e; }, a = E(R), b = E(O), nm = function (k) { return k.split('-').map(function (i) { return lab(R, Number(i)); }).join('–'); };
      res.lost = Object.keys(a).filter(function (k) { return !b[k]; }).map(nm); res.made = Object.keys(b).filter(function (k) { return !a[k]; }).map(nm);
    }
  }
  var T = [];
  if (res.status === 'same') T.push('Same structure, same numbering');
  if (res.status === 'renumbered') T.push('Same structure, ' + res.moved.length + ' of ' + n + ' atoms numbered differently');
  if (res.status === 'contains') T.push('Contains the reference plus ' + res.extra.join(' + ') + (res.moved.length ? ', ' + res.moved.length + (res.moved.length > 1 ? ' atoms' : ' atom') + ' numbered differently' : ', same numbering'));
  if (res.status === 'different') T.push(R.formula === O.formula ? 'Same formula, different connectivity' : 'Different molecule (' + O.formula + ')');
  if (res.status === 'different' && !sameEl) { var c = 0; while (c < n && c < O.atoms.length && R.atoms[c].el === O.atoms[c].el) c++; if (c > 5) T.push('Atoms 1–' + c + ' have the same elements in the same order'); }
  if (res.lost && (res.lost.length || res.made.length)) T.push((res.lost.length ? 'missing bonds ' + res.lost.join(', ') : '') + (res.lost.length && res.made.length ? '; ' : '') + (res.made.length ? 'extra bonds ' + res.made.join(', ') : ''));
  if (res.mirror) T.push('mirror image'); if (res.inverted) T.push('opposite configuration at ' + res.inverted.join(', '));
  if (res.swapped && res.swapped.length && res.moved.length <= n / 3) T.push('exchanged atoms ' + res.swapped.map(function (q) { return lab(R, q[0]) + '/' + lab(R, q[1]); }).join(', '));
  res.text = T.join('. '); return res;
}

/* ---------- Boltzmann weights of conformers ----------
   Enthalpies are used if every file has one, otherwise the final electronic energies of all files. The two are never mixed.
   Weights need the same molecule, charge, multiplicity and level of theory. */
function boltzmann(list, cmp, T) {
  var no = function (t) { return { w: null, text: t }; }, same = function (f) { return list.every(function (o) { return f(o) === f(list[0]); }); };
  if (!(T > 0)) return no('the temperature must be above 0 K');
  if (list.length < 2) return { w: [1], text: '' };
  if (!same(function (o) { return o.formula; })) return no('the files contain different molecules, so their energies cannot be compared');
  if (!same(function (o) { return o.charge + '/' + o.mult; })) return no('the charge or multiplicity differs');
  if (cmp && cmp.some(function (c) { return !c.map || c.inverted; })) return no('the files contain different stereoisomers or molecules');
  var h = list.every(function (o) { return o.enthalpy != null; }), k = h ? 'enthalpy' : 'energy', note = [];
  if (list.some(function (o) { return o[k] == null; })) return no('a file has no energy');
  if (!same(function (o) { return o[k + 'Level']; })) return no('the energies come from different programs, methods or basis sets');
  if (!h && list.some(function (o) { return o.enthalpy != null; })) note.push('Only some files contain an enthalpy, so electronic energies are used for all');
  if (h && !same(function (o) { return o.temperature; })) return no('the enthalpies were calculated for different temperatures');
  if (h && list[0].temperature && Math.abs(list[0].temperature - T) > .1) note.push('The enthalpies were calculated for ' + list[0].temperature + ' K');
  var lo = Math.min.apply(0, list.map(function (o) { return o[k]; })), d = list.map(function (o) { return (o[k] - lo) * 2625.4996; }), q = d.map(function (v) { return Math.exp(-v / (.008314462618 * T)); }), z = q.reduce(function (a, b) { return a + b; }, 0);
  var twin = []; list.forEach(function (a, i) { list.forEach(function (b, j) { if (i < j && Math.abs(a.energy - b.energy) < 2e-7) twin.push(a.name + ' and ' + b.name); }); }); if (twin.length) note.push('Same energy, possibly the same conformer counted twice: ' + twin.join('; '));
  return { w: q.map(function (v) { return v / z; }), dE: d, kind: h ? 'enthalpies' : 'final electronic energies', text: note.join('. ') };
}

/* ---------- radical for the simulation ---------- */
function classes(o) { return refine([sub(o)])[0]; }
function group(o, opt) {                                         // opt: elements {H:1,..}, min (G), methyl, equivalent, tensors
  var g = o.g ? o.g.iso : GE, by = {}, out = [], cls = opt.equivalent ? classes(o) : null; o.nuclei.forEach(function (n) { by[n.n - 1] = n; });
  function mat(n) { return n.dip && n.axes ? fromPrincipal(n.dip.map(function (v) { return v + n.aiso; }), n.axes) : null; }
  function put(ns) {
    var a = ns.reduce(function (s, n) { return s + n.aiso; }, 0) / ns.length, M = ns.map(mat), r = { el: ns[0].el, iso: ns[0].iso, key: ns[0].key, I: ns[0].I, n: ns.length, atoms: ns.map(function (n) { return n.n; }), aG: toGauss(a, g) };
    if (M.every(Boolean)) { var m = [0, 1, 2].map(function (i) { return [0, 1, 2].map(function (j) { return M.reduce(function (s, q) { return s + q[i][j]; }, 0) / M.length; }); }), e = eig3(m), ax = columns(e.v); r.t = align(e.w.map(function (v) { return toGauss(v, g); }), ax, o.g && o.g.axes); }
    out.push(r);
  }
  var used = {}; Object.keys(by).forEach(function (k) {
    k = Number(k); if (used[k]) return; var n = by[k], set = [k], nb = o.graph ? o.graph.nb[k] : [];
    if (cls) set = Object.keys(by).map(Number).filter(function (j) { return cls[j] === cls[k]; });
    else if (opt.methyl && (n.el === 'H' || n.el === 'F') && nb.length === 1) { var s = o.graph.nb[nb[0]].filter(function (j) { return o.atoms[j].el === n.el && by[j]; }); if (s.length === 3) set = s; }
    set.forEach(function (j) { used[j] = 1; }); put(set.map(function (j) { return by[j]; }));
  });
  return out.filter(function (r) { return isFinite(r.aG) && (!opt.elements || opt.elements[r.el]) && Math.abs(r.aG) >= (opt.min || 0); }).sort(function (a, b) { return Math.abs(b.aG) * b.I * b.n - Math.abs(a.aG) * a.I * a.n; });
}
function align(w, ax, gax) {                                      // order A along the g axes; angle = largest deviation
  if (!gax) { var k = [0, 1, 2].sort(function (a, b) { return Math.abs(w[a]) - Math.abs(w[b]); }); return { w: k.map(function (i) { return w[i]; }), angle: null }; }
  var P = [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]], dot = function (a, b) { return Math.min(1, Math.abs(a[0] * b[0] + a[1] * b[1] + a[2] * b[2])); }, best = null;
  P.forEach(function (p) { var s = 0, m = 1; p.forEach(function (i, j) { var d = dot(ax[i], gax[j]); s += d * d; m = Math.min(m, d); }); if (!best || s > best.s) best = { s: s, p: p, m: m }; });
  return { w: best.p.map(function (i) { return w[i]; }), angle: Math.acos(best.m) * 180 / Math.PI };
}
function toVisual(groups, g, opt) {                                // text input of visualEPR; line positions depend on the size of A, not on its sign
  var f = function (v, d) { return String(Number(v.toFixed(d))); };
  return { percent: opt.percent || 100, g: Array.isArray(g) ? g.map(function (v) { return f(v, 6); }) : f(g, 6), equiv: groups.map(function (q) { return String(q.n); }), hfc: groups.map(function (q) { return opt.tensors && q.t ? q.t.w.map(function (v) { return f(Math.abs(v), 3); }) : f(Math.abs(q.aG), 3); }), spin: groups.map(function (q) { return String(q.I); }), element: groups.map(function (q) { return q.key || ''; }), lor: String(opt.lor), width: String(opt.width) };
}
return { Parser: Parser, parseText: parseText, parseFile: parseFile, compare: compare, boltzmann: boltzmann, group: group, toVisual: toVisual, classes: classes, connect: connect, formula: formula, eig3: eig3, toGauss: toGauss, GE: GE, version: '0.2' };
});
