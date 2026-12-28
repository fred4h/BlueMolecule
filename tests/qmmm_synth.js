/* A small synthetic Amber system for the QM/MM and metal-site tests: ALA-CYM-HIE (a peptide), a Zn2+ bonded to the
 * cysteine S and the histidine ND1 (as in an MCPB.py bonded model), a water bonded to nothing, a GAFF ligand with a
 * C* atom, and a far water. Written as a prmtop (all sections the QM/MM builder reads) with its coordinates, without
 * tleap: the parameters are made up, the formats are Amber's.
 *   makeSystem(opts) -> {prmtop, xyz, atoms, residues, info}
 * opts.extraPoint: add a massless extra point to the far water (4-point water). */
'use strict';

function fe(x) {   // Fortran 1PE16.8
  if (x === 0) return '  0.00000000E+00';
  const s = Math.abs(x).toExponential(8), [m, e] = s.split('e'), ex = parseInt(e, 10);
  return ((x < 0 ? '-' : '') + m + 'E' + (ex < 0 ? '-' : '+') + String(Math.abs(ex)).padStart(2, '0')).padStart(16);
}
function section(name, fmt, vals) {
  const L = ['%FLAG ' + name, '%FORMAT(' + fmt + ')'];
  const m = /(\d+)([aIE])(\d+)/.exec(fmt), per = +m[1], w = +m[3];
  if (!vals.length) { L.push(''); return L; }
  for (let k = 0; k < vals.length; k += per) {
    L.push(vals.slice(k, k + per).map(v => (m[2] === 'a' ? String(v).padEnd(w).slice(0, w) : m[2] === 'I' ? String(v).padStart(w) : fe(v))).join(''));
  }
  return L;
}

// residue templates: [name, type, charge, element Z, mass]
const RES = {
  ALA: [['N', 'N', -0.4157, 7], ['H', 'H', 0.2719, 1], ['CA', 'CX', 0.0337, 6], ['HA', 'H1', 0.0823, 1], ['CB', 'CT', -0.1825, 6], ['HB1', 'HC', 0.0603, 1],
    ['HB2', 'HC', 0.0603, 1], ['HB3', 'HC', 0.0603, 1], ['C', 'C', 0.5973, 6], ['O', 'O', -0.5679, 8]],
  CYM: [['N', 'N', -0.4157, 7], ['H', 'H', 0.2719, 1], ['CA', 'CX', -0.0351, 6], ['HA', 'H1', 0.0508, 1], ['CB', '2C', -0.2413, 6], ['HB2', 'H1', 0.1122, 1],
    ['HB3', 'H1', 0.1122, 1], ['SG', 'SH', -0.8844, 16], ['C', 'C', 0.5973, 6], ['O', 'O', -0.5679, 8]],
  HIE: [['N', 'N', -0.4157, 7], ['H', 'H', 0.2719, 1], ['CA', 'CX', -0.0581, 6], ['HA', 'H1', 0.1360, 1], ['CB', 'CT', -0.0074, 6], ['HB2', 'HC', 0.0367, 1],
    ['HB3', 'HC', 0.0367, 1], ['CG', 'CC', 0.1868, 6], ['ND1', 'NB', -0.5432, 7], ['CE1', 'CR', 0.1635, 6], ['HE1', 'H5', 0.1435, 1], ['NE2', 'NA', -0.2795, 7],
    ['HE2', 'H', 0.3339, 1], ['CD2', 'CA', -0.2207, 6], ['HD2', 'H4', 0.1862, 1], ['C', 'C', 0.5973, 6], ['O', 'O', -0.5679, 8]],
  ZN: [['ZN', 'Zn', 2.0, 30]],
  WAT: [['O', 'OW', -0.834, 8], ['H1', 'HW', 0.417, 1], ['H2', 'HW', 0.417, 1]],
  LIG: [['C1', 'c3', -0.09, 6], ['H11', 'hc', 0.03, 1], ['H12', 'hc', 0.03, 1], ['H13', 'hc', 0.03, 1], ['C2', 'C*', 0.6, 6], ['O1', 'o', -0.6, 8]]
};
const CHARGE = { ALA: 0, CYM: -1, HIE: 0, ZN: 2, WAT: 0, LIG: 0 };
const MASS = { 1: 1.008, 6: 12.01, 7: 14.01, 8: 16.0, 16: 32.06, 30: 65.4, 0: 0 };
const LJ = { N: [1.824, 0.17], H: [0.6, 0.0157], CX: [1.908, 0.1094], H1: [1.387, 0.0157], CT: [1.908, 0.1094], HC: [1.487, 0.0157], C: [1.908, 0.086],
  O: [1.6612, 0.21], '2C': [1.908, 0.1094], SH: [2.0, 0.25], CC: [1.908, 0.086], NB: [1.824, 0.17], CR: [1.908, 0.086], H5: [1.359, 0.015], NA: [1.824, 0.17],
  CA: [1.908, 0.086], H4: [1.409, 0.015], Zn: [1.271, 0.0125], OW: [1.7683, 0.1520], HW: [0, 0], c3: [1.908, 0.1094], hc: [1.487, 0.0157], 'C*': [1.908, 0.086],
  o: [1.6612, 0.21], EP: [0, 0] };

function makeSystem(opts) {
  opts = opts || {};
  const order = ['ALA', 'CYM', 'HIE', 'ZN', 'WAT', 'LIG', 'WAT'];
  const atoms = [], residues = [];
  for (const [r, rn] of order.entries()) {
    residues.push({ name: rn, start: atoms.length });
    let tpl = RES[rn].map(a => a.slice());
    if (opts.extraPoint && r === order.length - 1) tpl = tpl.concat([['EPW', 'EP', 0, 0]]);
    // charges add up to the residue's integer charge (the last atom takes the rest)
    const s = tpl.reduce((x, a) => x + a[2], 0);
    tpl[tpl.length - 1 - (tpl[tpl.length - 1][1] === 'EP' ? 1 : 0)][2] += CHARGE[rn] - s;
    for (const a of tpl) atoms.push({ name: a[0], type: a[1], q: a[2], Z: a[3], res: r });
  }
  const n = atoms.length, byName = (r, nm) => atoms.findIndex(a => a.res === r && a.name === nm);
  // coordinates: a helix of atoms; the metal site, the bound water, the ligand and the far water placed by hand
  const xyz = new Float64Array(3 * n);
  for (let a = 0; a < n; a++) { xyz[3 * a] = 3 * Math.cos(a * 0.9); xyz[3 * a + 1] = 3 * Math.sin(a * 0.9); xyz[3 * a + 2] = 0.9 * a; }
  const put = (a, x, y, z) => { xyz[3 * a] = x; xyz[3 * a + 1] = y; xyz[3 * a + 2] = z; };
  const zn = byName(3, 'ZN'), ZN = [12, 12, 12];
  put(zn, ...ZN);
  put(byName(1, 'SG'), ZN[0] + 2.3, ZN[1], ZN[2]);
  put(byName(2, 'ND1'), ZN[0], ZN[1] + 2.05, ZN[2]);
  put(byName(4, 'O'), ZN[0], ZN[1], ZN[2] + 2.1); put(byName(4, 'H1'), ZN[0] + 0.757, ZN[1], ZN[2] + 2.686); put(byName(4, 'H2'), ZN[0] - 0.757, ZN[1], ZN[2] + 2.686);
  const lig = residues[5].start;
  for (let k = 0; k < 6; k++) put(lig + k, -20 + 1.2 * k, 5 + (k % 2) * 0.8, 3);
  const far = residues[6].start;
  put(far, 40, 40, 40); put(far + 1, 40.757, 40, 40.586); put(far + 2, 39.243, 40, 40.586);
  if (opts.extraPoint) put(far + 3, 40, 40, 40.15);
  // bonds
  const B = [];
  const bond = (r1, a1, r2, a2) => B.push([byName(r1, a1), byName(r2, a2)]);
  for (const [r, list] of [[0, 'N-H N-CA CA-HA CA-CB CB-HB1 CB-HB2 CB-HB3 CA-C C-O'], [1, 'N-H N-CA CA-HA CA-CB CB-HB2 CB-HB3 CB-SG CA-C C-O'],
    [2, 'N-H N-CA CA-HA CA-CB CB-HB2 CB-HB3 CB-CG CG-ND1 ND1-CE1 CE1-HE1 CE1-NE2 NE2-HE2 NE2-CD2 CD2-HD2 CD2-CG CA-C C-O'],
    [4, 'O-H1 O-H2 H1-H2'], [5, 'C1-H11 C1-H12 C1-H13 C1-C2 C2-O1'], [6, 'O-H1 O-H2 H1-H2']]) {
    for (const p of list.split(' ')) { const [a, b] = p.split('-'); bond(r, a, r, b); }
  }
  bond(0, 'C', 1, 'N'); bond(1, 'C', 2, 'N'); bond(1, 'SG', 3, 'ZN'); bond(2, 'ND1', 3, 'ZN');
  if (opts.extraPoint) bond(6, 'O', 6, 'EPW');
  const nb = Array.from({ length: n }, () => []);
  for (const [i, j] of B) { nb[i].push(j); nb[j].push(i); }
  const d = (i, j) => Math.hypot(xyz[3 * i] - xyz[3 * j], xyz[3 * i + 1] - xyz[3 * j + 1], xyz[3 * i + 2] - xyz[3 * j + 2]);
  const ang = (i, j, k) => { const a = [0, 1, 2].map(c => xyz[3 * i + c] - xyz[3 * j + c]), b = [0, 1, 2].map(c => xyz[3 * k + c] - xyz[3 * j + c]);
    return Math.acos(Math.max(-1, Math.min(1, (a[0] * b[0] + a[1] * b[1] + a[2] * b[2]) / (Math.hypot(...a) * Math.hypot(...b))))); };
  const T = i => atoms[i].type, key = (...t) => (t.join(' ') <= t.slice().reverse().join(' ') ? t.join(' ') : t.slice().reverse().join(' '));
  // parameters by type combination (made up, deterministic)
  const bondP = new Map(), angP = new Map(), dihP = new Map(), bonds = [], angles = [], dihs = [];
  const pidx = (map, k, v) => { if (!map.has(k)) map.set(k, { i: map.size, v }); return map.get(k).i; };
  for (const [i, j] of B) bonds.push([i, j, pidx(bondP, key(T(i), T(j)), [300 + (T(i).length + T(j).length) * 10, +d(i, j).toFixed(3)])]);
  for (let j = 0; j < n; j++) for (let a = 0; a < nb[j].length; a++) for (let b = a + 1; b < nb[j].length; b++) {
    const i = nb[j][a], k = nb[j][b];
    angles.push([i, j, k, pidx(angP, key(T(i), T(j), T(k)), [50 + T(j).length * 5, ang(i, j, k)])]);
  }
  const seen = new Set();
  for (const [j, k] of B) for (const i of nb[j]) for (const l of nb[k]) {
    if (i === k || l === j || i === l) continue;
    let q = [i, j, k, l];
    if (q[2] === 0 || q[3] === 0) q = q.reverse();
    const s = q.join(','); if (seen.has(s) || seen.has(q.slice().reverse().join(','))) continue; seen.add(s);
    const kt = key(...q.map(T)), lig = atoms[q[0]].res === 5;
    const terms = kt === key('H', 'N', 'CX', 'HA') || kt === key('H', 'N', 'CX', 'H1') ? [[0.0, 6, 0]] : [[0.15, 3, 0], [0.5, 1, Math.PI]];
    terms.forEach((t, m) => dihs.push({ q, p: pidx(dihP, kt + '|' + m, [t[0], t[1], t[2], lig ? 1.0 : 1.2, lig ? 1.0 : 2.0]), no14: m > 0 }));
  }
  // one improper per backbone carbonyl C: X-X-C-O (central atom third)
  for (const r of [0, 1, 2]) {
    const c = byName(r, 'C'), o = byName(r, 'O'), ca = byName(r, 'CA'), nn = r < 2 ? byName(r + 1, 'N') : byName(r, 'N');
    dihs.push({ q: [ca, nn, c, o], p: pidx(dihP, 'imp ' + key(T(ca), T(nn), T(c), T(o)), [10.5, 2, Math.PI, 1.2, 2.0]), improper: true, no14: true });
  }
  // the extra-high periodicity term (n = 6) goes on H-N-CX-HA (zero barrier is still a term)
  dihP.forEach(e => { if (e.v[1] === 6) e.v[0] = 0.25; });
  // Lennard-Jones types, with one NBFIX pair (Zn - OW)
  const ljTypes = []; const ljIdx = new Map();
  for (const a of atoms) { if (!ljIdx.has(a.type)) { ljIdx.set(a.type, ljTypes.length); ljTypes.push(a.type); } }
  const nt = ljTypes.length, ico = [], A = [], Bc = [];
  for (let a = 0; a < nt; a++) for (let b = 0; b < nt; b++) {
    const lo = Math.min(a, b), hi = Math.max(a, b);
    ico.push(hi * (hi + 1) / 2 + lo + 1);
  }
  for (let hi = 0; hi < nt; hi++) for (let lo = 0; lo <= hi; lo++) {
    const [r1, e1] = LJ[ljTypes[lo]], [r2, e2] = LJ[ljTypes[hi]], e = Math.sqrt(e1 * e2), R = r1 + r2;
    let a = e * Math.pow(R, 12), b = 2 * e * Math.pow(R, 6);
    const pair = [ljTypes[lo], ljTypes[hi]].sort().join(' ');
    if (pair === 'OW Zn') { a *= 1.3; b *= 0.9; }
    A.push(a); Bc.push(b);
  }
  // write
  const isH = i => atoms[i].Z === 1;
  const bH = bonds.filter(([i, j]) => isH(i) || isH(j)), bX = bonds.filter(([i, j]) => !isH(i) && !isH(j));
  const aH = angles.filter(a => a.slice(0, 3).some(isH)), aX = angles.filter(a => !a.slice(0, 3).some(isH));
  const dH = dihs.filter(t => t.q.some(isH)), dX = dihs.filter(t => !t.q.some(isH));
  const flat3 = l => l.flatMap(([i, j, p]) => [3 * i, 3 * j, p + 1]);
  const flat4 = l => l.flatMap(([i, j, k, p]) => [3 * i, 3 * j, 3 * k, p + 1]);
  const flat5 = l => l.flatMap(t => [3 * t.q[0], 3 * t.q[1], (t.no14 ? -3 : 3) * t.q[2], (t.improper ? -3 : 3) * t.q[3], t.p + 1]);
  const bpar = [...bondP.values()].sort((a, b) => a.i - b.i).map(e => e.v), apar = [...angP.values()].sort((a, b) => a.i - b.i).map(e => e.v);
  const dpar = [...dihP.values()].sort((a, b) => a.i - b.i).map(e => e.v);
  const P = [n, nt, bH.length, bX.length, aH.length, aX.length, dH.length, dX.length, 0, 0, n, residues.length, bX.length, aX.length, dX.length,
    bpar.length, apar.length, dpar.length, nt, 0, 0, 0, 0, 0, 0, 0, 0, 1, 17, 0, 0];
  const L = ['%VERSION  VERSION_STAMP = V0001.000  DATE = 12/27/26  00:00:00'];
  L.push(...section('TITLE', '20a4', ['synthetic QM/MM test system']));
  L.push(...section('POINTERS', '10I8', P));
  L.push(...section('ATOM_NAME', '20a4', atoms.map(a => a.name)));
  L.push(...section('CHARGE', '5E16.8', atoms.map(a => a.q * 18.2223)));
  L.push(...section('ATOMIC_NUMBER', '10I8', atoms.map(a => a.Z)));
  L.push(...section('MASS', '5E16.8', atoms.map(a => MASS[a.Z])));
  L.push(...section('ATOM_TYPE_INDEX', '10I8', atoms.map(a => ljIdx.get(a.type) + 1)));
  L.push(...section('NUMBER_EXCLUDED_ATOMS', '10I8', atoms.map(() => 1)));
  L.push(...section('NONBONDED_PARM_INDEX', '10I8', ico));
  L.push(...section('RESIDUE_LABEL', '20a4', residues.map(r => r.name)));
  L.push(...section('RESIDUE_POINTER', '10I8', residues.map(r => r.start + 1)));
  L.push(...section('BOND_FORCE_CONSTANT', '5E16.8', bpar.map(v => v[0])));
  L.push(...section('BOND_EQUIL_VALUE', '5E16.8', bpar.map(v => v[1])));
  L.push(...section('ANGLE_FORCE_CONSTANT', '5E16.8', apar.map(v => v[0])));
  L.push(...section('ANGLE_EQUIL_VALUE', '5E16.8', apar.map(v => v[1])));
  L.push(...section('DIHEDRAL_FORCE_CONSTANT', '5E16.8', dpar.map(v => v[0])));
  L.push(...section('DIHEDRAL_PERIODICITY', '5E16.8', dpar.map(v => v[1])));
  L.push(...section('DIHEDRAL_PHASE', '5E16.8', dpar.map(v => v[2])));
  L.push(...section('SCEE_SCALE_FACTOR', '5E16.8', dpar.map(v => v[3])));
  L.push(...section('SCNB_SCALE_FACTOR', '5E16.8', dpar.map(v => v[4])));
  L.push(...section('SOLTY', '5E16.8', ljTypes.map(() => 0)));
  L.push(...section('LENNARD_JONES_ACOEF', '5E16.8', A));
  L.push(...section('LENNARD_JONES_BCOEF', '5E16.8', Bc));
  L.push(...section('BONDS_INC_HYDROGEN', '10I8', flat3(bH)));
  L.push(...section('BONDS_WITHOUT_HYDROGEN', '10I8', flat3(bX)));
  L.push(...section('ANGLES_INC_HYDROGEN', '10I8', flat4(aH)));
  L.push(...section('ANGLES_WITHOUT_HYDROGEN', '10I8', flat4(aX)));
  L.push(...section('DIHEDRALS_INC_HYDROGEN', '10I8', flat5(dH)));
  L.push(...section('DIHEDRALS_WITHOUT_HYDROGEN', '10I8', flat5(dX)));
  L.push(...section('EXCLUDED_ATOMS_LIST', '10I8', atoms.map(() => 0)));
  L.push(...section('AMBER_ATOM_TYPE', '20a4', atoms.map(a => a.type)));
  L.push(...section('BOX_DIMENSIONS', '5E16.8', [90, 60, 61, 62]));
  return { prmtop: L.join('\n') + '\n', xyz, atoms, residues, byName, info: { bonds: bonds.length, angles: angles.length, dihedrals: dihs.length, ljTypes, bondP, angP, dihP, LJ } };
}

module.exports = { makeSystem, fe, section };
