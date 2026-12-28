/* BlueMolecule — QM/MM inputs from an Amber topology (prmtop) and the current coordinates.
 *
 *   Gaussian ONIOM (QM:Amber): every MM parameter of the topology is written into the input (Amber=SoftOnly), with
 *     link atoms, the active region (freeze codes) and the connectivity. Optimisation, transition state, frequencies
 *     or a single point.
 *   ORCA QM/MM: the input and a PDB of all atoms in the topology's order; ORCA makes its force-field file from the
 *     prmtop with `orca_mm -convff -AMBER`. Optimisation, frequencies, single point or QM/MM molecular dynamics.
 *   sander QM/MM: minimisation or MD with DFTB3 or PM6, or with ORCA or Gaussian as the external QM program.
 *
 *   BM.qmmm.parsePrmtop(text) -> top                 every section the inputs need (types, charges, bonds, angles,
 *                                                    dihedrals with their parameters, Lennard-Jones, residues, box)
 *   BM.qmmm.region(top, xyz, atoms, opts) -> reg     QM atoms, cut bonds (link atoms), charge, active atoms, warnings
 *   BM.qmmm.gaussian(top, xyz, reg, opts) -> out     {files, warnings, notes, command}
 *   BM.qmmm.orca(top, xyz, reg, opts) -> out         {files, prep, needsPrmtop, warnings, notes, command}
 *   BM.qmmm.sander(top, xyz, reg, opts) -> out       {files, commands, uses, needsPrmtop, warnings, notes}
 *   BM.qmmm.rst7(xyz, cell, title) -> text           Amber restart (coordinates, box)
 *   BM.qmmm.readme(top, reg, out, opts) -> text      what was written and what to check
 *   BM.qmmm.zip([{name, text|bytes}]) -> Uint8Array  a .zip (stored), readable by every unzip
 *   BM.qmmm.ranges(list, base, sep, dash)            [0,1,2,7] -> '1-3,8' (base 1) or '0:2 7' (ORCA)
 *
 * Original code. Formats: Gaussian's MM keywords (HrmStr1, HrmBnd1, AmbTrs, ImpTrs, VDW, NonBon) and ONIOM input,
 * ORCA's %qmmm and %md blocks, sander's &qmmm, &orc and &gau namelists (see docs/qmmm-inputs.md). Nothing here runs a
 * program: the inputs go to Jobs or to files.
 */
(function (BM) {
  'use strict';
  const AMBER_Q = 18.2223;                       // Amber charge units per elementary charge
  const DEG = 180 / Math.PI;
  const NONMETAL = new Set([0, 1, 2, 5, 6, 7, 8, 9, 10, 14, 15, 16, 17, 18, 32, 33, 34, 35, 36, 51, 52, 53, 54, 85, 86]);
  const isMetal = z => z > 0 && !NONMETAL.has(z);
  const OPEN_SHELL = new Set([22, 23, 24, 25, 26, 27, 28, 29, 41, 42, 43, 44, 45, 74, 75, 76, 77]);   // metals often open-shell
  const symbol = z => (BM.el && z > 0 ? BM.el.symbol(z) : z === 1 ? 'H' : 'X');
  const WATER = new Set('HOH WAT SOL TIP3 T3P TP3 TIP4 T4P TP4 TIP5 SPC SPCE OPC OPC3 H2O DOD'.split(' '));
  const IONS = new Set(('NA CL K MG CA ZN LI RB CS BA SR F BR I IOD SOD CLA POT CAL CES LIT RUB BAR NA+ CL- K+ LI+ RB+ CS+ F- BR- I- ' +
    'MG2 CA2 ZN2 MG2+ CA2+ ZN2+ IB NIO CIO KIO').split(' '));
  const AMINO = new Set(('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL HID HIE HIP HSD HSE HSP ' +
    'CYX CYM ASH GLH LYN ARN TYM SEC MSE').split(' ').flatMap(r => [r, 'N' + r, 'C' + r]));
  const BACKBONE = new Set('N H HN H1 H2 H3 CA HA C O OXT OC1 OC2 OT1 OT2'.split(' '));

  // ============================================================== the topology
  function lines(src) { return Array.isArray(src) ? src : String(src).split(/\r?\n/); }
  /** %FLAG sections: name -> {fmt: {type, width}, lines}. */
  function sections(src) {
    const S = {};
    let cur = null;
    for (const raw of lines(src)) {
      if (raw.startsWith('%FLAG')) { cur = S[raw.slice(5).trim().split(/\s+/)[0]] = { fmt: null, lines: [] }; continue; }
      if (raw.startsWith('%FORMAT')) {
        if (cur) { const m = /\(\s*\d*\s*([aAiIeEfFdD])\s*(\d+)/.exec(raw); cur.fmt = m ? { type: m[1].toLowerCase(), width: +m[2] } : null; }
        continue;
      }
      if (raw.startsWith('%')) continue;     // %VERSION, %COMMENT
      if (cur) cur.lines.push(raw);
    }
    return S;
  }
  /** The values of one section, read by field width (Fortran fields can touch: "-1234567-7654321"). */
  function values(S, name) {
    const s = S[name];
    if (!s || !s.fmt) return null;
    const w = s.fmt.width, str = s.fmt.type === 'a', out = [];
    for (const ln of s.lines) {
      for (let p = 0; p < ln.length; p += w) {
        const v = ln.substr(p, w);
        if (str) { out.push(v.trim()); continue; }
        const t = v.trim();
        if (!t) continue;
        const x = Number(t.replace(/[dD]/, 'E'));
        if (!Number.isFinite(x)) throw new Error(`%FLAG ${name} has a value that is not a number: “${t}”.`);
        out.push(x);
      }
    }
    return out;
  }
  function zFromMass(m) {
    if (!(m > 0)) return 0;
    if (m < 4.5) return 1;                        // hydrogen, also with hydrogen mass repartitioning (3.024)
    const M = BM.el && BM.el.mass;
    if (!M) return 0;
    let best = 0, d = Infinity;
    for (let z = 2; z < M.length; z++) { const e = Math.abs(M[z] - m); if (M[z] > 0 && e < d) { d = e; best = z; } }
    return best;
  }

  /** Parse an Amber prmtop. Atom indices are 0-based; parameter indices 0-based into the parameter arrays. */
  function parsePrmtop(src, fileName) {
    const S = sections(src);
    const P = values(S, 'POINTERS');
    if (!P || P.length < 28) throw new Error('This is not an Amber topology: it has no complete %FLAG POINTERS section.');
    const n = P[0], ntypes = P[1], nres = P[11], numbnd = P[15], numang = P[16], nptra = P[17], ifbox = P[27] || 0;
    if (!(n > 0) || !(ntypes > 0) || !(nres > 0)) throw new Error('The %FLAG POINTERS section of the topology is damaged.');
    const get = (name, len, optional) => {
      const v = values(S, name);
      if (!v) { if (optional) return null; throw new Error(`The topology has no %FLAG ${name} section.`); }
      if (len !== undefined && v.length < len) throw new Error(`%FLAG ${name} of the topology has ${v.length} values; ${len} expected.`);
      return len !== undefined ? v.slice(0, len) : v;
    };
    const names = get('ATOM_NAME', n), atype = get('AMBER_ATOM_TYPE', n), mass = get('MASS', n);
    const charge = get('CHARGE', n).map(q => q / AMBER_Q);
    const anum = get('ATOMIC_NUMBER', n, true);
    const typeIdx = get('ATOM_TYPE_INDEX', n).map(t => t - 1);
    const nbIndex = get('NONBONDED_PARM_INDEX', ntypes * ntypes);
    const npair = ntypes * (ntypes + 1) / 2;
    const A = get('LENNARD_JONES_ACOEF', npair), B = get('LENNARD_JONES_BCOEF', npair), C = get('LENNARD_JONES_CCOEF', npair, true);
    const rlab = get('RESIDUE_LABEL', nres), rptr = get('RESIDUE_POINTER', nres), rnum = get('RESIDUE_NUMBER', nres, true);
    const bondK = get('BOND_FORCE_CONSTANT', numbnd), bondR = get('BOND_EQUIL_VALUE', numbnd);
    const angK = get('ANGLE_FORCE_CONSTANT', numang), angT = get('ANGLE_EQUIL_VALUE', numang);
    const dihK = get('DIHEDRAL_FORCE_CONSTANT', nptra), dihN = get('DIHEDRAL_PERIODICITY', nptra), dihP = get('DIHEDRAL_PHASE', nptra);
    const scee = get('SCEE_SCALE_FACTOR', nptra, true), scnb = get('SCNB_SCALE_FACTOR', nptra, true);
    for (let i = 0; i < n; i++) if (!(typeIdx[i] >= 0 && typeIdx[i] < ntypes)) throw new Error(`Atom ${i + 1} has Lennard-Jones type ${typeIdx[i] + 1}; the topology has ${ntypes}.`);
    const atom = (v, what) => {
      const a = Math.abs(v) / 3;
      if (!Number.isInteger(a) || a >= n) throw new Error(`The topology's ${what} list names atom ${a + 1} of ${n}.`);
      return a;
    };
    const param = (v, num, what) => { if (!(v >= 1 && v <= num)) throw new Error(`The topology's ${what} list uses parameter ${v}; there are ${num}.`); return v - 1; };
    const bonds = [], angles = [], dihedrals = [];
    for (const [flag, cnt] of [['BONDS_INC_HYDROGEN', P[2]], ['BONDS_WITHOUT_HYDROGEN', P[3]]]) {
      const v = get(flag, 3 * cnt);
      for (let k = 0; k < v.length; k += 3) bonds.push([atom(v[k], 'bond'), atom(v[k + 1], 'bond'), param(v[k + 2], numbnd, 'bond')]);
    }
    for (const [flag, cnt] of [['ANGLES_INC_HYDROGEN', P[4]], ['ANGLES_WITHOUT_HYDROGEN', P[5]]]) {
      const v = get(flag, 4 * cnt);
      for (let k = 0; k < v.length; k += 4) angles.push([atom(v[k], 'angle'), atom(v[k + 1], 'angle'), atom(v[k + 2], 'angle'), param(v[k + 3], numang, 'angle')]);
    }
    for (const [flag, cnt] of [['DIHEDRALS_INC_HYDROGEN', P[6]], ['DIHEDRALS_WITHOUT_HYDROGEN', P[7]]]) {
      const v = get(flag, 5 * cnt);
      for (let k = 0; k < v.length; k += 5) {
        // a negative third index: no 1-4 interaction for this term; a negative fourth: an improper torsion
        dihedrals.push({ i: atom(v[k], 'dihedral'), j: atom(v[k + 1], 'dihedral'), k: atom(v[k + 2], 'dihedral'), l: atom(v[k + 3], 'dihedral'),
          p: param(v[k + 4], nptra, 'dihedral'), no14: v[k + 2] < 0, improper: v[k + 3] < 0 });
      }
    }
    const resOf = new Int32Array(n), resStart = [];
    for (let r = 0; r < nres; r++) {
      const a0 = rptr[r] - 1, a1 = r + 1 < nres ? rptr[r + 1] - 1 : n;
      if (!(a0 >= 0 && a1 <= n && a1 >= a0)) throw new Error(`Residue ${r + 1} of the topology has damaged atom pointers.`);
      resStart.push(a0);
      for (let a = a0; a < a1; a++) resOf[a] = r;
    }
    const useNum = anum && anum.some(z => z > 0);
    const Z = [];
    for (let i = 0; i < n; i++) Z.push(useNum ? Math.max(0, anum[i] | 0) : (mass[i] > 0 ? zFromMass(mass[i]) : 0));
    let box = null;
    if (ifbox > 0) {
      const b = get('BOX_DIMENSIONS', 4, true);
      if (b && b[1] > 0) box = { beta: b[0], a: b[1], b: b[2], c: b[3] };
    }
    const cmap = values(S, 'CMAP_COUNT') || values(S, 'CHARMM_CMAP_COUNT');
    const title = S.TITLE ? S.TITLE.lines.join(' ').trim() : S.CTITLE ? S.CTITLE.lines.join(' ').trim() : '';
    return {
      file: fileName || '', title, n, ntypes, nres, names, atype, mass, charge, Z, typeIdx, nbIndex, A, B, C,
      resLabel: rlab, resNum: rnum, resStart, resOf, bonds, bondK, bondR, angles, angK, angT, dihedrals, dihK, dihN, dihP, scee, scnb,
      box, cmap: cmap ? (cmap[0] | 0) : 0, chamber: !!S.FORCE_FIELD_TYPE && /CHARMM/i.test((S.FORCE_FIELD_TYPE.lines || []).join(' '))
    };
  }

  // ---------------------------------------------------------------- topology helpers
  function neighbours(top) {
    if (top._nbr) return top._nbr;
    const nb = Array.from({ length: top.n }, () => []);
    for (const [i, j] of top.bonds) { nb[i].push(j); nb[j].push(i); }
    Object.defineProperty(top, '_nbr', { value: nb, enumerable: false, configurable: true });
    return nb;
  }
  function resAtoms(top, r) { const a0 = top.resStart[r], a1 = r + 1 < top.nres ? top.resStart[r + 1] : top.n; const out = []; for (let a = a0; a < a1; a++) out.push(a); return out; }
  const resNumber = (top, r) => (top.resNum ? top.resNum[r] : r + 1);
  /** "HIS 64 NE2" */
  function label(top, i) { const r = top.resOf[i]; return `${top.resLabel[r]} ${resNumber(top, r)} ${top.names[i]}`; }
  function resKind(top, r) {
    const nm = String(top.resLabel[r]).toUpperCase();
    if (WATER.has(nm)) return 'water';
    if (IONS.has(nm) || (resAtoms(top, r).length === 1 && top.Z[top.resStart[r]] !== 1)) return 'ion';
    if (AMINO.has(nm)) return 'amino';
    return 'other';
  }
  const dist = (x, i, j) => Math.hypot(x[3 * i] - x[3 * j], x[3 * i + 1] - x[3 * j + 1], x[3 * i + 2] - x[3 * j + 2]);
  function angleDeg(x, i, j, k) {
    const ax = x[3 * i] - x[3 * j], ay = x[3 * i + 1] - x[3 * j + 1], az = x[3 * i + 2] - x[3 * j + 2];
    const bx = x[3 * k] - x[3 * j], by = x[3 * k + 1] - x[3 * j + 1], bz = x[3 * k + 2] - x[3 * j + 2];
    const c = (ax * bx + ay * by + az * bz) / (Math.hypot(ax, ay, az) * Math.hypot(bx, by, bz) || 1);
    return Math.acos(Math.max(-1, Math.min(1, c))) * DEG;
  }
  /** Atoms within r Å of any atom of `from` (a grid over `from`): a Uint8Array mask. */
  function within(xyz, n, from, r) {
    const mask = new Uint8Array(n);
    if (!from.length || !(r > 0)) return mask;
    const cell = r, grid = new Map(), key = (a, b, c) => a + ',' + b + ',' + c;
    for (const i of from) {
      const k = key(Math.floor(xyz[3 * i] / cell), Math.floor(xyz[3 * i + 1] / cell), Math.floor(xyz[3 * i + 2] / cell));
      let g = grid.get(k); if (!g) grid.set(k, g = []); g.push(i);
    }
    const r2 = r * r;
    for (let a = 0; a < n; a++) {
      const cx = Math.floor(xyz[3 * a] / cell), cy = Math.floor(xyz[3 * a + 1] / cell), cz = Math.floor(xyz[3 * a + 2] / cell);
      let hit = false;
      for (let dx = -1; dx <= 1 && !hit; dx++) for (let dy = -1; dy <= 1 && !hit; dy++) for (let dz = -1; dz <= 1 && !hit; dz++) {
        const g = grid.get(key(cx + dx, cy + dy, cz + dz));
        if (!g) continue;
        for (const i of g) {
          const ex = xyz[3 * a] - xyz[3 * i], ey = xyz[3 * a + 1] - xyz[3 * i + 1], ez = xyz[3 * a + 2] - xyz[3 * i + 2];
          if (ex * ex + ey * ey + ez * ez <= r2) { hit = true; break; }
        }
      }
      if (hit) mask[a] = 1;
    }
    return mask;
  }
  /** Sorted list -> ranges: base 1, sep ',', dash '-' -> '1-3,8'; ORCA: base 0, sep ' ', dash ':' -> '0:2 7'. */
  function ranges(list, base, sep, dash) {
    const s = Array.from(new Set(list)).sort((a, b) => a - b), out = [];
    base = base || 0; sep = sep === undefined ? ',' : sep; dash = dash || '-';
    for (let k = 0; k < s.length;) {
      let e = k;
      while (e + 1 < s.length && s[e + 1] === s[e] + 1) e++;
      out.push(e > k ? (s[k] + base) + dash + (s[e] + base) : String(s[k] + base));
      k = e + 1;
    }
    return out.join(sep);
  }
  const fx = (v, d) => { const s = (Math.abs(v) < 0.5 * Math.pow(10, -d) ? 0 : v).toFixed(d); return s === '-0' || /^-0\.0*$/.test(s) ? s.slice(1) : s; };

  // ============================================================== the QM region
  /** QM atoms from picked atoms: opts.expand 'atoms' | 'residues' | 'sidechains'; opts.active (Å, 0: QM atoms only);
   *  opts.activeResidues (whole residues in the active region, default true). */
  function region(top, xyz, picked, opts) {
    opts = opts || {};
    const n = top.n, Z = top.Z, nb = neighbours(top), warnings = [], notes = [];
    if (!xyz || xyz.length !== 3 * n) throw new Error(`The coordinates have ${xyz ? xyz.length / 3 : 0} atoms; the topology has ${n}.`);
    const inQM = new Uint8Array(n), expand = opts.expand || 'atoms';
    const touched = new Set();
    for (const i of picked || []) if (i >= 0 && i < n) { if (expand === 'atoms') inQM[i] = 1; touched.add(top.resOf[i]); }
    if (expand !== 'atoms') {
      for (const r of touched) {
        const atoms = resAtoms(top, r);
        if (expand === 'sidechains' && resKind(top, r) === 'amino' && atoms.some(a => top.names[a] === 'CA')) {
          const side = atoms.filter(a => !BACKBONE.has(top.names[a]) && !(top.names[a] === 'HA2' || top.names[a] === 'HA3'));
          if (!side.length) { warnings.push(`${top.resLabel[r]} ${resNumber(top, r)} has no side chain: it is left out (use whole residues to include it).`); continue; }
          if (/^(PRO|NPRO|CPRO)$/i.test(top.resLabel[r])) warnings.push(`${top.resLabel[r]} ${resNumber(top, r)}: the proline ring is bonded to the backbone N, so its side chain is cut at two bonds.`);
          for (const a of side) inQM[a] = 1;
        } else for (const a of atoms) inQM[a] = 1;
      }
    }
    const qm = []; for (let i = 0; i < n; i++) if (inQM[i]) qm.push(i);
    if (!qm.length) throw new Error('The QM region is empty: select its atoms first.');
    if (qm.some(i => Z[i] === 0)) throw new Error('The QM region has extra points (massless sites of 4-point water or similar): leave them in the MM region.');
    // bonds cut by the boundary: each gets a hydrogen link atom on the QM side
    const cuts = [], mmCount = new Map();
    for (const [i, j] of top.bonds) {
      if (inQM[i] === inQM[j]) continue;
      if (Z[i] === 1 && Z[j] === 1) continue;    // the H-H "bond" of rigid water models
      const q = inQM[i] ? i : j, m = inQM[i] ? j : i;
      cuts.push({ q, m });
      mmCount.set(m, (mmCount.get(m) || 0) + 1);
    }
    for (const c of cuts) {
      const zq = Z[c.q], zm = Z[c.m], what = `${label(top, c.q)} – ${label(top, c.m)}`;
      if (isMetal(zq) || isMetal(zm)) { c.bad = true; warnings.push(`The boundary cuts the metal bond ${what}: keep a metal and the atoms bonded to it together in the QM region.`); }
      else if (zq === 1 || zm === 1) { c.bad = true; warnings.push(`The boundary cuts the bond ${what} to a hydrogen: keep hydrogens with their atoms (whole residues or side chains do).`); }
      else if (zq !== 6 || zm !== 6) {
        const peptide = (top.names[c.q] === 'C' && top.names[c.m] === 'N') || (top.names[c.q] === 'N' && top.names[c.m] === 'C');
        warnings.push(peptide ? `The boundary cuts the peptide bond ${what}: cut between CA and C, or CA and CB, instead.`
          : `The boundary cuts ${symbol(zq)}–${symbol(zm)} bond ${what}: boundaries are best placed on single C–C bonds.`);
      } else if (nb[c.q].length < 4 || nb[c.m].length < 4) warnings.push(`The boundary cuts ${what}, which is not a single bond between two sp³ carbons: move it one bond further.`);
      if (mmCount.get(c.m) > 1 && !c.twice) {
        for (const d of cuts) if (d.m === c.m) d.twice = true;
        warnings.push(`MM atom ${label(top, c.m)} is bonded to ${mmCount.get(c.m)} QM atoms: put it in the QM region too.`);
      }
    }
    const qmMM = qm.reduce((s, i) => s + top.charge[i], 0);
    const charge = Math.round(qmMM);
    if (Math.abs(qmMM - charge) > 0.05) warnings.push(`The QM atoms carry ${qmMM.toFixed(3)} e of MM charge (not a whole number: the boundary splits a residue's charge); check the QM charge (${charge} is suggested).`);
    let electrons = cuts.length; for (const i of qm) electrons += Z[i];
    const metals = qm.filter(i => isMetal(Z[i]));
    const open = metals.filter(i => OPEN_SHELL.has(Z[i]));
    if (open.length) notes.push(`Check the multiplicity: the QM region has ${Array.from(new Set(open.map(i => symbol(Z[i])))).join(', ')}, often open-shell.`);
    // the active region: atoms within opts.active Å of the QM atoms (whole residues), the QM atoms always
    let active = qm.slice();
    if (opts.active > 0) {
      const m = within(xyz, n, qm, opts.active);
      if (opts.activeResidues !== false) {
        const rs = new Set(); for (let i = 0; i < n; i++) if (m[i]) rs.add(top.resOf[i]);
        for (const r of rs) for (const a of resAtoms(top, r)) m[a] = 1;
      }
      for (const i of qm) m[i] = 1;
      active = []; for (let i = 0; i < n; i++) if (m[i]) active.push(i);
    }
    if (qm.length > 300) notes.push(`${qm.length} QM atoms is a large QM region: expect long QM steps.`);
    const total = top.charge.reduce((s, q) => s + q, 0);
    return { qm, active, cuts, links: cuts.length, qmMM, charge, multiplicity: (electrons - charge) % 2 ? 2 : 1, electrons, total,
      metals, warnings, notes, expand, activeRadius: opts.active || 0 };
  }
  /** Electron-count check of a charge and multiplicity: '' or a sentence. */
  function parity(reg, charge, mult) {
    const e = reg.electrons - charge;
    return e < mult - 1 || (((e - (mult - 1)) % 2) + 2) % 2 ? `${e} electrons in the QM region (with ${reg.links} link hydrogen${reg.links === 1 ? '' : 's'}) cannot have multiplicity ${mult}.` : '';
  }

  // ============================================================== Gaussian ONIOM (QM:Amber)
  /** Gaussian atom types: one per Amber type and Lennard-Jones type, renamed where Gaussian would confuse them
   *  (C* N* -> CS NS, 2C -> T2C, GAFF "ca" next to Amber "CA" -> ca1). */
  function gaussTypes(top, keep) {
    const byKey = new Map(), used = new Set(), out = new Array(top.n);
    for (let i = 0; i < top.n; i++) {
      if (keep && !keep[i]) continue;
      const k = top.atype[i] + '\u0001' + top.typeIdx[i];
      let g = byKey.get(k);
      if (!g) {
        let base = String(top.atype[i] || 'X').replace(/\*/g, 'S').replace(/\+/g, 'P').replace(/-/g, 'M').replace(/[^A-Za-z0-9]/g, 'X');
        if (!/^[A-Za-z]/.test(base)) base = 'T' + base;
        g = base;
        for (let s = 1; used.has(g.toUpperCase()) || g.toUpperCase() === 'HLK'; s++) g = base + s;
        used.add(g.toUpperCase());
        byKey.set(k, g);
      }
      out[i] = g;
    }
    return out;
  }
  const canon2 = (a, b) => (a <= b ? a + ' ' + b : b + ' ' + a);
  const canon3 = (a, b, c) => (a <= c ? a + ' ' + b + ' ' + c : c + ' ' + b + ' ' + a);
  const canon4 = (a, b, c, d) => (a < d || (a === d && b <= c) ? [a, b, c, d] : [d, c, b, a]).join(' ');
  const LINK_BOND = { 6: [340.0, 1.09], 7: [434.0, 1.01], 8: [553.0, 0.96], 16: [274.0, 1.336], 15: [300.0, 1.41] };
  const LINK_VDW = [1.487, 0.0157];             // HC
  /** Lennard-Jones of one type from the topology's A and B: Amber R* (half the minimum distance) and well depth. */
  function ljOf(top, t) {
    const idx = top.nbIndex[top.ntypes * t + t] - 1;
    if (!(idx >= 0)) return [0, 0];
    const a = top.A[idx], b = top.B[idx];
    if (!(a > 0) || !(b > 0)) return [0, 0];
    return [0.5 * Math.pow(2 * a / b, 1 / 6), b * b / (4 * a)];
  }
  function gaussianTitle(s) { return String(s || 'QM/MM').replace(/[@#!\\_\-\r\n\t]+/g, ' ').replace(/[^\x20-\x7e]+/g, ' ').replace(/\s+/g, ' ').trim().slice(0, 78) || 'QM MM'; }

  /** opts: {name, title, method, task: sp|opt|ts|freq, embed: 'ee'|'me', charge, mult, nprocs, memMB, keepWithin, route, basis, source} */
  function gaussian(top, xyz, reg, opts) {
    opts = opts || {};
    const n = top.n, Z = top.Z, warnings = [], notes = [];
    if (Z.some(z => z === 0)) throw new Error('The topology has extra points (massless sites, e.g. of OPC or TIP4P-Ew water): Gaussian cannot use them. Use ORCA or sander, or a 3-point water model.');
    if (reg.cuts.some(c => c.twice)) throw new Error('An MM atom is bonded to two QM atoms: Gaussian puts one link atom on each MM atom. Move that atom into the QM region.');
    const inQM = new Uint8Array(n); for (const i of reg.qm) inQM[i] = 1;
    const isActive = new Uint8Array(n); for (const i of reg.active) isActive[i] = 1;
    // water and ions far from the QM region can be left out (opts.keepWithin Å; 0 keeps every atom)
    const keep = new Uint8Array(n).fill(1);
    let dropped = 0;
    if (opts.keepWithin > 0) {
      const near = within(xyz, n, reg.qm, opts.keepWithin);
      for (let r = 0; r < top.nres; r++) {
        const k = resKind(top, r);
        if (k !== 'water' && k !== 'ion') continue;
        const atoms = resAtoms(top, r);
        if (atoms.some(a => near[a] || inQM[a] || isActive[a])) continue;
        for (const a of atoms) keep[a] = 0;
        dropped++;
      }
    }
    const idx = new Int32Array(n).fill(-1);
    let nk = 0; for (let i = 0; i < n; i++) if (keep[i]) idx[i] = nk++;
    const gt = gaussTypes(top, keep), nb = neighbours(top);
    const linkOf = new Map(); for (const c of reg.cuts) linkOf.set(c.m, c.q);
    // connectivity (rigid-water H-H "bonds" left out)
    const conn = Array.from({ length: n }, () => []);
    for (const [i, j] of top.bonds) { if (!keep[i] || !keep[j] || (Z[i] === 1 && Z[j] === 1)) continue; conn[i].push(j); conn[j].push(i); }
    // ---- parameters from the topology's terms
    const bondP = new Map(), angP = new Map(), torP = new Map(), impP = new Map();
    let conflicts = 0;
    const put = (map, key, val, tol) => {
      const old = map.get(key);
      if (!old) { map.set(key, val); return; }
      for (let k = 0; k < val.length; k++) if (Math.abs(old[k] - val[k]) > (tol || 1e-4) * Math.max(1, Math.abs(val[k]))) { conflicts++; return; }
    };
    for (const [i, j, p] of top.bonds) {
      if (!keep[i] || !keep[j] || (Z[i] === 1 && Z[j] === 1)) continue;
      put(bondP, canon2(gt[i], gt[j]), [top.bondK[p], top.bondR[p]]);
    }
    for (const [i, j, k, p] of top.angles) {
      if (!keep[i] || !keep[j] || !keep[k]) continue;
      put(angP, canon3(gt[i], gt[j], gt[k]), [top.angK[p], top.angT[p] * DEG]);
    }
    // proper torsions: terms grouped per atom quartet, then per type quartet (periodicities 1-4)
    const perQuartet = new Map();
    let highN = 0;
    for (const d of top.dihedrals) {
      if (!keep[d.i] || !keep[d.j] || !keep[d.k] || !keep[d.l]) continue;
      const nper = Math.round(Math.abs(top.dihN[d.p])), pk = top.dihK[d.p], ph = top.dihP[d.p] * DEG;
      if (d.improper) { put(impP, [gt[d.i], gt[d.j], gt[d.k], gt[d.l]].join(' '), [pk, ph, nper]); continue; }
      if (nper < 1 || nper > 4) { if (pk !== 0) highN++; continue; }
      const fwd = gt[d.i] < gt[d.l] || (gt[d.i] === gt[d.l] && gt[d.j] <= gt[d.k]);
      const key = fwd ? d.i + ',' + d.j + ',' + d.k + ',' + d.l : d.l + ',' + d.k + ',' + d.j + ',' + d.i;
      let q = perQuartet.get(key);
      if (!q) perQuartet.set(key, q = { types: canon4(gt[d.i], gt[d.j], gt[d.k], gt[d.l]), mag: [0, 0, 0, 0], po: [0, 0, 0, 0] });
      q.mag[nper - 1] += pk; q.po[nper - 1] = ph;
    }
    for (const q of perQuartet.values()) put(torP, q.types, q.mag.concat(q.po));
    if (highN) warnings.push(`${highN} torsion term${highN > 1 ? 's have' : ' has'} a periodicity above 4, which Gaussian's AmbTrs cannot hold; ${highN > 1 ? 'they are' : 'it is'} left out.`);
    // ---- terms Gaussian makes from the connectivity that the topology lacks: zero force constants
    let missA = 0, missT = 0;
    for (let j = 0; j < n; j++) {
      const c = conn[j];
      for (let a = 0; a < c.length; a++) for (let b = a + 1; b < c.length; b++) {
        const key = canon3(gt[c[a]], gt[j], gt[c[b]]);
        if (!angP.has(key)) { angP.set(key, [0, angleDeg(xyz, c[a], j, c[b])]); missA++; }
      }
    }
    for (let j = 0; j < n; j++) for (const k of conn[j]) {
      if (k < j) continue;
      for (const i of conn[j]) { if (i === k) continue; for (const l of conn[k]) { if (l === j || l === i) continue;
        const key = canon4(gt[i], gt[j], gt[k], gt[l]);
        if (!torP.has(key)) { torP.set(key, [0, 0, 0, 0, 0, 0, 0, 0]); missT++; } } }
    }
    // ---- link atoms (type HLK): a C-H-like bond to the QM atom, angles of the replaced atom, no torsion
    const LT = 'HLK';
    if (reg.cuts.length) {
      for (const c of reg.cuts) {
        const lb = LINK_BOND[Z[c.q]] || LINK_BOND[6];
        if (!bondP.has(canon2(gt[c.q], LT))) bondP.set(canon2(gt[c.q], LT), lb.slice());
        const model = x => inQM[x] || (linkOf.get(x) === c.q);   // atoms of the model system around c.q
        for (const x of conn[c.q]) {
          if (x === c.m || !model(x)) continue;
          const xt = linkOf.has(x) ? LT : gt[x], key = canon3(xt, gt[c.q], LT);
          if (!angP.has(key)) angP.set(key, linkOf.has(x) ? [35.0, 109.5] : (angP.get(canon3(gt[x], gt[c.q], gt[c.m])) || [50.0, 109.5]).slice());
          if (linkOf.has(x)) continue;
          for (const y of conn[x]) {
            if (y === c.q || !(inQM[y] || linkOf.get(y) === x)) continue;
            const key4 = canon4(LT, gt[c.q], gt[x], linkOf.has(y) ? LT : gt[y]);
            if (!torP.has(key4)) torP.set(key4, [0, 0, 0, 0, 0, 0, 0, 0]);
          }
        }
      }
    }
    if (missA) notes.push(`${missA} angle type${missA > 1 ? 's' : ''} without parameters in the topology got zero force constants.`);
    if (missT) notes.push(`${missT} torsion type${missT > 1 ? 's' : ''} without parameters in the topology got zero barriers.`);
    if (conflicts) warnings.push(`${conflicts} bonded term${conflicts > 1 ? 's have' : ' has'} parameters that differ from another term with the same atom types (an edited topology?); Gaussian uses one set per type combination.`);
    // ---- non-bonded: one 1-4 scaling for all; Lennard-Jones by the combination rule
    const s14 = new Map();
    for (const d of top.dihedrals) {
      if (d.no14 || d.improper || !top.scee) continue;
      const key = top.scee[d.p] + '/' + top.scnb[d.p];
      s14.set(key, (s14.get(key) || 0) + 1);
    }
    let scee = 1.2, scnb = 2.0;
    if (s14.size) {
      const best = [...s14.entries()].sort((a, b) => b[1] - a[1])[0][0].split('/').map(Number);
      scee = best[0] || 1.2; scnb = best[1] || 2.0;
      if (s14.size > 1) warnings.push(`The topology scales 1-4 interactions in ${s14.size} ways (e.g. a protein with GLYCAM sugars); Gaussian uses one: 1/${scee} for charges, 1/${scnb} for van der Waals.`);
    }
    const typesUsed = new Map();
    for (let i = 0; i < n; i++) if (keep[i] && !typesUsed.has(gt[i])) typesUsed.set(gt[i], top.typeIdx[i]);
    let nbfix = 0;
    const lj = new Map([...typesUsed].map(([g, t]) => [t, ljOf(top, t)]));
    const tlist = [...new Set(typesUsed.values())];
    for (let a = 0; a < tlist.length; a++) for (let b = a + 1; b < tlist.length; b++) {
      const ta = tlist[a], tb = tlist[b], k = top.nbIndex[top.ntypes * ta + tb] - 1;
      if (!(k >= 0)) continue;
      const [ra, ea] = lj.get(ta), [rb, eb] = lj.get(tb), e = Math.sqrt(ea * eb), R = ra + rb;
      const A = e * Math.pow(R, 12), B = 2 * e * Math.pow(R, 6);
      if (Math.abs(A - top.A[k]) > 1e-3 * Math.max(1, A) || Math.abs(B - top.B[k]) > 1e-3 * Math.max(1, B)) nbfix++;
    }
    if (nbfix) warnings.push(`${nbfix} Lennard-Jones pair${nbfix > 1 ? 's differ' : ' differs'} from the combination rule (NBFIX or ion pair parameters); Gaussian uses the rule for every pair.`);
    if (top.C && top.C.some(v => v !== 0)) warnings.push('The topology has 12-6-4 ion terms (LENNARD_JONES_CCOEF); Gaussian leaves them out.');
    if (top.cmap) warnings.push(`The topology has ${top.cmap} CMAP correction${top.cmap > 1 ? 's' : ''} (ff19SB or CHARMM); Gaussian has no CMAP term and leaves ${top.cmap > 1 ? 'them' : 'it'} out.`);
    if (top.chamber) warnings.push('This topology was converted from CHARMM (chamber): Urey-Bradley terms and CHARMM impropers are not written for Gaussian.');
    // ---- the input
    const name = opts.name || 'qmmm', mult = opts.mult || reg.multiplicity, chg = opts.charge !== undefined ? opts.charge : reg.charge;
    let totalKept = 0; for (let i = 0; i < n; i++) if (keep[i]) totalKept += top.charge[i];
    const task = { sp: '', opt: 'Opt', ts: 'Opt=(TS,CalcFC,NoEigenTest)', freq: 'Freq' }[opts.task || 'opt'];
    const method = String(opts.method || 'B3LYP/6-31G(d)').trim().replace(/\s+/g, '');
    const route = ['#p', `ONIOM(${method}:AMBER=SoftOnly)${opts.embed === 'me' ? '' : '=EmbedCharge'}`, task, 'Geom=Connectivity', 'NoSymm', String(opts.route || '').trim()].filter(Boolean).join(' ');
    const L = [];
    L.push(`%chk=${name}.chk`);
    if (opts.memMB > 0) L.push(`%mem=${Math.round(opts.memMB)}MB`);
    if (opts.nprocs > 0) L.push(`%nprocshared=${opts.nprocs}`);
    L.push(route, '', gaussianTitle(`${opts.title || name} QM MM from ${opts.source || 'an Amber topology'}`), '');
    L.push(`${Math.round(totalKept)} ${mult} ${chg} ${mult} ${chg} ${mult}`);
    for (let i = 0; i < n; i++) {
      if (!keep[i]) continue;
      const q = top.charge[i], lab = `${symbol(Z[i])}-${gt[i]}-${fx(q, 6)}`;
      let line = ' ' + lab.padEnd(18) + (inQM[i] || isActive[i] ? '  0' : ' -1') + fx(xyz[3 * i], 6).padStart(14) + fx(xyz[3 * i + 1], 6).padStart(14) + fx(xyz[3 * i + 2], 6).padStart(14) + (inQM[i] ? ' H' : ' L');
      if (linkOf.has(i)) line += ` H-${LT} ${idx[linkOf.get(i)] + 1}`;
      L.push(line);
    }
    L.push('');
    for (let i = 0; i < n; i++) {
      if (!keep[i]) continue;
      const hi = conn[i].filter(j => j > i).map(j => idx[j] + 1).sort((a, b) => a - b);
      L.push(' ' + (idx[i] + 1) + hi.map(j => ' ' + j + ' 1.0').join(''));
    }
    L.push('');
    const v3 = (1 / scnb), c3 = -scee;
    L.push(`NonBon 3 1 0 0 0.0 0.0 ${+v3.toFixed(6)} 0.0 0.0 ${+c3.toFixed(6)}`);
    for (const [k, v] of [...bondP].sort()) L.push(`HrmStr1 ${k} ${fx(v[0], 4)} ${fx(v[1], 5)}`);
    for (const [k, v] of [...angP].sort()) L.push(`HrmBnd1 ${k} ${fx(v[0], 4)} ${fx(v[1], 4)}`);
    for (const [k, v] of [...torP].sort()) L.push(`AmbTrs ${k} ${v.slice(4).map(x => fx(x, 1)).join(' ')} ${v.slice(0, 4).map(x => fx(x, 6)).join(' ')} 1.0`);
    for (const [k, v] of [...impP].sort()) L.push(`ImpTrs ${k} ${fx(v[0], 6)} ${fx(v[1], 1)} ${fx(v[2], 1)}`);
    for (const [g, t] of [...typesUsed].sort((a, b) => (a[0] < b[0] ? -1 : 1))) { const [r, e] = lj.get(t); L.push(`VDW ${g} ${fx(r, 4)} ${fx(e, 6)}`); }
    if (reg.cuts.length) L.push(`VDW ${LT} ${fx(LINK_VDW[0], 4)} ${fx(LINK_VDW[1], 6)}`);
    L.push('');
    const basis = String(opts.basis || '').replace(/\r/g, '').replace(/^\n+|\n+$/g, '');
    if (basis) L.push(basis, '');
    if (/\b(gen|genecp)\b/i.test(method) && !basis) warnings.push('The method asks for Gen/GenECP: add the basis-set (and ECP) section.');
    if (dropped) notes.push(`${dropped} water molecules and ions farther than ${opts.keepWithin} Å from the QM region are left out (${nk} of ${n} atoms written).`);
    if (opts.task === 'freq' && reg.active.length < nk) notes.push('Frequencies are computed for the whole system in Gaussian; freeze codes do not reduce the Hessian.');
    notes.push(`${reg.qm.length} QM atoms, ${reg.cuts.length} link atom${reg.cuts.length === 1 ? '' : 's'}, ${reg.active.length} atoms optimised, ${nk - reg.active.length} frozen.`);
    return { files: [{ name: name + '.gjf', text: L.join('\n') + '\n' }], warnings, notes, command: `g16 ${name}.gjf`, atoms: nk };
  }

  // ============================================================== ORCA QM/MM
  /** A PDB with the topology's atoms in their order (what ORCA matches against its force-field file). */
  function pdbForOrca(top, xyz, flags) {
    const L = ['REMARK   1 WRITTEN BY BLUEMOLECULE FOR ORCA QM/MM: ATOM ORDER OF THE AMBER TOPOLOGY'];
    for (let i = 0; i < top.n; i++) {
      const el = top.Z[i] > 0 ? symbol(top.Z[i]) : 'X', r = top.resOf[i];
      const nm = String(top.names[i] || el).replace(/\s+/g, '').slice(0, 4);
      const name4 = nm.length < 4 && el.length === 1 ? (' ' + nm).padEnd(4) : nm.padEnd(4);
      const res = String(top.resLabel[r] || 'MOL').replace(/\s+/g, '').slice(0, 4);
      const occ = flags && flags.occ ? flags.occ[i] : 1, bf = flags && flags.b ? flags.b[i] : 0;
      L.push('ATOM  ' + String((i + 1) % 100000).padStart(5) + ' ' + name4 + ' ' + res.padStart(3).padEnd(4) + 'A' + String(resNumber(top, r) % 10000).padStart(4) + '    ' +
        fx(xyz[3 * i], 3).padStart(8) + fx(xyz[3 * i + 1], 3).padStart(8) + fx(xyz[3 * i + 2], 3).padStart(8) + fx(occ, 2).padStart(6) + fx(bf, 2).padStart(6) +
        '          ' + el.toUpperCase().padStart(2) + '  ');
    }
    L.push('END');
    return L.join('\n') + '\n';
  }
  /** opts: {name, title, keywords, task: sp|opt|freq|md, charge, mult, nprocs, memMB (per core), md: {temp, dt, steps, stride, thermostat, timecon}} */
  function orca(top, xyz, reg, opts) {
    opts = opts || {};
    const warnings = [], notes = [], name = opts.name || 'qmmm', task = opts.task || 'opt';
    const mult = opts.mult || reg.multiplicity, chg = opts.charge !== undefined ? opts.charge : reg.charge;
    if (top.Z.some(z => z === 0)) warnings.push('The topology has extra points (massless sites); check that orca_mm converts them.');
    if (top.Z.some(isMetal)) notes.push('orca_mm takes elements from the topology: check that the metals have the right element in the ORCA output.');
    if (top.cmap) warnings.push('The topology has CMAP corrections (ff19SB): check that orca_mm keeps them, or use ff14SB for QM/MM.');
    const qmList = ranges(reg.qm, 0, ' ', ':'), actList = ranges(reg.active, 0, ' ', ':');
    const longAct = actList.length > 1500;
    const kw = String(opts.keywords || 'B3LYP D3BJ def2-SVP def2/J RIJCOSX').replace(/^\s*!\s*/, '').replace(/\s+/g, ' ').trim();
    const taskKw = { sp: '', opt: reg.active.length > 200 ? 'L-Opt' : 'Opt', freq: 'Freq', md: 'MD' }[task];
    const L = [`# ${String(opts.title || name).replace(/[\r\n]+/g, ' ')}: QM/MM by BlueMolecule from ${opts.source || 'an Amber topology'}`,
      `# First make ORCA's force-field file from the topology:  orca_mm -convff -AMBER ${name}.prmtop  (writes ${name}.ORCAFF.prms)`,
      `# QM atoms (${reg.qm.length}, counted from 0): ${qmList}`,
      `! QMMM ${kw}${taskKw ? ' ' + taskKw : ''}`];
    if (opts.memMB > 0) L.push(`%maxcore ${Math.round(opts.memMB)}`);
    if (opts.nprocs > 1) L.push(`%pal nprocs ${opts.nprocs} end`);
    L.push('%qmmm', `  ORCAFFFilename "${name}.ORCAFF.prms"`, `  QMAtoms {${qmList}} end`);
    if (task !== 'sp') {
      if (longAct) L.push('  Use_Active_InfoFromPDB true      # active atoms: B-factor 1.00 in the PDB');
      else L.push(`  ActiveAtoms {${actList}} end`);
    }
    L.push('end');
    if (task === 'md') {
      const md = Object.assign({ temp: 300, dt: 0.5, steps: 2000, stride: 10, thermostat: 'NHC', timecon: 100 }, opts.md || {});
      L.push('%md', `  Timestep ${+md.dt}_fs`, '  Restart IfExists                 # continues from ' + name + '.mdrestart when it is there',
        `  Initvel ${+md.temp}_K No_Overwrite`, `  Thermostat ${md.thermostat} ${+md.temp}_K Timecon ${+md.timecon}_fs`,
        `  Dump Position Stride ${md.stride | 0} Filename "${name}.md.xyz"`, `  Run ${md.steps | 0}`, 'end');
      notes.push(`MD: ${md.steps} steps of ${md.dt} fs (${(md.steps * md.dt / 1000).toFixed(3)} ps) at ${md.temp} K; only the active atoms move.`);
    }
    L.push(`*pdbfile ${chg} ${mult} ${name}.pdb`, '');
    const b = new Float64Array(top.n); if (longAct) for (const i of reg.active) b[i] = 1;
    const files = [{ name: name + '.inp', text: L.join('\n') }, { name: name + '.pdb', text: pdbForOrca(top, xyz, { b }) }];
    if (task === 'freq') notes.push('ORCA computes the Hessian of the active atoms (a partial Hessian) when the rest is frozen.');
    notes.push(`${reg.qm.length} QM atoms, ${reg.cuts.length} link atom${reg.cuts.length === 1 ? '' : 's'} (ORCA adds them), ${task === 'sp' ? 'single point' : reg.active.length + ' active atoms'}.`);
    return { files, prep: [`orca_mm -convff -AMBER ${name}.prmtop`], needsPrmtop: true, warnings, notes, command: `orca_mm -convff -AMBER ${name}.prmtop && orca ${name}.inp > ${name}.out` };
  }

  // ============================================================== sander QM/MM
  function cellParams(cell) {
    const len = v => Math.hypot(v[0], v[1], v[2]);
    const ang = (u, v) => Math.acos(Math.max(-1, Math.min(1, (u[0] * v[0] + u[1] * v[1] + u[2] * v[2]) / (len(u) * len(v) || 1)))) * DEG;
    return [len(cell[0]), len(cell[1]), len(cell[2]), ang(cell[1], cell[2]), ang(cell[0], cell[2]), ang(cell[0], cell[1])];
  }
  /** box: [a, b, c, alpha, beta, gamma] or null */
  function rst7(xyz, box, title) {
    const n = xyz.length / 3, L = [String(title || 'BlueMolecule').replace(/[\r\n]+/g, ' ').slice(0, 80), String(n).padStart(n < 100000 ? 5 : 6)];
    let row = '';
    for (let k = 0; k < 3 * n; k++) {
      row += fx(xyz[k], 7).padStart(12);
      if (k % 6 === 5) { L.push(row); row = ''; }
    }
    if (row) L.push(row);
    if (box) L.push(box.map(v => fx(v, 7).padStart(12)).join(''));
    return L.join('\n') + '\n';
  }
  function boxOf(top, cell) {
    if (cell && cell.length === 3) return cellParams(cell);
    if (!top.box) return null;
    const be = top.box.beta, oct = Math.abs(be - 109.4712206) < 0.01;   // a truncated octahedron has all three angles
    return [top.box.a, top.box.b, top.box.c, oct ? be : 90, be, oct ? be : 90];
  }
  /** opts: {name, task: min|md, theory: DFTB3|PM6|ORCA|GAUSSIAN, method, charge, mult, qmcut, cut, nprocs, memMB,
   *  md: {temp, dt, steps, stride}, maxcyc, restrain (Å; 0: none), cell} */
  function sander(top, xyz, reg, opts) {
    opts = opts || {};
    const warnings = [], notes = [], name = opts.name || 'qmmm', task = opts.task || 'md';
    const theory = String(opts.theory || 'DFTB3').toUpperCase(), ext = theory === 'ORCA' || theory === 'GAUSSIAN';
    const mult = opts.mult || reg.multiplicity, chg = opts.charge !== undefined ? opts.charge : reg.charge;
    const box = boxOf(top, opts.cell), periodic = !!box;
    const cut = opts.cut > 0 ? opts.cut : periodic ? 10.0 : 999.0, qmcut = opts.qmcut > 0 ? opts.qmcut : Math.min(cut, 12.0);
    const mask = '@' + ranges(reg.qm, 1, ',', '-');
    if (mask.length > 240) warnings.push(`The QM mask is ${mask.length} characters long; sander reads up to 256 for qmmask (use residue masks for very scattered QM regions).`);
    if (!ext && mult !== 1) warnings.push(`sander's built-in ${theory} is closed-shell only (multiplicity 1): use ORCA or Gaussian for this QM region.`);
    if (theory === 'DFTB3') {
      const ok = new Set([1, 6, 7, 8, 9, 11, 12, 15, 16, 17, 19, 20, 30, 35, 53]);
      const bad = Array.from(new Set(reg.qm.map(i => top.Z[i]).filter(z => !ok.has(z)))).map(symbol);
      if (bad.length) warnings.push(`DFTB3 (3OB parameters) has no parameters for ${bad.join(', ')}: use PM6, ORCA or Gaussian.`);
    }
    const C = [`QM/MM ${task === 'min' ? 'minimisation' : 'MD'} (BlueMolecule, ${ext ? theory + ' through sander\'s EXTERN interface' : theory})`, ' &cntrl'];
    if (task === 'min') {
      C.push(`  imin=1, maxcyc=${opts.maxcyc || 500}, ncyc=${Math.min(100, Math.round((opts.maxcyc || 500) / 5))}, ntmin=1,`, '  ntc=1, ntf=1,');
    } else {
      const md = Object.assign({ temp: 300, dt: 0.5, steps: 2000, stride: 10 }, opts.md || {});
      C.push('  imin=0, irest=0, ntx=1,', `  nstlim=${md.steps | 0}, dt=${(md.dt / 1000).toFixed(5)},`, '  ntc=2, ntf=2,',
        `  tempi=${fx(+md.temp, 1)}, temp0=${fx(+md.temp, 1)}, ntt=3, gamma_ln=5.0, ig=-1,`, `  ntwx=${md.stride | 0}, ioutfm=1,`);
      notes.push(`MD: ${md.steps} steps of ${md.dt} fs (${(md.steps * md.dt / 1000).toFixed(3)} ps) at ${md.temp} K (Langevin), SHAKE on MM hydrogens, none on QM hydrogens.`);
    }
    C.push(periodic ? `  ntb=1, cut=${fx(cut, 1)},` : `  ntb=0, igb=0, cut=${fx(cut, 1)},`, '  ntpr=10, ntwr=100, ntxo=1,');
    if (opts.restrain > 0) {
      C.push(`  ntr=1, restraint_wt=10.0, restraintmask='!((${mask})<:${fx(opts.restrain, 1)})',`);
      notes.push(`Residues farther than ${opts.restrain} Å from the QM region are held by positional restraints (10 kcal/mol/Å²).`);
    }
    C.push('  ifqnt=1,', ' /', ' &qmmm', `  qmmask='${mask}',`, `  qmcharge=${chg}, spin=${mult},`, `  qm_theory='${ext ? 'EXTERN' : theory}',`,
      `  qmcut=${fx(qmcut, 1)}, qmshake=0,`, `  qm_ewald=${periodic && !ext ? 1 : 0},`, '  writepdb=1,', ' /');
    const files = [];
    let uses = [];
    if (theory === 'ORCA') {
      C.push(' &orc', '  use_template=1,', ' /');
      const kw = String(opts.method || 'B3LYP D3BJ def2-SVP def2/J RIJCOSX').replace(/^\s*!\s*/, '').trim();
      const T = ['# ORCA keywords for sander (orc_job.tpl): sander adds the coordinates, the MM charges and the gradient request', `! ${kw}`];
      if (opts.nprocs > 1) T.push(`%pal nprocs ${opts.nprocs} end`);
      if (opts.memMB > 0) T.push(`%maxcore ${Math.round(opts.memMB)}`);
      files.push({ name: 'orc_job.tpl', text: T.join('\n') + '\n' });
      uses = ['orca'];
      notes.push('sander runs ORCA at every step: ORCA must be on the PATH where sander runs (the jobs server adds ORCA\'s setup lines).');
    } else if (theory === 'GAUSSIAN') {
      C.push(' &gau', '  use_template=1,', `  num_threads=${Math.max(1, opts.nprocs | 0)},`, `  mem='${Math.max(256, Math.round(opts.memMB || 4000))}MB',`, ' /');
      const method = String(opts.method || 'B3LYP/6-31G(d)').trim();
      files.push({ name: 'gau_job.tpl', text: `#P ${method} SCF=(Conver=8)\n` });
      uses = ['gaussian'];
      notes.push('sander runs Gaussian at every step: Gaussian must be on the PATH where sander runs (the jobs server adds Gaussian\'s setup lines).');
    }
    if (ext && periodic) notes.push('With an external QM program the QM atoms see the MM charges within qmcut (no QM Ewald).');
    files.unshift({ name: name + '.mdin', text: C.join('\n') + '\n' }, { name: name + '.rst7', text: rst7(xyz, box, `${name}: coordinates from BlueMolecule`) });
    const out = task === 'md' ? ` -x ${name}.nc` : '';
    const cmd = `sander -O -i ${name}.mdin -p ${name}.prmtop -c ${name}.rst7${opts.restrain > 0 ? ` -ref ${name}.rst7` : ''} -o ${name}.mdout -r ${name}_out.rst7${out}`;
    notes.push(`${reg.qm.length} QM atoms (${mask.length > 60 ? mask.slice(0, 57) + '…' : mask}), ${reg.cuts.length} link atom${reg.cuts.length === 1 ? '' : 's'} (sander adds them).`);
    return { files, commands: [cmd], uses, needsPrmtop: true, warnings, notes, command: cmd };
  }

  // ============================================================== what was written
  function readme(top, reg, out, opts) {
    opts = opts || {};
    const L = [`QM/MM input written by BlueMolecule${opts.version ? ' ' + opts.version : ''} on ${new Date().toISOString().slice(0, 10)}`,
      `Program: ${opts.program || ''}${opts.task ? ', ' + opts.task : ''}`, `Topology: ${opts.source || top.file || 'prmtop'} (${top.n} atoms, ${top.nres} residues)`, '',
      `QM region: ${reg.qm.length} atoms, charge ${opts.charge !== undefined ? opts.charge : reg.charge}, multiplicity ${opts.mult || reg.multiplicity}` +
        ` (the MM charges of these atoms add up to ${reg.qmMM.toFixed(3)} e)`];
    const byRes = new Map();
    for (const i of reg.qm) { const r = top.resOf[i]; if (!byRes.has(r)) byRes.set(r, []); byRes.get(r).push(top.names[i]); }
    for (const [r, names] of byRes) {
      const all = resAtoms(top, r).length;
      L.push(`  ${top.resLabel[r]} ${resNumber(top, r)}: ${names.length === all ? 'whole residue' : names.join(' ')}`);
    }
    L.push('', reg.cuts.length ? `Bonds cut by the QM/MM boundary (a hydrogen link atom replaces the MM atom): ${reg.cuts.length}` : 'No bond is cut by the QM/MM boundary.');
    for (const c of reg.cuts) L.push(`  ${label(top, c.q)} (QM) - ${label(top, c.m)} (MM)`);
    if (reg.activeRadius > 0) L.push('', `Active (optimised or moving) atoms: ${reg.active.length}, within ${reg.activeRadius} A of the QM atoms (whole residues); the rest is frozen.`);
    const w = reg.warnings.concat(out.warnings || []), nt = reg.notes.concat(out.notes || []);
    if (w.length) { L.push('', 'Check:'); for (const s of w) L.push('  - ' + s); }
    if (nt.length) { L.push('', 'Notes:'); for (const s of nt) L.push('  - ' + s); }
    L.push('', 'Files:');
    for (const f of out.files) L.push('  ' + f.name);
    if (out.needsPrmtop) L.push(`  ${opts.name || 'qmmm'}.prmtop (a copy of the topology)`);
    L.push('', 'Run:');
    for (const p of out.prep || []) L.push('  ' + p);
    for (const c of out.commands || (out.command ? [out.command] : [])) L.push('  ' + c);
    L.push('', 'These inputs were made by a program, not checked by a person: look at the QM region, the charge and the',
      'multiplicity, and at the first steps of the run, before trusting the results. See docs/qmmm-inputs.md in BlueMolecule.');
    return L.join('\n') + '\n';
  }

  // ============================================================== a .zip of the files (stored, no compression)
  let CRC = null;
  function crc32(bytes) {
    if (!CRC) { CRC = new Uint32Array(256); for (let i = 0; i < 256; i++) { let c = i; for (let k = 0; k < 8; k++) c = c & 1 ? 0xEDB88320 ^ (c >>> 1) : c >>> 1; CRC[i] = c >>> 0; } }
    let c = 0xFFFFFFFF;
    for (let i = 0; i < bytes.length; i++) c = CRC[(c ^ bytes[i]) & 0xFF] ^ (c >>> 8);
    return (c ^ 0xFFFFFFFF) >>> 0;
  }
  function zip(files, when) {
    const enc = new TextEncoder(), d = when || new Date();
    const time = (d.getHours() << 11) | (d.getMinutes() << 5) | (d.getSeconds() >> 1), date = ((d.getFullYear() - 1980) << 9) | ((d.getMonth() + 1) << 5) | d.getDate();
    const parts = [], central = [];
    let off = 0;
    for (const f of files) {
      const name = enc.encode(f.name), data = f.bytes || enc.encode(f.text || ''), crc = crc32(data);
      const h = new DataView(new ArrayBuffer(30));
      h.setUint32(0, 0x04034b50, true); h.setUint16(4, 20, true); h.setUint16(6, 0x0800, true); h.setUint16(8, 0, true);
      h.setUint16(10, time, true); h.setUint16(12, date, true); h.setUint32(14, crc, true); h.setUint32(18, data.length, true); h.setUint32(22, data.length, true);
      h.setUint16(26, name.length, true); h.setUint16(28, 0, true);
      const c = new DataView(new ArrayBuffer(46));
      c.setUint32(0, 0x02014b50, true); c.setUint16(4, 20, true); c.setUint16(6, 20, true); c.setUint16(8, 0x0800, true); c.setUint16(10, 0, true);
      c.setUint16(12, time, true); c.setUint16(14, date, true); c.setUint32(16, crc, true); c.setUint32(20, data.length, true); c.setUint32(24, data.length, true);
      c.setUint16(28, name.length, true); c.setUint32(38, 0o100644 << 16, true); c.setUint32(42, off, true);
      parts.push(new Uint8Array(h.buffer), name, data);
      central.push(new Uint8Array(c.buffer), name);
      off += 30 + name.length + data.length;
    }
    const cdSize = central.reduce((s, p) => s + p.length, 0);
    const e = new DataView(new ArrayBuffer(22));
    e.setUint32(0, 0x06054b50, true); e.setUint16(8, files.length, true); e.setUint16(10, files.length, true); e.setUint32(12, cdSize, true); e.setUint32(16, off, true);
    const all = parts.concat(central, [new Uint8Array(e.buffer)]), out = new Uint8Array(off + cdSize + 22);
    let p = 0; for (const a of all) { out.set(a, p); p += a.length; }
    return out;
  }

  BM.qmmm = { parsePrmtop, sections, values, region, parity, gaussian, orca, sander, rst7, readme, zip, crc32, ranges, label, gaussTypes, ljOf, isMetal, cellParams, AMBER_Q };
})(typeof window !== 'undefined' ? (window.BM = window.BM || {}) : (globalThis.BM = globalThis.BM || {}));
