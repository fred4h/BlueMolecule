/* BlueMolecule — metal-site parameters with MCPB.py (AmberTools): finds the metal sites of a structure, checks what
 * MCPB.py needs (hydrogens, histidine and cysteine forms, metals as residues of their own, parameters for other
 * residues) and writes everything for a bonded model: the PDB, the ion and ligand files, the MCPB.py input and the
 * commands, from MCPB.py's step 1 through the Gaussian jobs to tleap's prmtop.
 *
 *   BM.metalSite.residues(model) -> [{name, id, chain, ins, atoms}]
 *   BM.metalSite.find(model, {cutoff}) -> {sites, ligandResidues, problems, notes, hydrogens, waters, disulfides, residues}
 *   BM.metalSite.prepare(model, found, opts) -> {files, commands, uses, input, notes, warnings, stopAfter1}
 *
 *   model: {Z, xyz, atomNames, resNames, resIds, chains, insCodes} (a frame of a PDB, mmCIF, Mol2… document)
 *
 * Original code. MCPB.py: Li & Merz, J. Chem. Inf. Model. 2016, 56, 599 (see docs/metal-sites.md); nothing here runs a
 * program: the commands go to Jobs or to a script.
 */
(function (BM) {
  'use strict';
  const NONMETAL = new Set([0, 1, 2, 5, 6, 7, 8, 9, 10, 14, 15, 16, 17, 18, 32, 33, 34, 35, 36, 51, 52, 53, 54, 85, 86]);
  const ALKALI = new Set([3, 11, 19, 37, 55, 87]);      // counter-ions, not sites
  const isMetal = z => z > 0 && !NONMETAL.has(z);
  const sym = z => (BM.el ? BM.el.symbol(z) : String(z));
  const W = s => s.split(/\s+/).filter(Boolean);
  const HIS = new Set(W('HIS HID HIE HIP HSD HSE HSP'));
  const CYS = new Set(W('CYS CYX CYM'));
  const AMINO = new Set(W('ALA ARG ASN ASP ASH CYS CYX CYM GLN GLU GLH GLY HIS HID HIE HIP ILE LEU LYS LYN MET PHE PRO SER THR TRP TYR VAL HYP')
    .flatMap(r => [r, 'N' + r, 'C' + r]).concat(W('ACE NME NHE')));
  const NUCLEIC = new Set(W('DA DC DG DT DA5 DA3 DC5 DC3 DG5 DG3 DT5 DT3 RA RC RG RU A C G U A5 A3 C5 C3 G5 G3 U5 U3'));
  const WATER = new Set(W('HOH WAT SOL TIP3 T3P TIP4 OPC SPC H2O'));
  const IONS = new Set(W('NA CL K LI RB CS NA+ CL- K+ LI+ RB+ CS+ SOD CLA POT F BR I IOD F- BR- I-'));
  /** Usual charges of metal ions (the user can change them). */
  const ION_CHARGE = { Zn: 2, Cu: 2, Fe: 2, Mn: 2, Co: 2, Ni: 2, Mg: 2, Ca: 2, Cd: 2, Hg: 2, Pt: 2, Pd: 2, Ru: 2, Rh: 3, Ir: 3, Os: 2, Au: 1,
    Ag: 1, Al: 3, Cr: 3, Ga: 3, In: 3, V: 3, Ti: 4, Mo: 4, W: 4, Sr: 2, Ba: 2, Pb: 2, Sn: 2, Ln: 3, La: 3, Gd: 3, Eu: 3, Tb: 3 };

  function residues(m) {
    const out = [], n = m.Z.length;
    let cur = null;
    for (let i = 0; i < n; i++) {
      const name = String((m.resNames && m.resNames[i]) || 'UNK').trim().toUpperCase() || 'UNK', id = m.resIds ? m.resIds[i] : 1;
      const chain = m.chains ? String(m.chains[i] || '').trim() : '', ins = m.insCodes ? String(m.insCodes[i] || '').trim() : '';
      if (!cur || cur.name !== name || cur.id !== id || cur.chain !== chain || cur.ins !== ins) out.push(cur = { name, id, chain, ins, atoms: [] });
      cur.atoms.push(i);
    }
    return out;
  }
  const dist = (x, i, j) => Math.hypot(x[3 * i] - x[3 * j], x[3 * i + 1] - x[3 * j + 1], x[3 * i + 2] - x[3 * j + 2]);
  const atomName = (m, i) => String((m.atomNames && m.atomNames[i]) || sym(m.Z[i])).trim();
  const resLabel = r => `${r.name} ${r.id}${r.ins || ''}${r.chain ? ' ' + r.chain : ''}`;
  function kindOf(r) {
    if (WATER.has(r.name)) return 'water';
    if (AMINO.has(r.name)) return 'amino';
    if (NUCLEIC.has(r.name)) return 'nucleic';
    if (IONS.has(r.name)) return 'ion';
    return 'other';
  }

  /** The metal sites: each metal (not Na+, K+… unless opts.alkali) with the heavy atoms within opts.cutoff Å. */
  function find(m, opts) {
    opts = opts || {};
    const cutoff = opts.cutoff > 0 ? opts.cutoff : 2.8, n = m.Z.length, x = m.xyz;
    const res = residues(m), resOf = new Int32Array(n);
    res.forEach((r, k) => { for (const a of r.atoms) resOf[a] = k; });
    const named = (r, nm) => r.atoms.find(a => atomName(m, a).toUpperCase() === nm);
    const problems = [], notes = [];
    const hydrogens = m.Z.reduce((s, z) => s + (z === 1 ? 1 : 0), 0);
    if (!hydrogens) problems.push('The structure has no hydrogens: MCPB.py needs every hydrogen. Protonate it first (pdb4amber --reduce, H++, PDB2PQR or tleap), then open that file.');
    // metals and what is bonded to them (a grid would help for huge structures; metals are few)
    const metals = [];
    for (let i = 0; i < n; i++) if (isMetal(m.Z[i]) && (opts.alkali || !ALKALI.has(m.Z[i]))) metals.push(i);
    const sites = [];
    for (const i of metals) {
      const lig = [];
      for (let j = 0; j < n; j++) {
        if (j === i || m.Z[j] <= 1 || isMetal(m.Z[j])) continue;
        const d = dist(x, i, j);
        if (d <= cutoff) lig.push({ atom: j, res: resOf[j], name: atomName(m, j), el: sym(m.Z[j]), d });
      }
      lig.sort((a, b) => a.d - b.d);
      const r = res[resOf[i]], el = sym(m.Z[i]);
      sites.push({ metal: i, el, res: resOf[i], label: resLabel(r), charge: ION_CHARGE[el] !== undefined ? ION_CHARGE[el] : 2, ligands: lig,
        inResidue: r.atoms.length > 1, heavy: m.Z[i] > 36 });
    }
    const bound = sites.filter(s => s.ligands.length);
    if (!metals.length) problems.push('No metal ion was found in this structure.');
    else if (!bound.length) problems.push(`No heavy atom lies within ${cutoff} Å of a metal: these ions are free (a nonbonded model fits them), or the cutoff is too short.`);
    // residue forms of the ligands: histidine through ND1 or NE2, cysteine thiolate, protonated carboxylates
    const changes = [], seenRes = new Set();
    for (const s of bound) {
      for (const L of s.ligands) {
        const r = res[L.res], key = L.res + ':' + L.name;
        if (seenRes.has(key)) continue;
        seenRes.add(key);
        L.kind = kindOf(r);
        const has = nm => named(r, nm) !== undefined;
        if (HIS.has(r.name) && (L.name === 'ND1' || L.name === 'NE2')) {
          const onN = L.name === 'ND1' ? 'HD1' : 'HE2', want = L.name === 'ND1' ? 'HIE' : 'HID', other = L.name === 'ND1' ? 'HE2' : 'HD1';
          const drop = has(onN) ? [named(r, onN)] : [];
          if (drop.length && !has(other)) problems.push(`${resLabel(r)} binds ${s.el} through ${L.name}, which carries ${onN}, and has no ${other}: protonate it as ${want} (H on the other N) before MCPB.py, which builds its QM models from these atoms.`);
          changes.push({ res: L.res, from: r.name, to: want, drop, why: `binds ${s.el} through ${L.name}${drop.length ? `; ${onN} on that N is removed` : ''}` });
        } else if (CYS.has(r.name) && L.name === 'SG') {
          const hg = named(r, 'HG');
          changes.push({ res: L.res, from: r.name, to: 'CYM', drop: hg !== undefined ? [hg] : [], why: `binds ${s.el} through SG (a thiolate${hg !== undefined ? '; HG is removed' : ''})` });
        } else if ((r.name === 'ASH' || r.name === 'GLH') && /^O[DE][12]$/.test(L.name)) {
          const hn = r.atoms.find(a => m.Z[a] === 1 && /^H[DE]2?$/.test(atomName(m, a).toUpperCase()));
          changes.push({ res: L.res, from: r.name, to: r.name === 'ASH' ? 'ASP' : 'GLU', drop: hn !== undefined ? [hn] : [], why: `binds ${s.el} through ${L.name} (a carboxylate)` });
        } else if ((r.name === 'TYR') && L.name === 'OH') {
          notes.push(`${resLabel(r)} binds ${s.el} through OH: a tyrosinate is not a standard Amber residue; check its HH and charge in MCPB.py's model.`);
        }
      }
    }
    // residues tleap will not know: they need a mol2 (charges) and a frcmod (parameters)
    const ligandResidues = new Map();
    const metalRes = new Set(sites.map(s => s.res));
    res.forEach((r, k) => {
      if (kindOf(r) !== 'other') return;
      const atoms = r.atoms.filter(a => !(isMetal(m.Z[a]) && metalRes.has(k)));
      if (!atoms.length) return;
      let L = ligandResidues.get(r.name);
      if (!L) ligandResidues.set(r.name, L = { name: r.name, count: 0, first: k, atoms: atoms.length, hasH: atoms.some(a => m.Z[a] === 1), charge: 0 });
      L.count++;
    });
    for (const L of ligandResidues.values()) if (!L.hasH) problems.push(`${L.name} has no hydrogens: antechamber needs them (add them to the ligand first).`);
    // disulfides
    const sg = []; res.forEach((r, k) => { if (CYS.has(r.name)) { const a = named(r, 'SG'); if (a !== undefined) sg.push([k, a]); } });
    const ligSG = new Set(bound.flatMap(s => s.ligands.filter(L => L.name === 'SG').map(L => L.atom)));
    const disulfides = [];
    for (let a = 0; a < sg.length; a++) for (let b = a + 1; b < sg.length; b++) {
      if (ligSG.has(sg[a][1]) || ligSG.has(sg[b][1])) continue;
      if (dist(x, sg[a][1], sg[b][1]) < 2.5) disulfides.push([sg[a][0], sg[b][0]]);
    }
    for (const [ra, rb] of disulfides) for (const k of [ra, rb]) {
      const r = res[k];
      if (r.name !== 'CYX') changes.push({ res: k, from: r.name, to: 'CYX', drop: [named(r, 'HG')].filter(v => v !== undefined), why: 'in a disulfide bond' });
    }
    for (const c of changes) if (c.from === c.to && !c.drop.length) c.same = true;
    if (!m.resNames || res.length === 1 && res[0].name === 'UNK') problems.push('MCPB.py works on residues: open a PDB, mmCIF or Mol2 file with residue names.');
    const waters = res.filter(r => kindOf(r) === 'water').length;
    if (waters > 1000) notes.push(`The structure has ${waters} water molecules: MCPB.py's tleap step adds its own water box, so remove the bulk water first (crystal waters near the site can stay).`);
    if (res.length > 9999) problems.push(`The structure has ${res.length} residues; the PDB written for MCPB.py can number at most 9999.`);
    return { sites, bound, ligandResidues: [...ligandResidues.values()], changes, disulfides, problems, notes, hydrogens, waters, residues: res, cutoff };
  }

  // ---------------------------------------------------------------- the files
  const fx = (v, d) => { const s = v.toFixed(d); return /^-0\.0*$/.test(s) ? s.slice(1) : s; };
  function pdbLine(serial, name, resName, chain, resId, x, y, z, el, het) {
    const nm = String(name).slice(0, 4), e = String(el).toUpperCase();
    const name4 = nm.length < 4 && e.length === 1 ? (' ' + nm).padEnd(4) : nm.padEnd(4);
    return (het ? 'HETATM' : 'ATOM  ') + String(serial).padStart(5) + ' ' + name4 + ' ' + resName.slice(0, 3).padStart(3) + ' ' + (chain || ' ').slice(0, 1) +
      String(resId).padStart(4) + '    ' + fx(x, 3).padStart(8) + fx(y, 3).padStart(8) + fx(z, 3).padStart(8) + '  1.00  0.00          ' + e.padStart(2);
  }
  const safeName = s => String(s || '').replace(/[^A-Za-z0-9]/g, '').slice(0, 16);
  /** opts: {name, cutoff, forceField, waterModel, largeOpt, metals: {index: {charge, use}}, apply (changes, default all),
   *  ligands: {RES: {charge, mode: 'bcc'|'files'}}, smSpin, lgSpin, nprocs, mem ('16GB'), stopAfter1} */
  function prepare(m, found, opts) {
    opts = opts || {};
    const name = safeName(opts.name) || 'METAL', warnings = [], notes = [];
    const use = found.bound.filter(s => !opts.metals || !opts.metals[s.metal] || opts.metals[s.metal].use !== false);
    if (!use.length) throw new Error('No metal site to parametrize: a site needs at least one atom bonded to its metal.');
    if (!found.hydrogens) throw new Error(found.problems[0]);
    const chargeOf = s => (opts.metals && opts.metals[s.metal] && Number.isFinite(opts.metals[s.metal].charge) ? opts.metals[s.metal].charge : s.charge);
    // one residue name per element: MCPB.py tells metals apart by residue and atom name
    const ionName = new Map();
    for (const s of use) {
      const rn = s.el.toUpperCase(), q = chargeOf(s);
      if (ionName.has(rn) && ionName.get(rn).charge !== q) throw new Error(`Two ${s.el} ions have different charges (${ionName.get(rn).charge} and ${q}): MCPB.py needs one residue name per kind of ion; give them the same charge or parametrize them in two runs.`);
      if (!ionName.has(rn)) ionName.set(rn, { charge: q, first: s.metal, el: s.el });
    }
    const apply = opts.apply ? found.changes.filter((c, k) => opts.apply[k] !== false) : found.changes;
    const rename = new Map(), drop = new Set();
    for (const c of apply) { rename.set(c.res, c.to); for (const a of c.drop) drop.add(a); }
    const metalSet = new Set(use.map(s => s.metal));
    // PDB: residues numbered from 1, metals as residues of their own, TER between chains and after non-polymers
    const L = [`REMARK   1 MCPB.PY INPUT FOR ${name}, WRITTEN BY BLUEMOLECULE`];
    let serial = 0, resNo = 0, prevChain = null, prevPolymer = false;
    const ionIds = [], serialOf = new Map(), resNoOf = new Map();
    const dropRes = new Set(found.ligandResidues.filter(lr => opts.ligands && opts.ligands[lr.name] && opts.ligands[lr.name].mode === 'drop').map(lr => lr.name));
    let prevC = -1;
    found.residues.forEach((r, k) => {
      if (dropRes.has(r.name)) return;
      const kind = kindOf(r), polymer = kind === 'amino' || kind === 'nucleic';
      // a chain break (no peptide bond to the previous residue) also ends the chain for tleap
      const nAt = kind === 'amino' ? r.atoms.find(a => atomName(m, a).toUpperCase() === 'N') : undefined;
      const gap = kind === 'amino' && prevC >= 0 && nAt !== undefined && dist(m.xyz, prevC, nAt) > 2.0;
      if (prevChain !== null && (r.chain !== prevChain || !polymer || !prevPolymer || gap)) L.push('TER');
      const cAt = kind === 'amino' ? r.atoms.find(a => atomName(m, a).toUpperCase() === 'C') : undefined;
      prevC = cAt !== undefined ? cAt : -1;
      const rn = rename.get(k) || r.name;
      const atoms = r.atoms.filter(a => !drop.has(a) && !metalSet.has(a));
      if (atoms.length) {
        resNo++;
        resNoOf.set(k, resNo);
        for (const a of atoms) {
          serial++; serialOf.set(a, serial);
          L.push(pdbLine(serial, atomName(m, a), rn, r.chain, resNo, m.xyz[3 * a], m.xyz[3 * a + 1], m.xyz[3 * a + 2], sym(m.Z[a]), !polymer));
        }
      }
      for (const a of r.atoms) {
        if (!metalSet.has(a)) continue;
        if (atoms.length) L.push('TER');
        const el = sym(m.Z[a]).toUpperCase();
        resNo++; serial++; serialOf.set(a, serial); ionIds.push(serial);
        L.push(pdbLine(serial, el, el, r.chain, resNo, m.xyz[3 * a], m.xyz[3 * a + 1], m.xyz[3 * a + 2], el, true));
        if (r.atoms.length > 1) notes.push(`${sym(m.Z[a])} of ${resLabel(r)} is written as a residue of its own (${el} ${resNo}), as MCPB.py needs.`);
      }
      prevChain = r.chain; prevPolymer = polymer && atoms.length > 0;
    });
    L.push('TER', 'END');
    const files = [{ name: name + '.pdb', text: L.join('\n') + '\n' }];
    const commands = [];
    // ions: one PDB each, made into mol2 by metalpdb2mol2.py
    const ionMol2 = [];
    for (const [rn, info] of ionName) {
      const a = info.first;
      files.push({ name: rn + '.pdb', text: pdbLine(1, rn, rn, '', 1, m.xyz[3 * a], m.xyz[3 * a + 1], m.xyz[3 * a + 2], rn, true) + '\nEND\n' });
      commands.push(`metalpdb2mol2.py -i ${rn}.pdb -o ${rn}.mol2 -c ${info.charge}`);
      ionMol2.push(rn + '.mol2');
    }
    // other residues: AM1-BCC charges and GAFF parameters by antechamber, or the user's own files
    const naa = [], frc = [], own = [];
    for (const lr of found.ligandResidues) {
      const o = (opts.ligands && opts.ligands[lr.name]) || {};
      if (o.mode === 'drop') { notes.push(`${lr.name} (${lr.count}) is left out of the model.`); continue; }
      const q = Number.isFinite(o.charge) ? o.charge : lr.charge;
      naa.push(lr.name + '.mol2'); frc.push(lr.name + '.frcmod');
      if (o.mode === 'files') { own.push(lr.name); continue; }
      const r = found.residues[lr.first], atoms = r.atoms.filter(a => !metalSet.has(a) && !drop.has(a));
      files.push({ name: lr.name + '.pdb', text: atoms.map((a, k) => pdbLine(k + 1, atomName(m, a), lr.name, '', 1, m.xyz[3 * a], m.xyz[3 * a + 1], m.xyz[3 * a + 2], sym(m.Z[a]), true)).join('\n') + '\nEND\n' });
      commands.push(`antechamber -fi pdb -fo mol2 -i ${lr.name}.pdb -o ${lr.name}.mol2 -c bcc -nc ${q} -at gaff -rn ${lr.name} -pf y`,
        `parmchk2 -i ${lr.name}.mol2 -o ${lr.name}.frcmod -f mol2`);
      if (!Number.isFinite(o.charge)) warnings.push(`${lr.name}: net charge ${q} assumed for antechamber; check it.`);
    }
    if (own.length) notes.push(`Add your own ${own.map(r => r + '.mol2 and ' + r + '.frcmod').join(', ')} (GAFF types, the residue and atom names of the PDB).`);
    // the MCPB.py input
    const ff = opts.forceField || 'ff14SB', wm = String(opts.waterModel || (ff === 'ff19SB' ? 'OPC' : 'TIP3P')).toUpperCase();
    const I = [`original_pdb ${name}.pdb`, `group_name ${name}`, `cut_off ${found.cutoff}`, `ion_ids ${ionIds.join(' ')}`, `ion_mol2files ${ionMol2.join(' ')}`];
    if (naa.length) I.push(`naa_mol2files ${naa.join(' ')}`, `frcmod_files ${frc.join(' ')}`);
    I.push(`large_opt ${opts.largeOpt === undefined ? 1 : opts.largeOpt}`, `force_field ${ff}`, `water_model ${wm}`, 'gaff 1');
    if (opts.smSpin > 0) I.push(`smmodel_spin ${opts.smSpin}`);
    if (opts.lgSpin > 0) I.push(`lgmodel_spin ${opts.lgSpin}`);
    const input = I.join('\n') + '\n';
    files.push({ name: name + '.in', text: input });
    // disulfide bonds for tleap (MCPB.py writes the metal bonds itself)
    if (found.disulfides.length) {
      const lines = found.disulfides.filter(([a, b]) => resNoOf.has(a) && resNoOf.has(b)).map(([a, b]) => `bond mol.${resNoOf.get(a)}.SG mol.${resNoOf.get(b)}.SG`);
      files.push({ name: name + '_ss_bonds.txt', text: lines.join('\n') + '\n' });
      notes.push(`${lines.length} disulfide bond${lines.length > 1 ? 's go' : ' goes'} into ${name}_tleap.in before tleap runs.`);
    }
    const heavy = use.filter(s => s.heavy).map(s => s.el);
    const stopAfter1 = opts.stopAfter1 !== undefined ? !!opts.stopAfter1 : heavy.length > 0;
    if (heavy.length) warnings.push(`${Array.from(new Set(heavy)).join(', ')} ${heavy.length > 1 ? 'are' : 'is'} beyond the 6-31G* basis of MCPB.py's Gaussian inputs: edit the three .com files (an ECP basis such as LANL2DZ or def2 for the metal, with GenECP) after step 1, then run the rest.`);
    const nproc = Math.max(1, opts.nprocs | 0 || 8), mem = /^\d+(MB|GB|MW|GW)$/i.test(opts.mem || '') ? opts.mem : '16GB';
    commands.push(`MCPB.py -i ${name}.in -s 1`);
    for (const f of ['small_opt', 'small_fc', 'large_mk']) commands.push(`bm-link0 ${name}_${f}.com ${nproc} ${mem}`);
    const rest = [`g16 ${name}_small_opt.com`, `g16 ${name}_small_fc.com`, `formchk ${name}_small_opt.chk ${name}_small_opt.fchk`, `g16 ${name}_large_mk.com`,
      `MCPB.py -i ${name}.in -s 2`, `MCPB.py -i ${name}.in -s 3`, `MCPB.py -i ${name}.in -s 4`];
    if (found.disulfides.length) rest.push(`bm-leap-bonds ${name}_tleap.in ${name}_ss_bonds.txt`);
    rest.push(`tleap -s -f ${name}_tleap.in`);
    if (!stopAfter1) commands.push(...rest);
    if (opts.smSpin > 0 || opts.lgSpin > 0) notes.push('Spin multiplicities set for the small and large models (smmodel_spin, lgmodel_spin need AmberTools 21 or later).');
    const sites = use.map(s => `${s.el} (${s.label}, charge +${chargeOf(s)}): ${s.ligands.map(l => `${resLabel(found.residues[l.res])} ${l.name} ${l.d.toFixed(2)} Å`).join(', ')}`);
    files.push({ name: 'run_mcpb.sh', text: script(name, commands, rest, stopAfter1, nproc, mem, found.disulfides.length > 0) });
    files.push({ name: 'README_mcpb.txt', text: readme(name, sites, apply, found, naa, own, commands, rest, stopAfter1, notes, warnings, opts) });
    return { files, commands, rest, uses: ['gaussian'], input, notes, warnings, stopAfter1, ionIds, sites, name, own };
  }
  function script(name, commands, rest, stopAfter1, nproc, mem, ss) {
    const S = ['#!/bin/bash', `# MCPB.py bonded model for ${name}, written by BlueMolecule.`,
      '# Run it in this folder where AmberTools (MCPB.py, tleap) and Gaussian (g16, formchk) work. It stops at the first error.', 'set -e'];
    for (const c of commands) {
      if (c.startsWith('bm-link0 ')) {
        const f = c.split(' ')[1];
        S.push(`sed -i -e '1i %NProcShared=${nproc}' -e '1i %Mem=${mem}' -e '/^%[Nn][Pp][Rr][Oo][Cc]/d' -e '/^%[Mm][Ee][Mm]=/d' ${f}`);
      } else S.push(c);
    }
    if (stopAfter1) {
      S.push('', '# Stopped after step 1: edit the basis sets in the three .com files (see README_mcpb.txt), then run:');
      for (const c of rest) S.push('#   ' + (c.startsWith('bm-leap-bonds') ? `sed -i '/= *loadpdb/r ${name}_ss_bonds.txt' ${name}_tleap.in` : c));
    } else if (ss) {
      const k = S.findIndex(l => l.startsWith('bm-leap-bonds'));
      if (k >= 0) S[k] = `sed -i '/= *loadpdb/r ${name}_ss_bonds.txt' ${name}_tleap.in`;
    }
    return S.join('\n') + '\n';
  }
  function readme(name, sites, apply, found, naa, own, commands, rest, stopAfter1, notes, warnings, opts) {
    const L = [`MCPB.py bonded model for ${name}, written by BlueMolecule on ${new Date().toISOString().slice(0, 10)}`, '',
      `Metal sites (atoms within ${found.cutoff} A of the metal):`];
    for (const s of sites) L.push('  ' + s.replace(/Å/g, 'A'));
    if (apply.length) {
      L.push('', 'Residue changes in ' + name + '.pdb:');
      for (const c of apply) { const r = found.residues[c.res]; L.push(`  ${r.name} ${r.id}${r.chain ? ' ' + r.chain : ''}: ${c.from === c.to ? 'kept' : c.from + ' -> ' + c.to} (${c.why})`); }
    }
    if (naa.length) L.push('', 'Other residues (need mol2 + frcmod): ' + naa.map(s => s.replace('.mol2', '')).join(', ') + (own.length ? ` (your own files for ${own.join(', ')})` : ' (antechamber, AM1-BCC, GAFF)'));
    if (warnings.length) { L.push('', 'Check:'); for (const w of warnings) L.push('  - ' + w.replace(/Å/g, 'A')); }
    if (notes.length) { L.push('', 'Notes:'); for (const w of notes) L.push('  - ' + w.replace(/Å/g, 'A')); }
    L.push('', 'Steps (run_mcpb.sh does the same):');
    for (const c of commands) L.push('  ' + c);
    if (stopAfter1) {
      L.push('', 'Then, after editing the Gaussian inputs:');
      for (const c of rest) L.push('  ' + c);
    }
    L.push('', 'What to check:',
      `  1. After step 1: open ${name}_small_opt.com and ${name}_large_mk.com and check the metal's ligands, the charge and the multiplicity.`,
      `  2. After the Gaussian jobs: ${name}_small_opt.log ends normally and ${name}_small_fc.log has no imaginary frequency.`,
      `  3. After step 2: the force constants in ${name}_mcpbpy.frcmod are reasonable (metal-ligand bonds, angles).`,
      `  4. After tleap: no errors in its output, the total charge, and the metal bonds in ${name}_dry.prmtop (BlueMolecule can open it).`,
      '', 'MCPB.py: P. Li and K. M. Merz Jr., J. Chem. Inf. Model. 2016, 56, 599-604. These files were made by a program;',
      'check them before trusting the parameters (see docs/metal-sites.md in BlueMolecule).');
    return L.join('\n') + '\n';
  }

  BM.metalSite = { residues, find, prepare, isMetal, ION_CHARGE, kindOf };
})(typeof window !== 'undefined' ? (window.BM = window.BM || {}) : (globalThis.BM = globalThis.BM || {}));
