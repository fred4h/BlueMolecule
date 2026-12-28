#!/usr/bin/env node
/* Checks of the MCPB.py helper (src/metal-site.js): finding metal sites, the residue forms MCPB.py needs (HIE/HID,
 * CYM, CYX), metals as residues of their own, the PDB, ion and ligand files, the MCPB.py input and the commands.
 * Run: node tests/test_metal_site.js */
'use strict';
const path = require('path');
require(path.join(__dirname, '..', 'src', 'elements.js'));
require(path.join(__dirname, '..', 'src', 'metal-site.js'));
const BM = globalThis.BM, M = BM.metalSite;

let pass = 0, fail = 0;
const failures = [];
function ok(c, msg) { if (c) pass++; else { fail++; failures.push(msg); } }
function eq(a, b, msg) { ok(a === b, msg + ': got ' + JSON.stringify(a) + ', expected ' + JSON.stringify(b)); }
function throws(fn, re, msg) { try { fn(); ok(false, msg + ': no error'); } catch (e) { ok(re.test(e.message), msg + ': ' + e.message); } }
function test(name, fn) { try { fn(); } catch (e) { fail++; failures.push('[' + name + '] threw: ' + (e && e.stack || e)); } }

/** A model like a PDB frame: residues of [name, element, x, y, z] atoms. */
function model(residues) {
  const m = { Z: [], xyz: [], atomNames: [], resNames: [], resIds: [], chains: [] };
  for (const [rn, chain, id, atoms] of residues) {
    for (const [nm, el, x, y, z] of atoms) { m.Z.push(BM.el.toZ(el)); m.xyz.push(x, y, z); m.atomNames.push(nm); m.resNames.push(rn); m.resIds.push(id); m.chains.push(chain); }
  }
  m.xyz = Float64Array.from(m.xyz);
  return m;
}
const cys = (id, n0, sg, hg) => [['N', 'N', n0, 10, 0], ['H', 'H', n0, 11, 0], ['CA', 'C', n0 + 1.5, 10, 0], ['HA', 'H', n0 + 1.5, 11, 0], ['CB', 'C', n0 + 1.5, 8.5, 0],
  ['HB2', 'H', n0 + 2.5, 8.5, 0], ['HB3', 'H', n0 + 0.5, 8.5, 0], ['SG', 'S', ...sg]].concat(hg ? [['HG', 'H', sg[0] + 0.7, sg[1] + 0.8, sg[2]]] : [])
  .concat([['C', 'C', n0 + 3, 10, 0], ['O', 'O', n0 + 3, 11.2, 0]]);
const SITE = [
  ['CYS', 'A', 1, cys(1, 10, [2.3, 0, 0], true)],
  ['HIS', 'A', 2, [['N', 'N', 14.33, 10, 0], ['H', 'H', 14.33, 11, 0], ['CA', 'C', 15.8, 10, 0], ['HA', 'H', 15.8, 11, 0], ['CB', 'C', 15.8, 8.5, 0], ['HB2', 'H', 16.8, 8.5, 0],
    ['HB3', 'H', 14.8, 8.5, 0], ['CG', 'C', -1.1, 2.8, 0], ['ND1', 'N', 0, 2.05, 0], ['HD1', 'H', 0, 2.05, 1.0], ['CE1', 'C', 1.1, 2.8, 0], ['HE1', 'H', 2.1, 2.5, 0],
    ['NE2', 'N', 0.7, 4.1, 0], ['HE2', 'H', 1.3, 4.9, 0], ['CD2', 'C', -0.6, 4.1, 0], ['HD2', 'H', -1.3, 4.9, 0], ['C', 'C', 17.3, 10, 0], ['O', 'O', 17.3, 11.2, 0]]],
  ['CYS', 'A', 3, cys(3, 18.63, [30, 0, 0], true)],
  ['CYS', 'A', 4, cys(4, 22.93, [32.04, 0, 0], false)],
  ['ZN', 'A', 5, [['ZN', 'Zn', 0, 0, 0]]],
  ['HOH', 'A', 6, [['O', 'O', 0, 0, 2.1], ['H1', 'H', 0.76, 0, 2.69], ['H2', 'H', -0.76, 0, 2.69]]],
  ['HEM', 'B', 7, [['FE', 'Fe', 50, 0, 0], ['NA', 'N', 52, 0, 0], ['NB', 'N', 50, 2, 0], ['NC', 'N', 48, 0, 0], ['ND', 'N', 50, -2, 0], ['C1A', 'C', 53, 1, 0], ['HHA', 'H', 54, 1.5, 0]]],
  ['SO4', 'B', 8, [['S', 'S', 70, 0, 0], ['O1', 'O', 71.5, 0, 0], ['O2', 'O', 68.5, 0, 0], ['O3', 'O', 70, 1.5, 0], ['O4', 'O', 70, -1.5, 0]]],
  ['CPT', 'C', 9, [['PT', 'Pt', 90, 0, 0], ['N1', 'N', 92.05, 0, 0], ['H11', 'H', 92.5, 0.9, 0], ['N2', 'N', 90, 2.05, 0], ['H21', 'H', 90.9, 2.5, 0], ['CL1', 'Cl', 87.7, 0, 0], ['CL2', 'Cl', 90, -2.3, 0]]]
];

test('finding metal sites', () => {
  const m = model(SITE), f = M.find(m, { cutoff: 2.8 });
  eq(f.sites.length, 3, 'three metals');
  const zn = f.sites.find(s => s.el === 'Zn'), fe = f.sites.find(s => s.el === 'Fe'), pt = f.sites.find(s => s.el === 'Pt');
  eq(zn.ligands.map(l => l.name).join(' '), 'ND1 O SG', 'Zn ligands by distance');
  eq(zn.charge, 2, 'Zn2+');
  eq(fe.ligands.length, 4, 'Fe: four N of its own residue');
  ok(fe.inResidue && pt.inResidue && !zn.inResidue, 'metals inside residues are noticed');
  ok(pt.heavy && !zn.heavy, 'heavy metals');
  eq(pt.ligands.map(l => l.el).sort().join(' '), 'Cl Cl N N', 'Pt ligands');
  const ch = f.changes.filter(c => !c.same).map(c => `${f.residues[c.res].name}${f.residues[c.res].id}->${c.to}:${c.drop.length}`).sort().join(' ');
  eq(ch, 'CYS1->CYM:1 CYS3->CYX:1 CYS4->CYX:0 HIS2->HIE:1', 'residue changes');
  eq(JSON.stringify(f.disulfides), '[[2,3]]', 'the disulfide');
  eq(f.ligandResidues.map(l => l.name).join(' '), 'HEM SO4 CPT', 'residues that need parameters');
  ok(f.problems.some(p => /SO4 has no hydrogens/.test(p)), 'a ligand without hydrogens');
  eq(M.find(model(SITE), { cutoff: 1.9 }).bound.length, 0, 'a short cutoff finds no bonds');
  ok(M.find(model(SITE), { cutoff: 1.9 }).problems.some(p => /free/.test(p)), 'and says so');
  const noH = model([['ZN', 'A', 1, [['ZN', 'Zn', 0, 0, 0]]], ['HOH', 'A', 2, [['O', 'O', 0, 0, 2.1]]]]);
  ok(M.find(noH).problems.some(p => /no hydrogens/.test(p)), 'a structure without hydrogens');
  throws(() => M.prepare(noH, M.find(noH), {}), /no hydrogens/, 'cannot be prepared');
  // the binding N carries the only ring H
  const bad = JSON.parse(JSON.stringify(SITE));
  bad[1][3] = bad[1][3].filter(a => a[0] !== 'HE2');
  ok(M.find(model(bad)).problems.some(p => /HIS 2 A binds Zn through ND1, which carries HD1, and has no HE2/.test(p)), 'histidine to re-protonate');
  const na = model([['NA', 'A', 1, [['NA', 'Na', 0, 0, 0]]], ['HOH', 'A', 2, [['O', 'O', 0, 0, 2.4], ['H1', 'H', 0.76, 0, 3], ['H2', 'H', -0.76, 0, 3]]]]);
  eq(M.find(na).sites.length, 0, 'Na+ is a counter-ion, not a site');
  eq(M.find(na, { alkali: true }).sites.length, 1, 'unless asked');
});

test('the files for MCPB.py', () => {
  const m = model(SITE), f = M.find(m);
  const out = M.prepare(m, f, { name: 'Prot-1!', ligands: { SO4: { mode: 'drop' }, HEM: { charge: -2 }, CPT: { charge: 0 } }, nprocs: 12, mem: '24GB' });
  eq(out.name, 'Prot1', 'a group name of letters and digits');
  const F = Object.fromEntries(out.files.map(x => [x.name, x.text]));
  ok(['Prot1.pdb', 'ZN.pdb', 'FE.pdb', 'PT.pdb', 'HEM.pdb', 'CPT.pdb', 'Prot1.in', 'Prot1_ss_bonds.txt', 'run_mcpb.sh', 'README_mcpb.txt'].every(n => F[n]), 'files: ' + Object.keys(F).join(' '));
  ok(!F['SO4.pdb'], 'no file for a residue left out');
  const pdb = F['Prot1.pdb'].split('\n'), atoms = pdb.filter(l => /^(ATOM|HETATM)/.test(l));
  ok(atoms.every((l, k) => +l.slice(6, 11) === k + 1), 'atom serials 1, 2, 3…');
  ok(!atoms.some(l => / HG /.test(l.slice(12, 16) + ' ') && /CYM|CYX/.test(l)), 'HG removed from CYM and CYX');
  ok(!atoms.some(l => l.slice(12, 16).trim() === 'HD1'), 'HD1 removed from the histidine that binds through ND1');
  ok(atoms.some(l => l.slice(17, 20) === 'HIE') && atoms.some(l => l.slice(17, 20) === 'CYM') && atoms.filter(l => l.slice(17, 20) === 'CYX').length > 0, 'renamed residues');
  ok(!atoms.some(l => l.slice(17, 20) === 'SO4'), 'SO4 left out');
  const ion = n => atoms.find(l => l.slice(12, 16).trim() === n && l.slice(17, 20).trim() === n);
  ok(ion('ZN') && ion('FE') && ion('PT'), 'metals as residues named by element');
  const ids = /^ion_ids (.*)$/m.exec(F['Prot1.in'])[1].split(' ').map(Number);
  eq(ids.map(k => atoms[k - 1].slice(12, 16).trim()).join(' '), 'ZN FE PT', 'ion_ids are the metals\' serials');
  const feLine = ion('FE'), hemLines = atoms.filter(l => l.slice(17, 20) === 'HEM');
  ok(+feLine.slice(22, 26) === +hemLines[0].slice(22, 26) + 1, 'Fe right after its heme, a residue of its own');
  ok(hemLines.length === 6 && !hemLines.some(l => /FE/.test(l.slice(12, 16))), 'the heme without its iron');
  const resIds = atoms.map(l => +l.slice(22, 26));
  ok(resIds.every((r, k) => k === 0 || r === resIds[k - 1] || r === resIds[k - 1] + 1), 'residues numbered without gaps');
  ok(pdb.filter(l => l === 'TER').length >= 6, 'TER records: ' + pdb.filter(l => l === 'TER').length);
  ok(/^ATOM {2}/.test(atoms[0]) && /^HETATM/.test(ion('ZN')), 'ATOM for protein, HETATM for the rest');
  eq(ion('ZN').slice(76, 78), 'ZN', 'element columns');
  // MCPB.py input
  const I = F['Prot1.in'];
  ok(/^original_pdb Prot1\.pdb$/m.test(I) && /^group_name Prot1$/m.test(I) && /^cut_off 2\.8$/m.test(I), 'input head');
  ok(/^ion_mol2files ZN\.mol2 FE\.mol2 PT\.mol2$/m.test(I), 'ion mol2 files');
  ok(/^naa_mol2files HEM\.mol2 CPT\.mol2$/m.test(I) && /^frcmod_files HEM\.frcmod CPT\.frcmod$/m.test(I), 'other residues');
  ok(/^large_opt 1$/m.test(I) && /^force_field ff14SB$/m.test(I) && /^water_model TIP3P$/m.test(I) && /^gaff 1$/m.test(I), 'defaults');
  ok(!/software_version|smmodel_spin/.test(I), 'MCPB.py\'s own defaults otherwise');
  // commands
  const C = out.commands;
  ok(C.includes('metalpdb2mol2.py -i ZN.pdb -o ZN.mol2 -c 2') && C.includes('metalpdb2mol2.py -i PT.pdb -o PT.mol2 -c 2'), 'ion mol2 files');
  ok(C.includes('antechamber -fi pdb -fo mol2 -i HEM.pdb -o HEM.mol2 -c bcc -nc -2 -at gaff -rn HEM -pf y') && C.includes('parmchk2 -i HEM.mol2 -o HEM.frcmod -f mol2'), 'antechamber and parmchk2');
  ok(C.includes('MCPB.py -i Prot1.in -s 1') && C.includes('bm-link0 Prot1_large_mk.com 12 24GB'), 'step 1 and the Gaussian resources');
  ok(out.stopAfter1 && !C.some(c => /^g16 /.test(c)), 'Pt: stops after step 1');
  ok(out.warnings.some(w => /Pt is beyond the 6-31G\* basis/.test(w)), 'and says why');
  ok(out.rest.includes('formchk Prot1_small_opt.chk Prot1_small_opt.fchk') && out.rest.includes('bm-leap-bonds Prot1_tleap.in Prot1_ss_bonds.txt') && out.rest[out.rest.length - 1] === 'tleap -s -f Prot1_tleap.in', 'the rest');
  eq(F['Prot1_ss_bonds.txt'], `bond mol.${+atoms.find(l => l.slice(17, 20) === 'CYX').slice(22, 26)}.SG mol.${+atoms.filter(l => l.slice(17, 20) === 'CYX').pop().slice(22, 26)}.SG\n`, 'disulfide bond line');
  eq(out.uses.join(), 'gaussian', 'Gaussian where it runs');
  ok(/sed -i -e '1i %NProcShared=12' -e '1i %Mem=24GB' -e '\/\^%\[Nn\]/.test(F['run_mcpb.sh']), 'the script sets the Gaussian resources');
  ok(/# Stopped after step 1/.test(F['run_mcpb.sh']) && /#   sed -i '\/= \*loadpdb\/r Prot1_ss_bonds\.txt' Prot1_tleap\.in/.test(F['run_mcpb.sh']), 'and lists the rest');
  ok(/Metal sites/.test(F['README_mcpb.txt']) && /HIS 2 A: HIS -> HIE/.test(F['README_mcpb.txt']) && /What to check/.test(F['README_mcpb.txt']), 'README');
  // a Zn site alone runs to the end
  const zf = M.find(m);
  const z = M.prepare(m, zf, { name: 'zn', metals: { [zf.sites.find(s => s.el === 'Fe').metal]: { use: false }, [zf.sites.find(s => s.el === 'Pt').metal]: { use: false } },
    ligands: { SO4: { mode: 'drop' }, HEM: { mode: 'files' }, CPT: { mode: 'drop' } }, forceField: 'ff19SB', smSpin: 1, lgSpin: 1 });
  ok(!z.stopAfter1 && z.commands.includes('g16 zn_small_opt.com') && z.commands[z.commands.length - 1] === 'tleap -s -f zn_tleap.in', 'Zn: the whole pipeline');
  ok(z.commands.includes('bm-leap-bonds zn_tleap.in zn_ss_bonds.txt'), 'with the disulfide bonds');
  ok(/^water_model OPC$/m.test(z.input) && /^force_field ff19SB$/m.test(z.input) && /^smmodel_spin 1$/m.test(z.input), 'ff19SB with OPC, spins');
  ok(/^ion_ids \d+$/m.test(z.input) && /^ion_mol2files ZN\.mol2$/m.test(z.input), 'only the Zn');
  ok(z.own.join() === 'HEM' && z.notes.some(n => /Add your own HEM\.mol2 and HEM\.frcmod/.test(n)), 'own ligand files');
  ok(!z.files.some(x => x.name === 'HEM.pdb'), 'no antechamber input for them');
  ok(/ FE {3}HEM B /.test(z.files.find(x => x.name === 'zn.pdb').text), 'the iron stays in its heme when it is not parametrized');
  // two charges for one element
  ok(M.prepare(m, zf, { metals: { [zf.sites[0].metal]: { charge: 2 } }, ligands: { SO4: { mode: 'drop' } } }).ionIds.length === 3, 'one charge per element is fine');
  const two = model(SITE.concat([['ZN', 'D', 10, [['ZN', 'Zn', 0, 40, 0]]], ['HOH', 'D', 11, [['O', 'O', 0, 40, 2.1], ['H1', 'H', 0.76, 40, 2.69], ['H2', 'H', -0.76, 40, 2.69]]]]));
  const tf = M.find(two), zns = tf.sites.filter(s => s.el === 'Zn');
  throws(() => M.prepare(two, tf, { metals: { [zns[1].metal]: { charge: 1 } } }), /different charges/, 'two Zn charges');
  // chain breaks end the chain
  const gap = JSON.parse(JSON.stringify(SITE));
  gap[3][3] = cys(4, 40, [32.04, 0, 0], false);   // CYS 4 far from CYS 3's C
  const gpdb = M.prepare(model(gap), M.find(model(gap)), { ligands: { SO4: { mode: 'drop' } } }).files[0].text.split('\n');
  const k4 = gpdb.findIndex(l => /^ATOM/.test(l) && +l.slice(22, 26) === 4);
  eq(gpdb[k4 - 1], 'TER', 'a chain break gets a TER');
});

console.log(`metal site: ${pass} passed, ${fail} failed`);
if (fail) { for (const f of failures) console.log('  FAIL ' + f); process.exit(1); }
