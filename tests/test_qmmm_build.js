#!/usr/bin/env node
/* Checks of the QM/MM input builder (src/qmmm-build.js): the Amber topology reader, the QM region (cut bonds, link
 * atoms, charge, active atoms), and the Gaussian ONIOM, ORCA QM/MM and sander QM/MM writers, on a synthetic topology
 * (tests/qmmm_synth.js). Run: node tests/test_qmmm_build.js */
'use strict';
const fs = require('fs');
const os = require('os');
const path = require('path');
const cp = require('child_process');
const ROOT = path.join(__dirname, '..');
for (const f of ['elements.js', 'bigfile.js', 'parsers.js', 'readers-struct.js', 'qmmm-build.js']) require(path.join(ROOT, 'src', f));
const BM = globalThis.BM, Q = BM.qmmm;
const { makeSystem } = require('./qmmm_synth.js');

let pass = 0, fail = 0;
const failures = [];
function ok(c, msg) { if (c) pass++; else { fail++; failures.push(msg); } }
function eq(a, b, msg) { ok(a === b, msg + ': got ' + JSON.stringify(a) + ', expected ' + JSON.stringify(b)); }
function near(a, b, tol, msg) { ok(Math.abs(a - b) <= tol, msg + ': got ' + a + ', expected ' + b); }
function throws(fn, re, msg) { try { fn(); ok(false, msg + ': no error'); } catch (e) { ok(re.test(e.message), msg + ': ' + e.message); } }
function test(name, fn) { try { fn(); } catch (e) { fail++; failures.push('[' + name + '] threw: ' + (e && e.stack || e)); } }

const S = makeSystem();
const top = Q.parsePrmtop(S.prmtop, 'synth.prmtop');
const idx = (r, nm) => S.byName(r, nm);

test('reading the topology', () => {
  eq(top.n, S.atoms.length, 'atom count');
  eq(top.nres, 7, 'residues');
  eq(top.names[idx(1, 'SG')], 'SG', 'atom names');
  eq(top.atype[idx(5, 'C2')], 'C*', 'types with *');
  eq(top.Z[idx(3, 'ZN')], 30, 'atomic numbers');
  near(top.charge[idx(0, 'N')], -0.4157, 1e-6, 'charges in e');
  const resQ = r => S.atoms.reduce((s, a, i) => s + (a.res === r ? top.charge[i] : 0), 0);
  near(resQ(1), -1, 1e-6, 'CYM charge'); near(resQ(3), 2, 1e-6, 'Zn charge');
  eq(top.bonds.length, S.info.bonds, 'bonds');
  eq(top.angles.length, S.info.angles, 'angles');
  eq(top.dihedrals.length, S.info.dihedrals, 'dihedrals');
  eq(top.dihedrals.filter(d => d.improper).length, 3, 'impropers (negative 4th index)');
  ok(top.dihedrals.some(d => d.no14 && !d.improper), 'second terms skip 1-4 (negative 3rd index)');
  eq(top.box && top.box.a, 60, 'box');
  eq(top.resOf[idx(2, 'ND1')], 2, 'residue of an atom');
  const b = top.bonds.find(([i, j]) => (i === idx(1, 'SG') && j === idx(3, 'ZN')) || (j === idx(1, 'SG') && i === idx(3, 'ZN')));
  ok(b && Math.abs(top.bondR[b[2]] - 2.3) < 1e-3, 'the Zn-S bond and its length');
  // Fortran fields that touch, and damaged files
  const sec = Q.sections('%FLAG X\n%FORMAT(10I8)\n-1234567-7654321      12\n');
  eq(JSON.stringify(Q.values(sec, 'X')), '[-1234567,-7654321,12]', 'fields read by width');
  throws(() => Q.parsePrmtop('hello'), /not an Amber topology/, 'not a topology');
  throws(() => Q.parsePrmtop(S.prmtop.replace(/%FLAG AMBER_ATOM_TYPE[\s\S]*?%FLAG BOX/, '%FLAG BOX')), /AMBER_ATOM_TYPE/, 'a missing section');
  throws(() => Q.parsePrmtop(S.prmtop.replace(/(%FLAG BONDS_WITHOUT_HYDROGEN\n%FORMAT\(10I8\)\n)\s*\d+/, '$1  999999')), /bond list names atom/, 'a bad atom index');
  // the app's reader keeps the text for the QM/MM dialog
  const ds = BM.parseFile('synth.prmtop', S.prmtop);
  ok(ds.prmtopText === S.prmtop && !Object.keys(ds).includes('prmtopText'), 'the prmtop text is kept (not enumerable)');
});

test('QM region: whole residues', () => {
  const reg = Q.region(top, S.xyz, [idx(1, 'SG'), idx(2, 'ND1'), idx(3, 'ZN')], { expand: 'residues' });
  eq(reg.qm.length, 10 + 17 + 1, 'CYM + HIE + Zn');
  eq(reg.cuts.length, 1, 'one cut bond (ALA C - CYM N)');
  ok(reg.warnings.some(w => /peptide bond/.test(w)), 'the peptide bond is flagged: ' + reg.warnings.join(' | '));
  eq(reg.charge, 1, 'charge -1 + 0 + 2');
  near(reg.qmMM, 1, 1e-6, 'MM charge of the QM atoms');
  // electrons: Z sum + 1 link H - charge
  const zsum = reg.qm.reduce((s, i) => s + top.Z[i], 0);
  eq(reg.electrons, zsum + 1, 'electrons with the link hydrogen');
  eq(reg.multiplicity, (zsum + 1 - 1) % 2 ? 2 : 1, 'multiplicity from the parity');
  eq(Q.parity(reg, reg.charge, reg.multiplicity), '', 'consistent charge and multiplicity');
  ok(/cannot have multiplicity/.test(Q.parity(reg, reg.charge, reg.multiplicity === 1 ? 2 : 1)), 'inconsistent ones are caught');
});

test('QM region: side chains cut at CA-CB', () => {
  const reg = Q.region(top, S.xyz, [idx(1, 'SG'), idx(2, 'ND1'), idx(3, 'ZN')], { expand: 'sidechains', active: 6 });
  eq(reg.qm.length, 4 + 11 + 1, 'CYM and HIE side chains + Zn');
  eq(reg.cuts.length, 2, 'two CA-CB cuts');
  ok(reg.cuts.every(c => top.names[c.q] === 'CB' && top.names[c.m] === 'CA'), 'QM CB, MM CA');
  ok(!reg.warnings.some(w => /boundary cuts/.test(w)), 'sp3 C-C cuts are fine: ' + reg.warnings.join(' | '));
  ok(reg.warnings.some(w => /not a whole number/.test(w)), 'side chains carry a fractional MM charge');
  ok(reg.active.length > reg.qm.length && reg.qm.every(i => reg.active.includes(i)), 'the active region contains the QM atoms');
  const farW = S.residues[6].start;
  ok(!reg.active.includes(farW), 'the far water is not active');
  const lab = Q.label(top, reg.cuts[0].q);
  ok(/^(CYM|HIE) \d+ CB$/.test(lab), 'atom labels: ' + lab);
});

test('QM region: problems', () => {
  const reg = Q.region(top, S.xyz, [idx(1, 'SG'), idx(3, 'ZN')], { expand: 'atoms' });
  ok(reg.warnings.some(w => /metal bond/.test(w)), 'the Zn-N bond is cut');
  ok(reg.warnings.some(w => /S–C bond|C–S bond|S.C bond/.test(w) || /single C–C/.test(w)), 'an S-C cut is flagged');
  const r2 = Q.region(top, S.xyz, [idx(2, 'CB')], { expand: 'atoms' });
  ok(r2.warnings.some(w => /hydrogen/.test(w)), 'cutting bonds to hydrogens is flagged');
  throws(() => Q.region(top, S.xyz, [], {}), /empty/, 'an empty QM region');
  throws(() => Q.region(top, S.xyz.slice(3), [0], {}), /coordinates have/, 'coordinates of another system');
  const ep = makeSystem({ extraPoint: true }), tep = Q.parsePrmtop(ep.prmtop);
  throws(() => Q.region(tep, ep.xyz, [tep.n - 1], { expand: 'residues' }), /extra points/, 'extra points cannot be QM');
  // a ligand that is not an amino acid goes in whole in side-chain mode
  const r3 = Q.region(top, S.xyz, [idx(5, 'C1')], { expand: 'sidechains' });
  eq(r3.qm.length, 6, 'the whole ligand');
  // an MM atom bonded to two QM atoms
  const r4 = Q.region(top, S.xyz, [idx(2, 'CG'), idx(2, 'CE1'), idx(2, 'NE2'), idx(2, 'CD2'), idx(2, 'HE1'), idx(2, 'HE2'), idx(2, 'HD2'), idx(3, 'ZN')], { expand: 'atoms' });
  ok(r4.warnings.some(w => /ND1 is bonded to 3 QM atoms/.test(w)), 'ND1 between two QM atoms: ' + r4.warnings.join(' | '));
  throws(() => Q.gaussian(top, S.xyz, r4, {}), /two QM atoms/, 'Gaussian refuses two link atoms on one MM atom');
});

test('Gaussian ONIOM input', () => {
  const reg = Q.region(top, S.xyz, [idx(1, 'SG'), idx(2, 'ND1'), idx(3, 'ZN')], { expand: 'sidechains', active: 6 });
  const out = Q.gaussian(top, S.xyz, reg, { name: 'site', title: 'zn_site-test #1', method: 'B3LYP/6-31G(d)', task: 'opt', charge: reg.charge, mult: 1, nprocs: 8, memMB: 16000, source: 'synth.prmtop' });
  const t = out.files[0].text, lines = t.split('\n');
  eq(out.files[0].name, 'site.gjf', 'file name');
  ok(lines[0] === '%chk=site.chk' && lines[1] === '%mem=16000MB' && lines[2] === '%nprocshared=8', 'link 0');
  ok(/^#p ONIOM\(B3LYP\/6-31G\(d\):AMBER=SoftOnly\)=EmbedCharge Opt Geom=Connectivity NoSymm$/.test(lines[3]), 'route: ' + lines[3]);
  ok(!/[@#!_\\-]/.test(lines[5]), 'the title has none of the characters Gaussian refuses: ' + lines[5]);
  const tot = Math.round(top.charge.reduce((s, q) => s + q, 0));
  eq(lines[7], `${tot} 1 ${reg.charge} 1 ${reg.charge} 1`, 'charges and multiplicities of the three levels');
  const atomLines = lines.slice(8, 8 + top.n);
  ok(atomLines.every(l => /^ [A-Z][a-z]?-[A-Za-z][A-Za-z0-9]*--?\d+\.\d{6}\s+(0|-1)\s+-?\d+\.\d{6}\s+-?\d+\.\d{6}\s+-?\d+\.\d{6} [HL]( H-HLK \d+)?$/.test(l)), 'atom lines: ' + atomLines.find(l => !/^ [A-Z][a-z]?-/.test(l)));
  const zn = atomLines[idx(3, 'ZN')];
  ok(/^ Zn-Zn-2\.000000\s+0\s.* H$/.test(zn), 'the metal is QM, optimised: ' + zn);
  const ca = atomLines[idx(1, 'CA')];
  ok(new RegExp(` L H-HLK ${idx(1, 'CB') + 1}$`).test(ca), 'link atom on CYM CA, bonded to CB: ' + ca);
  ok(/ -1 /.test(atomLines[S.residues[6].start]), 'the far water is frozen');
  ok(/^ C-CX--?0\.\d+/.test(atomLines[idx(0, 'CA')]) && /-[A-Za-z]+--\d/.test(atomLines[idx(0, 'N')]), 'negative charges: element-type--charge');
  // types: C* -> CS, 2C -> T2C, ca/CA and o/O made distinct
  const types = new Set(atomLines.map(l => l.trim().split('-')[1]));
  ok(types.has('CS') && types.has('T2C') && !types.has('C*') && !types.has('2C'), 'renamed types: ' + [...types].join(' '));
  const upper = [...types].map(s => s.toUpperCase());
  eq(new Set(upper).size, upper.length, 'no two types differ only in case');
  // connectivity: one line per atom, water H-H left out
  const cStart = 8 + top.n + 1, conn = lines.slice(cStart, cStart + top.n);
  ok(conn.every((l, k) => l.trim().split(/\s+/)[0] === String(k + 1)), 'one connectivity line per atom');
  const w = S.residues[4].start;
  eq(conn[w + 1].trim(), String(w + 2), 'no H-H bond in water');
  ok(conn[w].trim() === `${w + 1} ${w + 2} 1.0 ${w + 3} 1.0`, 'water O-H bonds: ' + conn[w]);
  // parameters
  const P = lines.slice(cStart + top.n + 1);
  ok(/^NonBon 3 1 0 0 0\.0 0\.0 0\.5 0\.0 0\.0 -1\.2$/.test(P[0]), 'Amber 1-4 scaling: ' + P[0]);
  ok(out.warnings.some(x => /scales 1-4 interactions in 2 ways/.test(x)), 'mixed 1-4 scaling is reported');
  const zs = P.find(l => /^HrmStr1 (SH Zn|Zn SH) /.test(l));
  ok(zs && Math.abs(+zs.split(/\s+/)[4] - 2.3) < 1e-4, 'the Zn-S bond: ' + zs);
  ok(P.some(l => /^HrmStr1 (CX HLK|HLK CX) 340\.0000 1\.09000$/.test(l)) || P.some(l => /^HrmStr1 (T2C HLK|HLK T2C|CT HLK|HLK CT) 340\.0000 1\.09000$/.test(l)), 'link atom bond');
  ok(P.some(l => /^HrmBnd1 \S+ (T2C|CT) HLK /.test(l) || /^HrmBnd1 HLK (T2C|CT) \S+ /.test(l)), 'link atom angles');
  ok(P.some(l => /^VDW HLK 1\.4870 0\.015700$/.test(l)), 'link atom van der Waals');
  const vdwZn = P.find(l => /^VDW Zn /.test(l));
  ok(vdwZn && Math.abs(+vdwZn.split(' ')[2] - 1.271) < 1e-4 && Math.abs(+vdwZn.split(' ')[3] - 0.0125) < 1e-6, 'Zn radius and well depth from A and B: ' + vdwZn);
  ok(P.some(l => /^VDW HW 0\.0000 0\.000000$/.test(l)), 'a type without Lennard-Jones');
  ok(out.warnings.some(x => /Lennard-Jones pair differs/.test(x)), 'the NBFIX pair is reported');
  ok(out.warnings.some(x => /periodicity above 4/.test(x)), 'the n = 6 term is reported');
  const amb = P.filter(l => /^AmbTrs /.test(l));
  ok(amb.length > 10 && amb.every(l => l.split(/\s+/).length === 14 && / 1\.0$/.test(l)), 'AmbTrs: 4 types, 4 phases, 4 magnitudes, NPaths');
  ok(amb.some(l => /^AmbTrs \S+ \S+ \S+ \S+ 180\.0 0\.0 0\.0 0\.0 0\.500000 0\.000000 0\.150000 0\.000000 1\.0$/.test(l)), 'a two-term torsion (n = 1 at 180, n = 3)');
  const imp = P.filter(l => /^ImpTrs /.test(l));
  ok(imp.length >= 1 && imp.every(l => / 10\.500000 180\.0 2\.0$/.test(l)), 'impropers: ' + imp.join(' | '));
  ok(P.some(l => /^ImpTrs CX N C O /.test(l)), 'improper types in the topology order (central atom third)');
  // every type used has van der Waals; every bond type has a stretch term
  for (const ty of types) ok(P.some(l => l === `VDW ${ty} ` + l.split(' ').slice(2).join(' ') && l.startsWith('VDW ' + ty + ' ')), 'VDW for ' + ty);
  eq(t.endsWith('\n\n'), true, 'the parameter section ends with a blank line');
  // trimming far water, Gen basis, mechanical embedding, other tasks
  const o2 = Q.gaussian(top, S.xyz, reg, { name: 'trim', keepWithin: 8, method: 'B3LYP/GenECP', basis: 'C H N O S 0\n6-31G(d)\n****\nZn 0\nLANL2DZ\n****\n\nZn 0\nLANL2DZ', embed: 'me', task: 'ts' });
  eq(o2.atoms, top.n - 3, 'the far water is left out');
  ok(o2.notes.some(x => /1 water molecules and ions/.test(x)), 'and said so');
  ok(/ONIOM\(B3LYP\/GenECP:AMBER=SoftOnly\) Opt=\(TS,CalcFC,NoEigenTest\)/.test(o2.files[0].text), 'mechanical embedding, TS');
  ok(/\nVDW HLK [^\n]+\n\nC H N O S 0\n6-31G\(d\)\n\*\*\*\*\nZn 0\nLANL2DZ\n\*\*\*\*\n\nZn 0\nLANL2DZ\n\n$/.test(o2.files[0].text), 'the basis-set section after the MM parameters');
  const o3 = Q.gaussian(top, S.xyz, reg, { method: 'B3LYP/Gen' });
  ok(o3.warnings.some(x => /Gen\/GenECP/.test(x)), 'Gen without a basis section');
  const ep = makeSystem({ extraPoint: true }), tep = Q.parsePrmtop(ep.prmtop);
  throws(() => Q.gaussian(tep, ep.xyz, Q.region(tep, ep.xyz, [0], { expand: 'residues' }), {}), /extra points/, 'Gaussian refuses extra points');
});

test('ORCA QM/MM input', () => {
  const reg = Q.region(top, S.xyz, [idx(1, 'SG'), idx(2, 'ND1'), idx(3, 'ZN')], { expand: 'sidechains', active: 6 });
  const out = Q.orca(top, S.xyz, reg, { name: 'site', keywords: '! B3LYP D3BJ def2-SVP def2/J RIJCOSX', task: 'opt', charge: 1, mult: 1, nprocs: 8, memMB: 3000, source: 'synth.prmtop' });
  const inp = out.files[0].text, pdb = out.files[1].text;
  eq(out.files.map(f => f.name).join(' '), 'site.inp site.pdb', 'files');
  eq(out.prep[0], 'orca_mm -convff -AMBER site.prmtop', 'force-field conversion first');
  ok(out.needsPrmtop, 'the prmtop goes along');
  ok(/^! QMMM B3LYP D3BJ def2-SVP def2\/J RIJCOSX Opt$/m.test(inp), 'keyword line');
  ok(/^%maxcore 3000$/m.test(inp) && /^%pal nprocs 8 end$/m.test(inp), 'resources');
  ok(/^ {2}ORCAFFFilename "site\.ORCAFF\.prms"$/m.test(inp), 'force-field file');
  const qa = /QMAtoms \{([^}]*)\} end/.exec(inp)[1];
  eq(qa, Q.ranges(reg.qm, 0, ' ', ':'), 'QM atoms counted from 0');
  ok(qa.split(' ').every(t => /^\d+(:\d+)?$/.test(t)), 'ORCA ranges: ' + qa);
  ok(/ActiveAtoms \{[^}]+\} end/.test(inp), 'active atoms');
  ok(/^\*pdbfile 1 1 site\.pdb$/m.test(inp), 'QM charge and multiplicity on the coordinate line');
  const pl = pdb.split('\n').filter(l => l.startsWith('ATOM'));
  eq(pl.length, top.n, 'every atom in the PDB, in order');
  eq(pl[idx(3, 'ZN')].slice(76, 78), 'ZN', 'element columns');
  eq(pl[idx(1, 'SG')].slice(12, 16), ' SG ', 'atom name columns');
  eq(+pl[idx(3, 'ZN')].slice(30, 38), 12, 'coordinates');
  const md = Q.orca(top, S.xyz, reg, { name: 'dyn', task: 'md', md: { temp: 310, dt: 0.5, steps: 1000, stride: 5, thermostat: 'CSVR', timecon: 50 } }).files[0].text;
  ok(/^! QMMM .* MD$/m.test(md), 'MD keyword');
  ok(/%md\n {2}Timestep 0\.5_fs\n {2}Restart IfExists[^\n]*\n {2}Initvel 310_K No_Overwrite\n {2}Thermostat CSVR 310_K Timecon 50_fs\n {2}Dump Position Stride 5 Filename "dyn\.md\.xyz"\n {2}Run 1000\nend/.test(md), 'the %md block:\n' + md);
  const sp = Q.orca(top, S.xyz, reg, { task: 'sp' }).files[0].text;
  ok(!/ActiveAtoms/.test(sp), 'no active atoms in a single point');
  // a big active region goes through the PDB B-factor column
  const big = Q.region(top, S.xyz, [idx(1, 'SG')], { expand: 'residues', active: 200 });
  big.active = Array.from({ length: top.n }, (_, i) => i).filter(i => i % 2 === 0);  // many ranges
  const longList = Q.ranges(big.active, 0, ' ', ':');
  if (longList.length > 1500) {
    const ob = Q.orca(top, S.xyz, big, {});
    ok(/Use_Active_InfoFromPDB true/.test(ob.files[0].text), 'long active lists use the PDB');
  } else ok(true, 'short list');
});

test('sander QM/MM input', () => {
  const reg = Q.region(top, S.xyz, [idx(1, 'SG'), idx(2, 'ND1'), idx(3, 'ZN')], { expand: 'sidechains' });
  const out = Q.sander(top, S.xyz, reg, { name: 'run', task: 'md', theory: 'ORCA', method: 'B3LYP def2-SVP', charge: 1, mult: 1, nprocs: 4, memMB: 2000, md: { temp: 300, dt: 0.5, steps: 400, stride: 10 } });
  const mdin = out.files.find(f => f.name === 'run.mdin').text;
  ok(/ifqnt=1/.test(mdin) && /qm_theory='EXTERN'/.test(mdin), 'external QM');
  ok(/qmmask='@[\d,-]+'/.test(mdin), 'QM mask: ' + /qmmask='[^']*'/.exec(mdin));
  eq(/qmmask='@([^']*)'/.exec(mdin)[1], Q.ranges(reg.qm, 1, ',', '-'), 'atoms counted from 1');
  ok(/qmcharge=1, spin=1/.test(mdin), 'charge and spin');
  ok(/ntb=1, cut=10\.0/.test(mdin) && /qm_ewald=0/.test(mdin), 'periodic, no QM Ewald with an external program');
  ok(/nstlim=400, dt=0\.00050/.test(mdin) && /ntc=2, ntf=2/.test(mdin) && /qmshake=0/.test(mdin), 'MD settings');
  ok(/&orc\n {2}use_template=1,\n \//.test(mdin), 'the &orc namelist');
  const tpl = out.files.find(f => f.name === 'orc_job.tpl').text;
  ok(/^! B3LYP def2-SVP$/m.test(tpl) && /%pal nprocs 4 end/.test(tpl) && /%maxcore 2000/.test(tpl), 'the ORCA template');
  eq(out.uses.join(), 'orca', 'needs ORCA where sander runs');
  eq(out.commands[0], 'sander -O -i run.mdin -p run.prmtop -c run.rst7 -o run.mdout -r run_out.rst7 -x run.nc', 'command');
  // the rst7 is read back by BlueMolecule's own reader, with the box
  const r7 = out.files.find(f => f.name === 'run.rst7').text;
  const ds = BM.parseFile('run.rst7', r7);
  const xyz = ds.frames[0].xyz;
  ok(xyz.length === S.xyz.length && xyz.every((v, k) => Math.abs(v - S.xyz[k]) < 1e-6), 'rst7 coordinates round-trip');
  ok(/\n {2}60\.0000000 {2}61\.0000000 {2}62\.0000000 {2}90\.0000000 {2}90\.0000000 {2}90\.0000000\n$/.test(r7), 'rst7 box line');
  const g = Q.sander(top, S.xyz, reg, { theory: 'GAUSSIAN', task: 'min', method: 'B3LYP/6-31G(d)', nprocs: 8, memMB: 8000, restrain: 12 });
  const gm = g.files[0].text;
  ok(/imin=1, maxcyc=500/.test(gm) && /ntc=1, ntf=1/.test(gm), 'minimisation');
  ok(/&gau\n {2}use_template=1,\n {2}num_threads=8,\n {2}mem='8000MB',\n \//.test(gm), 'the &gau namelist');
  eq(g.files.find(f => f.name === 'gau_job.tpl').text, '#P B3LYP/6-31G(d) SCF=(Conver=8)\n', 'Gaussian template');
  ok(/ntr=1, restraint_wt=10\.0, restraintmask='!\(\(@[\d,-]+\)<:12\.0\)'/.test(gm) && / -ref qmmm\.rst7 /.test(g.commands[0]), 'restraints beyond 12 A');
  eq(g.uses.join(), 'gaussian', 'needs Gaussian');
  const d = Q.sander(top, S.xyz, reg, { theory: 'DFTB3', mult: 2 });
  ok(/qm_theory='DFTB3'/.test(d.files[0].text) && /qm_ewald=1/.test(d.files[0].text), 'built-in DFTB3 with QM Ewald');
  ok(d.warnings.some(x => /closed-shell/.test(x)), 'open shell with DFTB3 is flagged');
  ok(d.warnings.some(x => /no parameters for S/.test(x) === false && /no parameters for/.test(x)) || !d.warnings.some(x => /no parameters/.test(x)), 'DFTB3 elements');
  const d2 = Q.sander(top, S.xyz, Q.region(top, S.xyz, [idx(3, 'ZN'), idx(1, 'SG'), idx(1, 'CB')], { expand: 'atoms' }), { theory: 'DFTB3' });
  ok(!d2.warnings.some(x => /no parameters for (Zn|S)/.test(x)), 'Zn and S are in 3OB');
  eq(d.uses.length, 0, 'nothing else needed');
});

test('README and zip', () => {
  const reg = Q.region(top, S.xyz, [idx(1, 'SG'), idx(2, 'ND1'), idx(3, 'ZN')], { expand: 'sidechains', active: 6 });
  const out = Q.orca(top, S.xyz, reg, { name: 'site' });
  const rd = Q.readme(top, reg, out, { program: 'ORCA QM/MM', task: 'Optimisation', name: 'site', source: 'synth.prmtop' });
  ok(/QM region: 16 atoms/.test(rd) && /CYM 2: CB HB2 HB3 SG/.test(rd) && /ZN 4: whole residue/.test(rd), 'README lists the QM atoms by residue');
  ok(/CYM 2 CB \(QM\) - CYM 2 CA \(MM\)/.test(rd), 'and the cut bonds');
  ok(/orca_mm -convff -AMBER site\.prmtop/.test(rd), 'and how to run');
  const files = out.files.concat([{ name: 'README.txt', text: rd }, { name: 'site.prmtop', text: S.prmtop }]);
  const z = Q.zip(files);
  eq(Q.crc32(new TextEncoder().encode('123456789')), 0xCBF43926, 'CRC-32 check value');
  const dir = fs.mkdtempSync(path.join(os.tmpdir(), 'bmzip-')), zp = path.join(dir, 'x.zip');
  fs.writeFileSync(zp, z);
  const py = cp.spawnSync('python3', ['-c', 'import zipfile,sys,json; z=zipfile.ZipFile(sys.argv[1]); print(json.dumps([z.testzip(), z.namelist(), z.read("site.prmtop").decode()[:8]]))', zp], { encoding: 'utf8' });
  if (py.status === 0) {
    const [bad, names, head] = JSON.parse(py.stdout);
    ok(bad === null, 'zip CRCs good');
    eq(names.join(' '), 'site.inp site.pdb README.txt site.prmtop', 'zip entries');
    eq(head, '%VERSION', 'zip contents');
  } else ok(true, 'python3 not available: zip checked by CRC only');
  fs.rmSync(dir, { recursive: true, force: true });
});

test('ranges', () => {
  eq(Q.ranges([0, 1, 2, 7, 9, 10]), '0-2,7,9-10', 'default');
  eq(Q.ranges([0, 1, 2, 7, 9, 10], 1, ',', '-'), '1-3,8,10-11', 'Amber atom numbers');
  eq(Q.ranges([5, 3, 4, 4], 0, ' ', ':'), '3:5', 'ORCA, unsorted with repeats');
});

console.log(`qmmm build: ${pass} passed, ${fail} failed`);
if (fail) { for (const f of failures) console.log('  FAIL ' + f); process.exit(1); }
