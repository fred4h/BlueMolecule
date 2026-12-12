// Browser checks of 2.6.4 in dist/BlueMolecule.html (headless Chromium):
//   - undo brings back the frozen atoms of that moment
//   - editing keeps chain IDs; a new element renames the atom
//   - displacing along a normal mode is an undoable edit
//   - the Info-tab charges table does not list charges that no longer fit the atoms
//   - supercells keep the bonds between their copies; slab layers are held to the input's limit
//   - coordinates are attached to a waiting topology only when the elements match
//   - a UV-Vis plot with no usable excitation energy has no NaN rows
// Usage: node tests/browser_264_test.js
const { chromium } = require('playwright');
const path = require('path');

const ROOT = path.resolve(__dirname, '..');
const HTML = 'file://' + path.join(ROOT, 'dist', 'BlueMolecule.html');
const FIX = path.join(ROOT, 'tests', 'fixtures');

let failures = 0, passes = 0;
const check = (cond, msg) => { if (cond) passes++; else { failures++; console.log('  FAIL:', msg); } };

async function newPage(browser, w, h, errors) {
  const page = await (await browser.newContext({ viewport: { width: w, height: h } })).newPage();
  page.on('pageerror', e => errors.push('pageerror: ' + e.message));
  page.on('console', m => { if (m.type() === 'error' && !/Failed to load resource/.test(m.text())) errors.push('console: ' + m.text()); });
  await page.goto(HTML);
  await page.waitForFunction(() => window.BM && window.BM.app);
  return page;
}
const open = async (page, f) => {
  const n = await page.evaluate(() => BM.app.state.docs.length);
  await page.setInputFiles('#file-input', path.join(FIX, f));
  await page.waitForFunction(n => BM.app.state.docs.length > n, n);
  await page.waitForTimeout(250);
};
const tab = async (page, t) => { await page.click('#tabs [data-tab="' + t + '"]'); await page.waitForTimeout(100); };
const unfold = async (page, id) => { const folded = await page.$eval(`.bsec[data-sec="${id}"]`, e => e.classList.contains('folded')); if (folded) await page.click(`.bsec[data-sec="${id}"] h3`); };

(async () => {
  const browser = await chromium.launch({ args: ['--enable-unsafe-swiftshader'] });
  const errors = [];
  const page = await newPage(browser, 1440, 900, errors);
  await page.evaluate(() => { window.__saved = []; window.__bmSaveHook = async (name, blob) => { window.__saved.push({ name, text: await blob.text() }); }; });

  // ------------------------------------------------------------ undo and frozen atoms
  await open(page, 'g16_water_optfreq.log');
  let r = await page.evaluate(() => {
    const a = BM.app, d = a.state.active;
    d.frozen = [2]; d.selection = [0];
    a.editDelete();
    const after = d.frozen.slice();
    a.undo(false);
    return { after, undone: d.frozen.slice(), n: a.curFrame(d).Z.length };
  });
  check(JSON.stringify(r.after) === '[1]', 'deleting atom 1 renumbers the frozen atom 3 to 2: ' + JSON.stringify(r));
  check(JSON.stringify(r.undone) === '[2]' && r.n === 3, 'undo brings the frozen atom back to atom 3: ' + JSON.stringify(r));

  // ------------------------------------------------------------ displacement along a normal mode
  r = await page.evaluate(() => {
    const a = BM.app, d = a.state.active;
    d.selection = [2]; a.editDelete(); a.undo(false);   // something to redo
    const redo0 = d.redo.length;
    a.selectVib(d, 0, false);
    const n0 = d.data.frames.length, u0 = d.undo.length, eq = d.data.frames[d.data.vibrations.frameIndex];
    a.displace(1);
    const f = a.curFrame(d), moved = Math.max(...Array.from(f.xyz, (x, i) => Math.abs(x - eq.xyz[i])));
    const out = { redo0, frames: d.data.frames.length - n0, undo: d.undo.length - u0, label: f.label, moved, redo: d.redo.length };
    a.undo(false);
    out.back = Math.max(...Array.from(a.curFrame(d).xyz, (x, i) => Math.abs(x - eq.xyz[i])));
    return out;
  });
  check(r.frames === 1 && r.undo === 1 && r.moved > 0.1 && /^ν1 \+/.test(r.label), 'displacement: one new geometry and one undo step: ' + JSON.stringify(r));
  check(r.redo0 === 1 && r.redo === 0, 'displacement clears redo like any edit: ' + JSON.stringify(r));
  check(r.back < 1e-9, 'undo takes the displacement back: ' + r.back);

  // ------------------------------------------------------------ the charges table after deleting an atom
  r = await page.evaluate(() => {
    const a = BM.app, d = a.state.active;
    d.data.charges = { Mulliken: [0.5, -0.25, -0.25] }; d.chargeScheme = 'Mulliken';
    d.tab = 'info'; a.renderPanel();
    const rows0 = document.querySelectorAll('#sec-charges tr.row').length;
    d.selection = [2]; a.editDelete(); d.tab = 'info'; a.renderPanel();
    return { rows0, rows: document.querySelectorAll('#sec-charges tr.row').length, note: !!document.querySelector('#charges-misfit'),
      x3: /X3/.test((document.querySelector('#sec-charges') || {}).textContent || '') };
  });
  check(r.rows0 === 3 && r.rows === 0 && r.note && !r.x3, 'charges that do not fit the atoms on screen are not listed: ' + JSON.stringify(r));

  // ------------------------------------------------------------ chains through an edit; element change renames the atom
  await open(page, 'peptide_ions_elements.pdb');
  r = await page.evaluate(() => {
    const a = BM.app, d = a.state.active, ch0 = a.curFrame(d).chains.slice();
    d.selection = [22]; a.editDelete();
    const f = a.curFrame(d), kept = JSON.stringify(f.chains) === JSON.stringify(ch0.slice(0, 22)), n = f.chains && f.chains.length;
    a.undo(false);
    return { kept, n, back: JSON.stringify(a.curFrame(d).chains) === JSON.stringify(ch0) };
  });
  check(r.kept && r.n === 22, 'deleting an atom keeps the chain IDs of the others: ' + JSON.stringify(r));
  check(r.back, 'undo keeps the chain IDs');
  await tab(page, 'build');
  await page.evaluate(() => { BM.app.state.active.selection = [0]; BM.app.renderPanel(); });
  await page.fill('#edit-el', 'O');
  await page.click('[data-act="edit-element"]');
  await page.waitForTimeout(150);
  r = await page.evaluate(async () => {
    const a = BM.app, d = a.state.active, f = a.curFrame(d);
    window.__saved = [];
    a.exportSimple('pdb');
    await new Promise(res => setTimeout(res, 150));
    const line = window.__saved[0].text.split('\n').find(l => /^(ATOM|HETATM)/.test(l));
    return { z: f.Z[0], name: f.atomNames[0], line };
  });
  check(r.z === 8 && r.name === 'O', 'N changed to O is named O: ' + JSON.stringify(r));
  check(/^ATOM {6}1 {2}O {3}ALA A {3}1/.test(r.line) && /O {2}$/.test(r.line), 'the exported PDB line agrees with itself: ' + r.line);

  // ------------------------------------------------------------ supercell bonds and slab limits
  await open(page, 'struct/si.cell');
  await tab(page, 'build');
  await unfold(page, 'crystal');
  for (const k of ['1', '2', '3']) await page.fill('#bp-sc-' + k, '2');
  await page.click('[data-act="b-cell-super"]');
  await page.waitForTimeout(200);
  r = await page.evaluate(() => {
    const a = BM.app, d = a.state.active, f = a.curFrame(d), t = a.topoFor(d, d.frameIndex), deg = new Array(f.Z.length).fill(0);
    for (let k = 0; k < t.pairs.length; k += 2) { deg[t.pairs[k]]++; deg[t.pairs[k + 1]]++; }
    return { n: f.Z.length, bonds: t.pairs.length / 2, maxDeg: Math.max(...deg) };
  });
  check(r.n === 16 && r.bonds > 8 && r.maxDeg === 4, 'the Si supercell has bonds between its copies: ' + JSON.stringify(r));
  await open(page, 'struct/nacl_fm3m.cif');
  await tab(page, 'build');
  await unfold(page, 'crystal');
  await page.fill('#bp-layers', '2000');
  await page.click('[data-act="b-cell-slab"]');
  await page.waitForTimeout(300);
  r = await page.evaluate(() => ({ n: BM.app.curFrame(BM.app.state.active).Z.length }));
  check(r.n > 0 && r.n <= 100 * 8, 'slab layers are held to the input limit of 100: ' + r.n + ' atoms');

  // ------------------------------------------------------------ coordinates for a waiting topology
  await open(page, 'struct/water.prmtop');
  r = await page.evaluate(() => {
    const a = BM.app, d = a.state.active, Z = Array.from(d.data.frames[0].Z), docs = a.state.docs.length;
    const sym = z => BM.el.symbol(z);
    const pdb = order => order.map((i, k) => 'HETATM' + String(k + 1).padStart(5) + ' ' + sym(Z[i]).padEnd(4) + ' MOL A   1    ' +
      [i * 1.1, 0, 0].map(v => v.toFixed(3).padStart(8)).join('') + '  1.00  0.00          ' + sym(Z[i]).toUpperCase().padStart(2)).join('\n') + '\nEND\n';
    a.openText('swapped.pdb', pdb([3, 1, 2, 0]));
    const swappedOwn = a.state.docs.length === docs + 1 && d.pending;
    a.activate(d);
    a.openText('same.pdb', pdb([0, 1, 2, 3]));
    return { Z, swappedOwn, attached: a.state.docs.length === docs + 1 && !d.pending };
  });
  check(r.swappedOwn, 'a structure whose elements are in another order opens on its own: ' + JSON.stringify(r));
  check(r.attached, 'a structure with the same elements in order gives the topology its coordinates: ' + JSON.stringify(r));

  // ------------------------------------------------------------ UV-Vis without usable energies
  await open(page, 'g16_water_optfreq.log');
  r = await page.evaluate(async () => {
    const a = BM.app, d = a.state.active;
    d.data.excitedStates = [{ index: 1, energyEV: null, wavelengthNM: null, f: 0.5, R: null, label: '', s2: null, transitions: [] }];
    d.plotType = 'uv'; d.spec.uv.xmin = null; d.spec.uv.xmax = null;
    a.renderPlot();
    window.__saved = [];
    a.plotCSV();
    await new Promise(res => setTimeout(res, 150));
    return window.__saved.length ? window.__saved[0].text : '';
  });
  check(r && !/NaN|Infinity/.test(r), 'a UV-Vis plot without energies has no NaN rows: ' + r.slice(0, 120));

  check(!errors.length, 'no page errors: ' + errors.join(' | '));
  await browser.close();
  console.log('\nBlueMolecule 2.6.4 browser checks: ' + passes + ' passed, ' + failures + ' failed');
  process.exit(failures ? 1 : 0);
})().catch(e => { console.error(e); process.exit(1); });
