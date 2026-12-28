// Browser checks of the Blue link in BlueMolecule (src/blue-link.js, app.js): what it sends to BlueMolPlot and
// BlueMolDraft, and what it does with links it receives. In a browser (no desktop app to start the other app), the
// link is saved; the saved file is what the desktop app would hand over.
// Usage: node tests/browser_bluelink_test.js
const { chromium } = require('playwright');
const fs = require('fs');
const os = require('os');
const path = require('path');

const ROOT = path.resolve(__dirname, '..');
const HTML = 'file://' + path.join(ROOT, 'dist', 'BlueMolecule.html');
const FIX = path.join(ROOT, 'tests', 'fixtures');
let failures = 0, passes = 0;
const check = (cond, msg) => { if (cond) passes++; else { failures++; console.log('  FAIL:', msg); } };
const sleep = ms => new Promise(r => setTimeout(r, ms));

(async () => {
  const browser = await chromium.launch({ args: ['--enable-unsafe-swiftshader'] });
  const tmp = fs.mkdtempSync(path.join(os.tmpdir(), 'bmlink-'));
  try {
    const page = await (await browser.newContext({ viewport: { width: 1440, height: 900 } })).newPage();
    const errors = [];
    page.on('pageerror', e => errors.push(e.message));
    await page.goto(HTML);
    await page.waitForFunction(() => window.BM && window.BM.app && window.BlueLink);
    await page.evaluate(() => {
      window.__saved = [];
      window.__bmSaveHook = async (name, blob) => { window.__saved.push({ name, text: await blob.text() }); };
    });
    const lastToast = () => page.evaluate(() => document.getElementById('toast').textContent);
    const saved = async ext => { await page.waitForFunction(e => window.__saved.some(s => s.name.endsWith(e)), ext); return page.evaluate(e => window.__saved.filter(s => s.name.endsWith(e)).pop(), ext); };

    // ------------------------------------------------------------ a plot to BlueMolPlot
    await page.setInputFiles('#file-input', path.join(FIX, 'g16_water_optfreq.log'));
    await page.waitForFunction(() => BM.app.state.docs.length === 1);
    await page.selectOption('#plot-pick', 'ir');
    await sleep(100);
    check(await page.isVisible('[data-act="plot-send"]'), 'the plot has a → BlueMolPlot button');
    await page.click('[data-act="plot-send"]');
    let s = await saved('.bplotlink');
    let link = await page.evaluate(t => BlueLink.parse(t), s.text);
    const tb = link.items[0];
    check(s.name === 'IR_spectrum_of_g16_water_optfreq.log.bplotlink' && link.to === 'bluemolplot' && link.from.app === 'BlueMolecule', 'the IR spectrum goes to BlueMolPlot as a link file: ' + s.name);
    check(tb.type === 'table' && tb.columns.length === 4 && tb.columns[0].role === 'X' && /Wavenumber/i.test(tb.columns[0].name) && tb.columns[0].units === 'cm⁻¹' && tb.columns[0].values.length > 100,
      'the curve and the sticks as column pairs, with units: ' + JSON.stringify(tb.columns.map(c => [c.name, c.units, c.role, c.values.length])));
    check(tb.graph && tb.graph.series.map(x => x.type).join() === 'line,stem' && tb.graph.x.reverse === true && /cm⁻¹/.test(tb.graph.x.title), 'its graph: a line and sticks, the wavenumber axis reversed: ' + JSON.stringify(tb.graph));
    check(tb.columns[2].values.length === 3 && tb.columns[2].values.every(v => v > 1000), 'the three water modes are the sticks: ' + tb.columns[2].values);
    check(/saved.*open it in BlueMolPlot/i.test(await lastToast()), 'without the desktop app, the link is saved, to be opened in BlueMolPlot: ' + await lastToast());
    // another kind of plot: the optimisation energy
    const opt = await page.evaluate(() => BM.app.state.active && [...document.querySelectorAll('#plot-pick option')].map(o => o.value));
    const energy = opt.find(v => /^opt:(dE|energy)$/.test(v));
    await page.selectOption('#plot-pick', energy);
    await sleep(80);
    await page.click('[data-act="plot-send"]');
    await page.waitForFunction(() => window.__saved.filter(s => s.name.endsWith('.bplotlink')).length === 2);
    s = await saved('.bplotlink');
    link = await page.evaluate(t => BlueLink.parse(t), s.text);
    check(link.items[0].columns.length >= 2 && link.items[0].graph.series.length >= 1 && /Optimi[sz]ation/i.test(link.items[0].graph.x.title), 'an optimisation plot goes too: ' + JSON.stringify(link.items[0].graph.x));

    // ------------------------------------------------------------ a structure to BlueMolDraft
    const sendDraft = async () => { await page.click('#dd-export [data-dd]'); await page.click('[data-act="send-draft"]'); };
    await sendDraft();
    s = await saved('.bdraftlink');
    link = await page.evaluate(t => BlueLink.parse(t), s.text);
    const mol = link.items[0];
    check(link.to === 'bluemoldraft' && mol.type === 'molecule' && mol.smiles === 'O' && mol.format === 'mol' && /M {2}END/.test(mol.data) && mol.charge === 0 && mol.multiplicity === 1,
      'the structure goes to BlueMolDraft with its SMILES, a molfile, charge and multiplicity: ' + JSON.stringify(Object.assign({}, mol, { data: mol.data.length })));
    // a selection only
    await page.evaluate(() => { BM.app.state.active.selection = [0]; });
    await sendDraft();
    await page.waitForFunction(() => window.__saved.filter(s => s.name.endsWith('.bdraftlink')).length === 2);
    s = await saved('.bdraftlink');
    link = await page.evaluate(t => BlueLink.parse(t), s.text);
    check(/_selection/.test(link.title) && link.items[0].charge === undefined && /^\[?O/.test(link.items[0].smiles), 'with atoms selected, only those go (no charge then): ' + link.items[0].smiles);

    // ------------------------------------------------------------ links received
    const write = (name, obj) => { const p = path.join(tmp, name); fs.writeFileSync(p, typeof obj === 'string' ? obj : JSON.stringify(obj)); return p; };
    const flat = 'phenol\n  BlueMolDraft\n\n  2  1  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0\n    1.2990    0.7500    0.0000 O   0  0\n  1  2  1  0\nM  END\n';
    const n1 = await page.evaluate(() => BM.app.state.docs.length);
    await page.setInputFiles('#file-input', write('phenol.bmollink', { format: 'blue-link', version: 1, from: { app: 'BlueMolDraft', version: '0.2.0' }, to: 'bluemolecule', title: 'phenol',
      items: [{ type: 'molecule', name: 'phenol', smiles: 'Oc1ccccc1', format: 'mol', data: flat }] }));
    await page.waitForFunction(n => BM.app.state.docs.length > n, n1);
    let r = await page.evaluate(() => { const d = BM.app.state.active, f = d.data.frames[0]; let z = 0; for (let i = 0; i < f.Z.length; i++) z = Math.max(z, Math.abs(f.xyz[3 * i + 2])); return { name: d.name, n: f.Z.length, heavy: f.Z.filter(x => x > 1).length, z }; });
    check(r.name === 'phenol.mol' && r.n === 13 && r.heavy === 7 && r.z > 0.1, 'a drawing from BlueMolDraft opens in 3D, built from its SMILES (with hydrogens): ' + JSON.stringify(r));
    check(/structure from BlueMolDraft/.test(await lastToast()), 'and says where it came from: ' + await lastToast());
    const xyz3d = '3\nwater\nO 0 0 0.1173\nH 0 0.7572 -0.4692\nH 0 -0.7572 -0.4692\n';
    await page.setInputFiles('#file-input', write('w.bmollink', { format: 'blue-link', version: 1, from: { app: 'BlueMolPlot' }, items: [{ type: 'molecule', name: 'water3d', format: 'xyz', data: xyz3d, charge: -1, multiplicity: 2 }, { type: 'table', name: 't', columns: [{ name: 'a', values: [1] }] }] }));
    await page.waitForFunction(() => BM.app.state.active.name === 'water3d.xyz');
    r = await page.evaluate(() => { const d = BM.app.state.active; return { n: d.data.frames[0].Z.length, y: d.data.frames[0].xyz[4], charge: d.data.meta.charge, mult: d.data.meta.multiplicity }; });
    check(r.n === 3 && Math.abs(r.y - 0.7572) < 1e-6 && r.charge === -1 && r.mult === 2, 'a 3D structure opens as it is, with its charge and multiplicity: ' + JSON.stringify(r));
    check(/table.*left out/.test(await lastToast()), 'tables in a link are left to BlueMolPlot: ' + await lastToast());
    await page.setInputFiles('#file-input', write('new.bmollink', { format: 'blue-link', version: 9, items: [{ type: 'molecule', smiles: 'C' }] }));
    await page.waitForFunction(() => /newer app/.test(document.getElementById('toast').textContent));
    check(true, 'a link from a newer app asks for an update');
    await page.setInputFiles('#file-input', write('only.bmollink', { format: 'blue-link', version: 1, items: [{ type: 'table', name: 't', columns: [{ name: 'a', values: [1] }] }] }));
    await page.waitForFunction(() => /nothing here for BlueMolecule/.test(document.getElementById('toast').textContent));
    check(true, 'a link with only tables says so');
    check(!errors.length, 'no page errors: ' + errors.join(' | '));
  } finally {
    await browser.close();
    fs.rmSync(tmp, { recursive: true, force: true });
  }
  console.log('\nBlueMolecule Blue link browser checks: ' + passes + ' passed, ' + failures + ' failed');
  process.exit(failures ? 1 : 0);
})().catch(e => { console.error(e); process.exit(1); });
