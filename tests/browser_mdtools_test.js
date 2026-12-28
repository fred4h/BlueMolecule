// Browser checks of the QM/MM input and metal-site (MCPB.py) dialogs (src/md-tools-ui.js) in dist/BlueMolecule.html:
// a synthetic Amber system (tests/qmmm_synth.js) opened as prmtop + rst7, the Gaussian, ORCA and sander inputs, the
// .zip saved, and jobs sent to the real job server run with stand-in programs (tests/test_jobs_agent.py --fixture):
// ORCA QM/MM (orca_mm first), sander with ORCA, and the MCPB.py chain to tleap's topology.
// Usage: node tests/browser_mdtools_test.js
const { chromium } = require('playwright');
const { spawn, spawnSync } = require('child_process');
const fs = require('fs');
const net = require('net');
const os = require('os');
const path = require('path');

const ROOT = path.resolve(__dirname, '..');
const HTML = 'file://' + path.join(ROOT, 'dist', 'BlueMolecule.html');
for (const f of ['elements.js', 'qmmm-build.js']) require(path.join(ROOT, 'src', f));
const { makeSystem } = require('./qmmm_synth.js');
let failures = 0, passes = 0;
const check = (cond, msg) => { if (cond) passes++; else { failures++; console.log('  FAIL:', msg); } };
const sleep = ms => new Promise(r => setTimeout(r, ms));
const canConnect = port => new Promise(res => { const s = net.connect(port, '127.0.0.1'); s.once('connect', () => { s.destroy(); res(true); }); s.once('error', () => res(false)); });

async function startServer(dir) {
  const log = fs.openSync(path.join(dir, 'server.log'), 'a');
  const p = spawn('python3', [path.join(ROOT, 'tests', 'test_jobs_agent.py'), '--fixture', dir], { env: Object.assign({}, process.env, { FAKE_DELAY: '0.05' }), stdio: ['ignore', 'ignore', log] });
  for (let i = 0; i < 300; i++) {
    const pf = path.join(dir, 'port'), tf = path.join(dir, 'token');
    if (fs.existsSync(pf) && fs.existsSync(tf)) { const port = +fs.readFileSync(pf, 'utf8'); if (await canConnect(port)) return { p, port, token: fs.readFileSync(tf, 'utf8').trim() }; }
    await sleep(100);
  }
  throw new Error('the job server did not start: ' + fs.readFileSync(path.join(dir, 'server.log'), 'utf8'));
}
function unzip(bytes, dir, name) {
  const zp = path.join(dir, name);
  fs.writeFileSync(zp, Buffer.from(bytes));
  const r = spawnSync('python3', ['-c', 'import zipfile,sys,json; z=zipfile.ZipFile(sys.argv[1]); print(json.dumps({"bad": z.testzip(), "files": {n: z.read(n).decode() for n in z.namelist()}}))', zp], { encoding: 'utf8' });
  return r.status === 0 ? JSON.parse(r.stdout) : { bad: 'python3: ' + r.stderr, files: {} };
}
/** A PDB of a protein-like model with three metal sites (Zn by Cys/His/water, Fe in a heme, Pt in a complex). */
function metalPdb() {
  const L = [];
  let k = 0;
  const at = (rn, ch, id, nm, el, x, y, z) => { k++; const n4 = nm.length < 4 && el.length === 1 ? (' ' + nm).padEnd(4) : nm.padEnd(4);
    L.push(('ATOM  ' + String(k).padStart(5) + ' ' + n4 + ' ' + rn.padStart(3) + ' ' + ch + String(id).padStart(4) + '    ' + [x, y, z].map(v => v.toFixed(3).padStart(8)).join('') + '  1.00  0.00          ' + el.toUpperCase().padStart(2))); };
  const cys = (id, n0, sg, hg) => { const c = (nm, el, x, y, z) => at('CYS', 'A', id, nm, el, x, y, z);
    c('N', 'N', n0, 10, 0); c('H', 'H', n0, 11, 0); c('CA', 'C', n0 + 1.5, 10, 0); c('HA', 'H', n0 + 1.5, 11, 0); c('CB', 'C', n0 + 1.5, 8.5, 0); c('HB2', 'H', n0 + 2.5, 8.5, 0); c('HB3', 'H', n0 + 0.5, 8.5, 0);
    c('SG', 'S', ...sg); if (hg) c('HG', 'H', sg[0] + 0.7, sg[1] + 0.8, sg[2]); c('C', 'C', n0 + 3, 10, 0); c('O', 'O', n0 + 3, 11.2, 0); };
  cys(1, 10, [2.3, 0, 0], true);
  for (const a of [['N', 'N', 14.33, 10, 0], ['H', 'H', 14.33, 11, 0], ['CA', 'C', 15.8, 10, 0], ['HA', 'H', 15.8, 11, 0], ['CB', 'C', 15.8, 8.5, 0], ['HB2', 'H', 16.8, 8.5, 0], ['HB3', 'H', 14.8, 8.5, 0],
    ['CG', 'C', -1.1, 2.8, 0], ['ND1', 'N', 0, 2.05, 0], ['HD1', 'H', 0, 2.05, 1.0], ['CE1', 'C', 1.1, 2.8, 0], ['HE1', 'H', 2.1, 2.5, 0], ['NE2', 'N', 0.7, 4.1, 0], ['HE2', 'H', 1.3, 4.9, 0],
    ['CD2', 'C', -0.6, 4.1, 0], ['HD2', 'H', -1.3, 4.9, 0], ['C', 'C', 17.3, 10, 0], ['O', 'O', 17.3, 11.2, 0]]) at('HIS', 'A', 2, ...a);
  cys(3, 18.63, [30, 0, 0], true); cys(4, 22.93, [32.04, 0, 0], false);
  L.push('TER');
  at('ZN', 'A', 5, 'ZN', 'Zn', 0, 0, 0);
  for (const a of [['O', 'O', 0, 0, 2.1], ['H1', 'H', 0.76, 0, 2.69], ['H2', 'H', -0.76, 0, 2.69]]) at('HOH', 'A', 6, ...a);
  for (const a of [['FE', 'Fe', 50, 0, 0], ['NA', 'N', 52, 0, 0], ['NB', 'N', 50, 2, 0], ['NC', 'N', 48, 0, 0], ['ND', 'N', 50, -2, 0], ['C1A', 'C', 53, 1, 0], ['HHA', 'H', 54, 1.5, 0]]) at('HEM', 'B', 7, ...a);
  for (const a of [['S', 'S', 70, 0, 0], ['O1', 'O', 71.5, 0, 0], ['O2', 'O', 68.5, 0, 0], ['O3', 'O', 70, 1.5, 0], ['O4', 'O', 70, -1.5, 0]]) at('SO4', 'B', 8, ...a);
  for (const a of [['PT', 'Pt', 90, 0, 0], ['N1', 'N', 92.05, 0, 0], ['H11', 'H', 92.5, 0.9, 0], ['N2', 'N', 90, 2.05, 0], ['H21', 'H', 90.9, 2.5, 0], ['CL1', 'Cl', 87.7, 0, 0], ['CL2', 'Cl', 90, -2.3, 0]]) at('CPT', 'C', 9, ...a);
  L.push('END');
  return L.join('\n') + '\n';
}

(async () => {
  const tmp = fs.mkdtempSync(path.join(os.tmpdir(), 'bmmdtools-'));
  const srvDir = path.join(tmp, 'server');
  fs.mkdirSync(srvDir);
  const srv = await startServer(srvDir);
  const S = makeSystem();
  fs.writeFileSync(path.join(tmp, 'synth.prmtop'), S.prmtop);
  fs.writeFileSync(path.join(tmp, 'synth.rst7'), BM.qmmm.rst7(S.xyz, [60, 61, 62, 90, 90, 90], 'synthetic'));
  fs.writeFileSync(path.join(tmp, 'site.pdb'), metalPdb());
  const browser = await chromium.launch({ args: ['--enable-unsafe-swiftshader'] });
  const api = async (p, opts) => { const r = await fetch(`http://127.0.0.1:${srv.port}/api${p}`, Object.assign({ headers: { Authorization: 'Bearer ' + srv.token } }, opts || {})); return r.headers.get('content-type') === 'application/json' ? r.json() : r.text(); };
  const waitJob = async (pred, timeout) => {
    for (let i = 0; i < (timeout || 400); i++) { const L = await api('/jobs'); const j = (L.jobs || L).find(pred); if (j && ['done', 'failed'].includes(j.state)) return api('/jobs/' + j.id); await sleep(100); }
    return null;
  };
  try {
    const ctx = await browser.newContext({ viewport: { width: 1440, height: 1000 } });
    await ctx.addInitScript(([url, token]) => {
      if (!localStorage.getItem('bluemolecule.jobs')) localStorage.setItem('bluemolecule.jobs', JSON.stringify({ servers: [{ id: 's1', name: 'test server', url, token }], current: 's1' }));
    }, [`http://127.0.0.1:${srv.port}`, srv.token]);
    const page = await ctx.newPage();
    const errors = [];
    page.on('pageerror', e => errors.push(e.message));
    await page.goto(HTML);
    await page.waitForFunction(() => window.BM && window.BM.app && BM.qmmm && BM.metalSite && BM.mdToolsUI);
    await page.evaluate(() => {
      window.__saved = [];
      window.__bmSaveHook = async (name, blob) => { window.__saved.push({ name, bytes: Array.from(new Uint8Array(await blob.arrayBuffer())) }); };
    });
    const menu = async act => { await page.click('#dd-export [data-dd]'); await page.click(`[data-act="${act}"]`); await page.waitForSelector('#dlg[open]'); };
    let savedN = 0;   // saves seen so far: each check waits for a new one
    const lastSaved = async ext => { await page.waitForFunction(([e, n]) => window.__saved.filter(s => s.name.endsWith(e)).length > n, [ext, savedN]); savedN++; return page.evaluate(e => window.__saved.filter(s => s.name.endsWith(e)).pop(), ext); };
    const q = k => `[data-q="${k}"]`;
    const settle = () => sleep(450);

    // ------------------------------------------------------------ prmtop + rst7, then the QM/MM dialog
    await page.setInputFiles('#file-input', [path.join(tmp, 'synth.prmtop'), path.join(tmp, 'synth.rst7')]);
    await page.waitForFunction(() => BM.app.state.active && !BM.app.state.active.pending && BM.app.state.active.data.frames[0].xyz.some(v => v !== 0));
    check(await page.evaluate(() => typeof BM.app.state.active.data.prmtopText === 'string'), 'the document keeps its prmtop');
    await menu('qmmm-input');
    check(/synth\.prmtop \(\d+ atoms, 7 residues, periodic box\)/.test(await page.textContent(q('topo'))), 'the dialog uses the open topology: ' + await page.textContent(q('topo')));
    await page.fill(q('sel'), 'resid 2 3 4');
    await page.selectOption(q('expand'), 'sidechains');
    await page.selectOption(q('program'), 'gaussian');
    await page.fill(q('active'), '6');
    await settle();
    let rn = await page.textContent(q('regnote'));
    check(/^16 QM atoms, 2 link atoms, \d+ active/.test(rn), 'the QM region: ' + rn);
    check(await page.inputValue(q('charge')) === '1' && await page.inputValue(q('mult')) === '1', 'charge and multiplicity suggested');
    let pv = await page.inputValue(q('preview'));
    check(/^#p ONIOM\(B3LYP\/6-31G\(d\):AMBER=SoftOnly\)=EmbedCharge Opt Geom=Connectivity NoSymm$/m.test(pv) && /H-HLK \d+$/m.test(pv), 'the Gaussian input in the preview');
    check(/Check:/.test(await page.textContent(q('note'))) && /1-4 interactions/.test(await page.textContent(q('note'))), 'warnings shown: ' + (await page.textContent(q('note'))).slice(0, 160));
    await page.click(q('regnote') + ' a');
    check(await page.evaluate(() => BM.app.state.active.selection.length) === 16, 'the QM atoms can be selected in the view');
    await page.click('#dlg [data-dbtn="1"]');   // Save .zip
    let z = await lastSaved('_qmmm.zip');
    let u = unzip(z.bytes, tmp, 'g.zip');
    check(u.bad === null && Object.keys(u.files).join(' ') === 'synth_qmmm.gjf README.txt', 'the Gaussian .zip: ' + Object.keys(u.files).join(' ') + ' ' + u.bad);
    check(/QM region: 16 atoms, charge 1, multiplicity 1/.test(u.files['README.txt'] || ''), 'with its README');

    // ORCA molecular dynamics
    await menu('qmmm-input');
    check(await page.inputValue(q('sel')) === 'selected' && await page.inputValue(q('expand')) === 'sidechains', 'the dialog remembers: selection and how to take residues');
    await page.selectOption(q('program'), 'orca');
    await page.selectOption(q('task'), 'md');
    await page.fill(q('steps'), '500');
    await settle();
    pv = await page.inputValue(q('preview'));
    check(/^! QMMM B3LYP D3BJ def2-SVP def2\/J RIJCOSX MD$/m.test(pv) && /Run 500/.test(pv) && /^\*pdbfile 1 1 synth_qmmm\.pdb$/m.test(pv), 'the ORCA MD input: ' + pv.split('\n').slice(3, 5).join(' | '));
    check(!(await page.isVisible(q('keep'))) && await page.isVisible(q('temp')), 'only the fields of ORCA MD are shown');
    await page.click('#dlg [data-dbtn="1"]');
    z = await lastSaved('_qmmm.zip');
    u = unzip(z.bytes, tmp, 'o.zip');
    check(Object.keys(u.files).sort().join(' ') === 'README.txt synth_qmmm.inp synth_qmmm.pdb synth_qmmm.prmtop' && u.files['synth_qmmm.prmtop'] === S.prmtop, 'the ORCA .zip, with the prmtop: ' + Object.keys(u.files).join(' '));
    // run it on the server: orca_mm first, then ORCA
    await menu('qmmm-input');
    await page.selectOption(q('task'), 'opt');
    await settle();
    check(await page.isVisible('#dlg [data-dbtn="2"]') && /Run on test server/.test(await page.textContent('#dlg [data-dbtn="2"]')), 'a Run on button');
    await page.click('#dlg [data-dbtn="2"]');
    await page.waitForSelector('[data-jobs-view="new"]');
    check(await page.inputValue('[data-n="iname"]') === 'synth_qmmm.inp' && /First: orca_mm -convff -AMBER synth_qmmm\.prmtop/.test(await page.textContent('[data-n="extra"]')), 'the new-job form: the input and the orca_mm step');
    check(/3 files/.test(await page.textContent('[data-n="sum"]')), 'with the PDB, the prmtop and the README: ' + await page.textContent('[data-n="sum"]'));
    await page.click('#dlg [data-dbtn="1"]');   // Send
    let job = await waitJob(j => j.program === 'orca' && j.input === 'synth_qmmm.inp');
    check(job && job.state === 'done' && job.files.some(f => f.name === 'synth_qmmm.ORCAFF.prms'), 'the ORCA QM/MM job ran on the server after orca_mm: ' + (job && job.state + ' ' + job.message));

    // sander with ORCA
    await page.evaluate(() => document.getElementById('dlg').close());
    await menu('qmmm-input');
    await page.selectOption(q('program'), 'sander');
    await page.selectOption(q('theory'), 'ORCA');
    await settle();
    pv = await page.inputValue(q('preview'));
    check(/qm_theory='EXTERN'/.test(pv) && /&orc/.test(pv) && /qmmask='@/.test(pv), 'the sander input with ORCA');
    await page.click('#dlg [data-dbtn="2"]');
    await page.waitForSelector('[data-jobs-view="new"]');
    const cmds = await page.inputValue('[data-n="commands"]');
    check(/^sander -O -i synth_qmmm\.mdin -p synth_qmmm\.prmtop -c synth_qmmm\.rst7/.test(cmds) && /With the setup of ORCA/.test(await page.textContent('[data-n="extra"]')), 'the Amber job: sander, with ORCA\'s setup');
    await page.click('#dlg [data-dbtn="1"]');
    job = await waitJob(j => j.program === 'amber' && (j.uses || []).includes('orca'));
    check(job && job.state === 'done', 'the sander + ORCA job ran: ' + (job && job.state + ' ' + job.message));
    // a document without a topology
    await page.evaluate(() => document.getElementById('dlg').close());

    // ------------------------------------------------------------ metal sites
    await page.setInputFiles('#file-input', path.join(tmp, 'site.pdb'));
    await page.waitForFunction(() => BM.app.state.docs.length === 2 && BM.app.state.active.name === 'site.pdb');
    await menu('qmmm-input');
    await settle();
    check(/needed/.test(await page.textContent(q('topo'))) && /need the Amber topology/.test(await page.textContent(q('note'))), 'a PDB alone: the QM/MM dialog asks for the prmtop');
    await page.evaluate(() => document.getElementById('dlg').close());
    await menu('metal-site');
    await settle();
    const sites = await page.$$eval('[data-m="sites"] .md-row', rows => rows.map(r => r.textContent.replace(/\s+/g, ' ').trim()));
    check(sites.length === 3 && /Zn \(ZN 5 A\).*HIS 2 A ND1 2\.05 Å, HOH 6 A O 2\.10 Å, CYS 1 A SG 2\.30 Å/.test(sites[0]), 'the metal sites: ' + sites[0]);
    const changes = await page.$$eval('[data-m="changes"] label', rows => rows.map(r => r.textContent.trim()));
    check(changes.some(c => /HIS 2 A → HIE: binds Zn through ND1; HD1 on that N is removed/.test(c)) && changes.some(c => /CYS 1 A → CYM/.test(c)), 'the residue changes: ' + changes.join(' | '));
    const ligs = await page.$$eval('[data-m="ligs"] .md-row b', b => b.map(x => x.textContent));
    check(ligs.join(' ') === 'HEM SO4 CPT', 'the residues that need parameters: ' + ligs.join(' '));
    check(await page.isChecked('[data-m="stop"]'), 'Pt: stop after step 1 is ticked');
    // the Zn site alone, the others left out, to the end on the server
    for (const el of ['Fe', 'Pt']) {
      const box = await page.$(`xpath=//div[@data-m="sites"]//div[contains(@class,"md-row")][.//b[text()="${el}"]]//input[@type="checkbox"]`);
      await box.uncheck();
    }
    await settle();
    check(!(await page.isChecked('[data-m="stop"]')), 'without Pt, the whole chain runs');
    for (const r of ['HEM', 'SO4', 'CPT']) await page.selectOption(`[data-lm="${r}"]`, 'drop');
    await page.fill('[data-m="name"]', 'zinc');
    await settle();
    pv = await page.inputValue('[data-m="preview"]');
    check(/^ion_mol2files ZN\.mol2$/m.test(pv) && /^tleap -s -f zinc_tleap\.in$/m.test(pv) && /^bm-leap-bonds zinc_tleap\.in zinc_ss_bonds\.txt$/m.test(pv), 'the MCPB.py input and commands: ' + pv.split('\n').slice(0, 3).join(' | '));
    await page.click('#dlg [data-dbtn="1"]');
    savedN = 0;
    z = await lastSaved('_mcpb.zip');
    u = unzip(z.bytes, tmp, 'm.zip');
    check(['zinc.pdb', 'ZN.pdb', 'zinc.in', 'zinc_ss_bonds.txt', 'run_mcpb.sh', 'README_mcpb.txt'].every(n => u.files[n]) && !u.files['HEM.pdb'], 'the MCPB.py .zip: ' + Object.keys(u.files).join(' '));
    await menu('metal-site');
    await settle();
    for (const el of ['Fe', 'Pt']) await (await page.$(`xpath=//div[@data-m="sites"]//div[contains(@class,"md-row")][.//b[text()="${el}"]]//input[@type="checkbox"]`)).uncheck();
    for (const r of ['HEM', 'SO4', 'CPT']) await page.selectOption(`[data-lm="${r}"]`, 'drop');
    await page.fill('[data-m="name"]', 'zinc');
    await page.fill('[data-m="nprocs"]', '4');
    await settle();
    await page.click('#dlg [data-dbtn="2"]');
    await page.waitForSelector('[data-jobs-view="new"]');
    check(/^metalpdb2mol2\.py -i ZN\.pdb -o ZN\.mol2 -c 2$/m.test(await page.inputValue('[data-n="commands"]')) && /With the setup of Gaussian/.test(await page.textContent('[data-n="extra"]')), 'the MCPB.py job: commands and Gaussian');
    await page.click('#dlg [data-dbtn="1"]');
    job = await waitJob(j => j.program === 'amber' && /MCPB/.test(j.name), 600);
    check(job && job.state === 'done' && job.files.some(f => f.name === 'zinc_dry.prmtop'), 'the MCPB.py chain ran to tleap\'s topology: ' + (job && job.state + ' ' + job.message));
    const tl = job ? await api(`/jobs/${job.id}/files/zinc_tleap.in`) : '';
    check(/mol = loadpdb zinc_mcpbpy\.pdb\nbond mol\.\d+\.SG mol\.\d+\.SG\n/.test(tl), 'the disulfide bond went into the tleap input');
    const glog = job ? await api(`/jobs/${job.id}/files/zinc_small_opt.log`) : '';
    check(/%NProcShared=4/.test(glog) && /%Mem=16GB/.test(glog), 'Gaussian ran with the threads and memory of the dialog');
    check(!errors.length, 'no page errors: ' + errors.join(' | '));
  } finally {
    await browser.close();
    srv.p.kill('SIGTERM');
    spawnSync('pkill', ['-f', srvDir]);
    fs.rmSync(tmp, { recursive: true, force: true });
  }
  console.log(`md tools (browser): ${passes} passed, ${failures} failed`);
  process.exit(failures ? 1 : 0);
})().catch(e => { console.error(e); process.exit(1); });
