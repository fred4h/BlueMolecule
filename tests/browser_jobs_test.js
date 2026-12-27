// Browser checks of the Jobs window (src/jobs.js) in dist/BlueMolecule.html (headless Chromium), against the real job
// server (extensions/jobs-server/bluemolecule-jobs.py) run here with stand-in programs (tests/test_jobs_agent.py
// --fixture): the stand-in ORCA writes a real ORCA output (tests/fixtures/orca5_water_optfreq.out) a piece at a time.
//   - first use: the Jobs button asks for a server; a wrong token is explained; the right one connects
//   - Export → Calculation input → Run on <server>… sends the ORCA input (threads from the dialog)
//   - the output opens while the job runs and follows it (new steps appear), ending as the whole output reads
//   - the log, the files (saved and opened from the server), an Amber job with uploaded files (in pieces) on the GPU,
//     cancel, delete (after a second click), a notice when a job ends, names shown as text
//   - the server stopped: the window says so and keeps the last list; started again: it catches up
// Usage: node tests/browser_jobs_test.js
const { chromium } = require('playwright');
const { spawn } = require('child_process');
const crypto = require('crypto');
const fs = require('fs');
const net = require('net');
const os = require('os');
const path = require('path');

const ROOT = path.resolve(__dirname, '..');
const HTML = 'file://' + path.join(ROOT, 'dist', 'BlueMolecule.html');
const FIX = path.join(ROOT, 'tests', 'fixtures');
const ORCA_OUT = path.join(FIX, 'orca5_water_optfreq.out');

let failures = 0, passes = 0;
const check = (cond, msg) => { if (cond) passes++; else { failures++; console.log('  FAIL:', msg); } };
const sleep = ms => new Promise(res => setTimeout(res, ms));

function startServer(dir) {
  const log = fs.openSync(path.join(dir, 'server.log'), 'a');
  return spawn('python3', [path.join(ROOT, 'tests', 'test_jobs_agent.py'), '--fixture', dir], {
    env: Object.assign({}, process.env, { FAKE_ORCA_OUTPUT: ORCA_OUT, FAKE_DELAY: '1', FAKE_STEPS: '8', FAKE_TELEGRAM: '1' }),
    stdio: ['ignore', 'ignore', log]
  });
}
const canConnect = port => new Promise(res => {
  const s = net.connect(port, '127.0.0.1');
  s.once('connect', () => { s.destroy(); res(true); });
  s.once('error', () => res(false));
});
async function waitReady(dir) {
  for (let i = 0; i < 300; i++) {
    const pf = path.join(dir, 'port'), tf = path.join(dir, 'token');
    if (fs.existsSync(pf) && fs.existsSync(tf)) {
      const port = +fs.readFileSync(pf, 'utf8');
      if (await canConnect(port)) return { port, token: fs.readFileSync(tf, 'utf8').trim() };
    }
    await sleep(100);
  }
  throw new Error('the job server did not start:\n' + fs.readFileSync(path.join(dir, 'server.log'), 'utf8'));
}
const stopServer = p => new Promise(res => { if (p.exitCode !== null) return res(); p.once('exit', res); p.kill('SIGTERM'); });

async function newPage(browser, w, h, errors) {
  const page = await (await browser.newContext({ viewport: { width: w, height: h } })).newPage();
  page.on('pageerror', e => errors.push('pageerror: ' + e.message));
  page.on('console', m => { if (m.type() === 'error' && !/Failed to load resource|ERR_CONNECTION_REFUSED/.test(m.text())) errors.push('console: ' + m.text()); });
  await page.goto(HTML);
  await page.waitForFunction(() => window.BM && window.BM.app);
  return page;
}
const view = (page, v) => page.waitForSelector(`#dlg[open] [data-jobs-view="${v}"]`, { timeout: 15000 });
const rowOf = (page, name) => page.evaluate(n => {
  const tr = [...document.querySelectorAll('#jobs-table tbody tr')].find(r => r.querySelector('.jname') && r.querySelector('.jname').textContent === n);
  if (!tr) return null;
  const b = tr.querySelector('button[data-id]');
  return { id: b && b.dataset.id, state: tr.querySelector('.pill').textContent, progress: tr.querySelector('.jprog').textContent, acts: [...tr.querySelectorAll('button[data-a]')].map(x => x.dataset.a), dim: tr.classList.contains('dim') };
}, name);
async function waitRow(page, name, pred, ms) {
  const t0 = Date.now();
  let r = null;
  while (Date.now() - t0 < (ms || 30000)) {
    r = await rowOf(page, name);
    if (r && pred(r)) return r;
    await sleep(150);
  }
  return r;
}
const clickAct = (page, id, a) => page.click(`#jobs-table button[data-a="${a}"][data-id="${id}"]`);
async function serverFile(port, token, id, name) {
  const r = await fetch(`http://127.0.0.1:${port}/api/jobs/${id}/files/${name}?max=${64 << 20}`, { headers: { Authorization: 'Bearer ' + token } });
  return Buffer.from(await r.arrayBuffer());
}

(async () => {
  const dir = fs.mkdtempSync(path.join(os.tmpdir(), 'bmjobs-ui-'));
  let server = startServer(dir);
  const browser = await chromium.launch({ args: ['--enable-unsafe-swiftshader'] });
  try {
    const { port, token } = await waitReady(dir);
    const URL0 = 'http://127.0.0.1:' + port;
    const errors = [];
    const page = await newPage(browser, 1440, 900, errors);
    await page.evaluate(() => {
      Object.assign(BM.jobsUI.TIMING, { list: 400, log: 400, live: 300 });
      window.__saved = [];
      window.__bmSaveHook = async (name, blob) => { window.__saved.push({ name, size: blob.size, text: blob.size < 5e6 ? await blob.text() : '' }); };
      window.__toasts = [];
      new MutationObserver(() => window.__toasts.push(document.getElementById('toast').textContent)).observe(document.getElementById('toast'), { childList: true, characterData: true, subtree: true });
    });

    // ------------------------------------------------------------ first use: a server
    check(await page.isVisible('#btn-jobs'), 'the toolbar has a Jobs button');
    await page.click('#btn-jobs');
    await view(page, 'servers');
    await page.fill('[data-s="url"]', URL0);
    await page.fill('[data-s="token"]', 'x'.repeat(40));
    await page.click('#dlg [data-dbtn="1"]');   // Test
    await page.waitForFunction(() => /token/.test(document.querySelector('[data-s="note"]').textContent));
    let r = await page.$eval('[data-s="note"]', n => ({ text: n.textContent, err: n.classList.contains('err') }));
    check(r.err && /does not accept the token/.test(r.text), 'a wrong token is explained: ' + JSON.stringify(r));
    await page.fill('[data-s="token"]', token);
    await page.click('#dlg [data-dbtn="1"]');
    await page.waitForFunction(() => /Connected to/.test(document.querySelector('[data-s="note"]').textContent));
    r = await page.$eval('[data-s="note"]', n => n.textContent);
    check(/test server/.test(r) && /ORCA ✓/.test(r) && /xtb \(semiempirical\) ✓/.test(r) && /1 GPU/.test(r), 'the test shows the server, its programs and GPU: ' + r);
    check(/Telegram messages: start and end, with commands/.test(r), 'and that it sends Telegram messages: ' + r);
    await page.click('#dlg [data-dbtn="3"]');   // Save
    await view(page, 'list');
    r = await page.evaluate(() => JSON.parse(localStorage.getItem('bluemolecule.jobs')));
    check(r.servers.length === 1 && r.servers[0].name === 'test server' && r.servers[0].url === URL0 && r.servers[0].token === token,
      'the server is saved under its own name: ' + JSON.stringify(r.servers.map(s => [s.name, s.url])));
    await page.waitForSelector('[data-j="empty"]:not(.hidden)');
    check(true, 'an empty list says how to start');
    await page.click('#dlg [data-dbtn="1"]');   // Close

    // ------------------------------------------------------------ Export → Calculation input → Run on test server…
    const n0 = await page.evaluate(() => BM.app.state.docs.length);
    await page.setInputFiles('#file-input', path.join(FIX, 'g16_water_optfreq.log'));
    await page.waitForFunction(n => BM.app.state.docs.length > n, n0);
    await page.evaluate(() => BM.app.exportCalc('orca'));
    await page.waitForSelector('#dlg[open] [data-c="preview"]');
    r = await page.$eval('#dlg [data-dbtn="3"]', b => ({ text: b.textContent, hidden: b.classList.contains('hidden') }));
    check(r.text === 'Run on test server…' && !r.hidden, 'the calculation dialog offers Run on the server: ' + JSON.stringify(r));
    await page.selectOption('[data-c="program"]', 'psi4');
    check(await page.$eval('#dlg [data-dbtn="3"]', b => b.classList.contains('hidden')), 'not for a program the server does not take as an input');
    await page.selectOption('[data-c="program"]', 'orca');
    await page.fill('[data-c="nprocs"]', '4');
    await page.fill('[data-c="title"]', 'water opt');
    await page.click('#dlg [data-dbtn="3"]');
    await view(page, 'new');
    r = await page.evaluate(() => { const v = k => document.querySelector(`[data-n="${k}"]`); return { program: v('program').value, name: v('name').value, iname: v('iname').value, threads: v('threads').value, input: v('input').value, gpu: v('gpu').checked, cmdHidden: document.querySelector('[data-n-row="commands"]').classList.contains('hidden') }; });
    check(r.program === 'orca' && r.name === 'water opt' && /\.inp$/.test(r.iname) && r.threads === '4' && /\* xyz/.test(r.input) && !r.gpu && r.cmdHidden,
      'the new job has the input of the dialog: ' + JSON.stringify(Object.assign({}, r, { input: r.input.slice(0, 40) })));
    const outName = r.iname.replace(/\.inp$/, '.out');
    await page.click('#dlg [data-dbtn="1"]');   // Send
    await view(page, 'list');
    let row = await waitRow(page, 'water opt', x => x.state === 'running' && x.acts.indexOf('open') >= 0, 20000);
    check(row && row.state === 'running', 'the ORCA job runs on the server: ' + JSON.stringify(row));
    const badge = await page.$eval('#jobs-badge', b => ({ text: b.textContent, hidden: b.classList.contains('hidden') }));
    check(badge.text === '1' && !badge.hidden, 'the Jobs button counts the job: ' + JSON.stringify(badge));

    // ------------------------------------------------------------ the output followed live
    await clickAct(page, row.id, 'open');
    await page.waitForFunction(() => BM.app.jobs().watching().some(w => w.open), null, { timeout: 15000 });
    await page.evaluate(name => {
      window.__frames = [];
      const t = setInterval(() => {
        const d = BM.app.state.docs.find(x => x.name === name);
        if (d) window.__frames.push(d.data.frames.length);
        if (!BM.app.jobs().watching().length) clearInterval(t);
      }, 100);
    }, outName);
    await page.waitForFunction(() => !BM.app.jobs().watching().length, null, { timeout: 40000 });
    const fx = fs.readFileSync(ORCA_OUT, 'utf8');
    r = await page.evaluate(([name, text]) => {
      const d = BM.app.state.docs.find(x => x.name === name), ref = BM.parseFile('ref.out', text);
      return { frames: d.data.frames.length, ref: ref.frames.length, vib: d.data.vibrations ? d.data.vibrations.freqs.length : 0, refVib: ref.vibrations ? ref.vibrations.freqs.length : -1,
        seen: [...new Set(window.__frames)], active: BM.app.state.active === d, last: d.frameIndex === d.data.frames.length - 1 || !!d.data.vibrations };
    }, [outName, fx]);
    check(r.frames === r.ref && r.vib === r.refVib && r.vib > 0, 'at the end the document is the whole output (steps and frequencies): ' + JSON.stringify(r));
    check(r.seen.length >= 2 && r.seen[0] < r.ref, 'it opened before the job ended and grew step by step: ' + JSON.stringify(r.seen));
    check(r.active, 'the followed output is the active document');
    r = await page.evaluate(() => window.__toasts.slice(-3).join(' | '));
    check(/finished on test server/.test(r), 'its end is announced: ' + r);

    // ------------------------------------------------------------ log and files
    await page.click('#btn-jobs');
    await view(page, 'list');
    row = await waitRow(page, 'water opt', x => x.state === 'done');
    check(row && /normal termination/.test(row.progress), 'the list shows how the job ended: ' + JSON.stringify(row));
    await clickAct(page, row.id, 'log');
    await view(page, 'log');
    await page.waitForFunction(() => /ORCA TERMINATED NORMALLY/.test(document.querySelector('[data-l="text"]').value));
    await page.selectOption('[data-l="file"]', 'job.log');
    await page.waitForFunction(() => /== \d{4}-\d\d-\d\d/.test(document.querySelector('[data-l="text"]').value));
    check(true, 'the log shows the output and job.log');
    await page.click('#dlg [data-dbtn="0"]');   // Back
    await view(page, 'list');
    await clickAct(page, row.id, 'files');
    await view(page, 'files');
    r = await page.$$eval('#dlg tbody tr .jname', t => t.map(x => x.textContent));
    check(r.indexOf(outName) >= 0 && r.indexOf('job.log') >= 0 && r.indexOf('run.sh') >= 0, 'the files of the job: ' + r.join(', '));
    const k = r.indexOf(outName);
    await page.click(`#dlg button[data-f="save"][data-k="${k}"]`);
    await page.waitForFunction(n => window.__saved.some(s => s.name === n), outName);
    r = await page.evaluate(n => window.__saved.find(s => s.name === n), outName);
    check(r.text === fx, 'Save downloads the file from the server: ' + r.size + ' bytes');
    const docs = await page.evaluate(() => BM.app.state.docs.length);
    await page.click(`#dlg button[data-f="open"][data-k="${k}"]`);
    await page.waitForFunction(n => BM.app.state.docs.length > n, docs);
    r = await page.evaluate(([text]) => ({ frames: BM.app.state.active.data.frames.length, ref: BM.parseFile('ref.out', text).frames.length }), [fx]);
    check(r.frames === r.ref, 'Open reads a file from the server: ' + JSON.stringify(r));

    // ------------------------------------------------------------ Amber with uploaded files, on the GPU
    const big = path.join(dir, 'sys.prmtop'), mdin = path.join(dir, 'md.in'), rst = path.join(dir, 'sys.rst7');
    fs.writeFileSync(big, crypto.randomBytes(20 * 1024 * 1024 + 123));
    fs.writeFileSync(mdin, ' &cntrl nstlim=1000 /\n');
    fs.writeFileSync(rst, 'rst7\n');
    await page.click('#btn-jobs');
    await view(page, 'list');
    await page.click('#dlg [data-dbtn="2"]');   // New job…
    await view(page, 'new');
    await page.selectOption('[data-n="program"]', 'amber');
    await page.fill('[data-n="name"]', 'md run');
    await page.fill('[data-n="commands"]', 'pmemd.cuda -O -i md.in -o md.out -p sys.prmtop -c sys.rst7');
    await page.setInputFiles('[data-n="files-input"]', [mdin, big, rst]);
    r = await page.$$eval('[data-n="notify"] option', o => o.map(x => x.value + '=' + x.textContent));
    check(r.join('|') === '=As set on the server: start and end|off=No messages|quiet=Failures only|normal=Start and end|verbose=With progress|debug=Everything',
      'a server with Telegram offers a level for the job: ' + r.join(' | '));
    await page.selectOption('[data-n="notify"]', 'verbose');
    r = await page.evaluate(() => ({ gpu: document.querySelector('[data-n="gpu"]').checked, sum: document.querySelector('[data-n="sum"]').textContent, inputHidden: document.querySelector('[data-n-row="input"]').classList.contains('hidden') }));
    check(r.gpu && /^3 files, 20(\.0)? MB$/.test(r.sum) && r.inputHidden, 'Amber: commands, three files, the GPU ticked for pmemd.cuda: ' + JSON.stringify(r));
    await page.click('#dlg [data-dbtn="1"]');
    await view(page, 'list');
    row = await waitRow(page, 'md run', x => x.state === 'done', 40000);
    check(row && /100 %/.test(row.progress) && /85\.12 ns\/day/.test(row.progress), 'the Amber job ran with its progress: ' + JSON.stringify(row));
    const jr = await fetch(`http://127.0.0.1:${port}/api/jobs/${row.id}`, { headers: { Authorization: 'Bearer ' + token } }).then(x => x.json());
    check(jr.notify === 'verbose', 'the job keeps its Telegram level: ' + jr.notify);
    const up = await serverFile(port, token, row.id, 'sys.prmtop');
    check(up.equals(fs.readFileSync(big)), 'the 20 MB file arrived whole (sent in pieces): ' + up.length);
    const mdout = (await serverFile(port, token, row.id, 'md.out')).toString();
    check(/CUDA_VISIBLE_DEVICES=0/.test(mdout), 'it ran on GPU 0');

    // ------------------------------------------------------------ cancel, delete
    await page.click('#dlg [data-dbtn="2"]');
    await view(page, 'new');
    await page.selectOption('[data-n="program"]', 'amber');
    await page.fill('[data-n="name"]', 'to cancel');
    await page.fill('[data-n="commands"]', 'pmemd.cuda -O -i md.in -o md.out');
    await page.setInputFiles('[data-n="files-input"]', [mdin]);
    await page.click('#dlg [data-dbtn="1"]');
    await view(page, 'list');
    row = await waitRow(page, 'to cancel', x => x.state === 'running');
    await clickAct(page, row.id, 'cancel');
    row = await waitRow(page, 'to cancel', x => x.state === 'cancelled', 40000);
    check(row && row.state === 'cancelled', 'a running job is cancelled: ' + JSON.stringify(row));
    await clickAct(page, row.id, 'delete');
    r = await page.$eval(`#jobs-table button[data-a="delete"][data-id="${row.id}"]`, b => b.textContent);
    check(r === 'Sure?', 'Delete asks for a second click: ' + r);
    await clickAct(page, row.id, 'delete');
    await page.waitForFunction(id => !document.querySelector(`#jobs-table button[data-id="${id}"]`), row.id);
    check(true, 'the job is deleted');

    // ------------------------------------------------------------ names are text; a job that ends is announced
    const evil = '<img src=x onerror="window.__xss=1">';
    const xyz = path.join(dir, 'mol.xyz');
    fs.writeFileSync(xyz, '1\n\nH 0 0 0\n');
    await page.click('#dlg [data-dbtn="2"]');
    await view(page, 'new');
    await page.selectOption('[data-n="program"]', 'xtb');
    await page.fill('[data-n="name"]', evil);
    await page.fill('[data-n="commands"]', 'xtb mol.xyz --opt');
    await page.setInputFiles('[data-n="files-input"]', [xyz]);
    await page.click('#dlg [data-dbtn="1"]');
    await view(page, 'list');
    row = await waitRow(page, evil, x => x.state === 'done');
    r = await page.evaluate(() => ({ img: !!document.querySelector('#jobs-table img'), xss: window.__xss || 0 }));
    check(row && !r.img && !r.xss, 'a job name with markup is shown as text: ' + JSON.stringify(r));
    await page.waitForFunction(() => window.__toasts.some(t => /finished on test server/.test(t) && /<img/.test(t)));
    check(true, 'a job ending while the list is open is announced too');

    // ------------------------------------------------------------ the server stopped, then back
    await stopServer(server);
    await page.waitForFunction(() => document.querySelector('[data-j="status"]').classList.contains('err'), null, { timeout: 15000 });
    r = await page.evaluate(() => ({ status: document.querySelector('[data-j="status"]').textContent, rows: document.querySelectorAll('#jobs-table tbody tr').length, dim: document.querySelectorAll('#jobs-table tbody tr.dim').length }));
    check(/cannot be reached/.test(r.status) && /jobs there go on/.test(r.status) && r.rows >= 3 && r.dim === r.rows, 'a stopped server is explained and the last list stays (dimmed): ' + JSON.stringify(r));
    server = startServer(dir);
    await waitReady(dir);
    await page.waitForFunction(() => !document.querySelector('[data-j="status"]').classList.contains('err'), null, { timeout: 15000 });
    r = await page.evaluate(() => document.querySelectorAll('#jobs-table tbody tr.dim').length);
    check(r === 0, 'when it is back, the list is live again');

    // ------------------------------------------------------------ removing the server
    await page.click('#dlg [data-dbtn="0"]');   // Servers…
    await view(page, 'servers');
    await page.click('#dlg [data-dbtn="0"]');   // Remove
    r = await page.$eval('#dlg [data-dbtn="0"]', b => b.textContent);
    check(r === 'Remove test server?', 'Remove asks first: ' + r);
    await page.click('#dlg [data-dbtn="0"]');
    await page.waitForFunction(() => !document.getElementById('dlg').open);
    r = await page.evaluate(() => ({ servers: JSON.parse(localStorage.getItem('bluemolecule.jobs')).servers.length, has: BM.app.jobs().hasServer() }));
    check(r.servers === 0 && !r.has, 'the server is removed from the settings: ' + JSON.stringify(r));

    check(!errors.length, 'no page errors: ' + errors.join(' | '));
  } finally {
    await browser.close();
    await stopServer(server);
    fs.rmSync(dir, { recursive: true, force: true });
  }
  console.log('\nBlueMolecule Jobs window browser checks: ' + passes + ' passed, ' + failures + ' failed');
  process.exit(failures ? 1 : 0);
})().catch(e => { console.error(e); process.exit(1); });
