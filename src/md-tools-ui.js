/* BlueMolecule — the QM/MM input and metal-site (MCPB.py) dialogs. The work is done by src/qmmm-build.js and
 * src/metal-site.js; this file asks the questions, shows what will be written, saves a .zip or sends a job.
 *
 *   BM.mdToolsUI.create(api) -> { qmmm(), metalSite() }
 *   api: {state, esc, toast, status, dialog, saveFile, jobs (() -> the Jobs window), curFrame, repCtx, REPS, select(d, list), version}
 *
 * Original code (docs/qmmm-inputs.md, docs/metal-sites.md). Loaded after jobs.js, before app.js.
 */
(function (BM) {
  'use strict';
  const QKEY = 'bluemolecule.qmmm', MKEY = 'bluemolecule.mcpb';
  const PREVIEW_LINES = 400;
  const $ = (s, r) => (r || document).querySelector(s);
  const load = (k, def) => { try { return Object.assign({}, def, JSON.parse(localStorage.getItem(k) || '{}')); } catch (e) { return Object.assign({}, def); } };
  const save = (k, v) => { try { localStorage.setItem(k, JSON.stringify(v)); } catch (e) { /* private mode */ } };
  const num = (v, def) => { const x = parseFloat(v); return Number.isFinite(x) ? x : def; };
  const int = (v, def) => { const x = parseInt(v, 10); return Number.isFinite(x) ? x : def; };
  const fileBase = s => String(s || '').trim().replace(/[^A-Za-z0-9._+-]+/g, '_').replace(/^[._-]+|[._-]+$/g, '').slice(0, 60);
  const previewOf = text => { const L = text.split('\n'); return L.length > PREVIEW_LINES ? L.slice(0, PREVIEW_LINES).join('\n') + `\n… (${L.length - PREVIEW_LINES} more lines in the file)` : text; };

  const PROGRAMS = [
    { id: 'gaussian', label: 'Gaussian ONIOM (QM:Amber)', tasks: [['opt', 'Optimisation'], ['ts', 'Transition state'], ['freq', 'Frequencies'], ['sp', 'Single point']],
      method: 'B3LYP/6-31G(d)', methodLabel: 'QM method/basis', hint: 'e.g. B3LYP/6-31G(d), or B3LYP/GenECP with a basis section below' },
    { id: 'orca', label: 'ORCA QM/MM', tasks: [['opt', 'Optimisation'], ['md', 'Molecular dynamics'], ['freq', 'Frequencies'], ['sp', 'Single point']],
      method: 'B3LYP D3BJ def2-SVP def2/J RIJCOSX', methodLabel: 'QM keywords', hint: 'ORCA keywords for the QM region (def2 basis sets carry ECPs for heavy metals)' },
    { id: 'sander', label: 'sander QM/MM (Amber)', tasks: [['md', 'Molecular dynamics'], ['min', 'Minimisation']],
      method: 'B3LYP D3BJ def2-SVP def2/J RIJCOSX', methodLabel: 'QM keywords', hint: 'for ORCA: its keywords; for Gaussian: method/basis' }
  ];
  const THEORIES = [['DFTB3', 'DFTB3 (built in)'], ['PM6', 'PM6 (built in)'], ['ORCA', 'ORCA (external)'], ['GAUSSIAN', 'Gaussian (external)']];

  function create(api) {
    const { esc, toast, dialog, saveFile } = api;
    const jobs = () => (typeof api.jobs === 'function' ? api.jobs() : api.jobs);
    const doc = () => api.state.active;

    // ============================================================== QM/MM
    /** The topology of a document: its prmtop (kept when it was opened) or one chosen in the dialog. */
    function topologyOf(d, n) {
      const t = d && d.data && d.data.prmtopText;
      if (!t) return null;
      if (!d._qmmmTop || d._qmmmTop.text !== t) {
        try { d._qmmmTop = { text: t, top: BM.qmmm.parsePrmtop(t, d.name), name: d.name }; }
        catch (e) { d._qmmmTop = { text: t, error: e.message }; }
      }
      return d._qmmmTop.top && d._qmmmTop.top.n === n ? d._qmmmTop : null;
    }

    function qmmm() {
      const d = doc();
      if (!d || d.pending) return toast('Open an Amber topology (prmtop) and its coordinates first.', true);
      const f = api.curFrame(d), n = f.Z.length;
      const P = load(QKEY, { program: 'gaussian', task: {}, method: {}, theory: 'DFTB3', expand: 'residues', active: 8, keep: 0, embed: 'ee', nprocs: 8, mem: 16000,
        temp: 300, dt: 0.5, steps: 2000, stride: 10, cut: 10, qmcut: 10, restrain: 0, basis: '' });
      let topo = topologyOf(d, n), result = null, timer = 0;
      const sel0 = d.selection && d.selection.length ? 'selected' : '', tag = 'q' + Date.now().toString(36) + Math.random().toString(36).slice(2, 6);
      const progOpts = PROGRAMS.map(p => `<option value="${p.id}" ${p.id === P.program ? 'selected' : ''}>${esc(p.label)}</option>`).join('');
      const body = `<div class="md-tool" data-tag="${tag}">
        <p class="note">QM/MM inputs from the Amber topology of these atoms and the geometry shown (frame ${d.frameIndex + 1}). See <i>QM/MM inputs</i> in the documentation for what each program does with them.</p>
        <div class="two"><label class="field"><span>Program</span><select data-q="program">${progOpts}</select></label>
          <label class="field"><span>Task</span><select data-q="task"></select></label></div>
        <div class="field cw"><span>Topology</span><span class="inline"><span data-q="topo" class="grow"></span><button type="button" class="btn small" data-q="pick">Choose prmtop…</button></span></div>
        <input type="file" data-q="file" class="hidden" accept=".prmtop,.parm7,.top,.prmtop.gz">
        <div class="two"><label class="field"><span>QM atoms</span><input type="text" data-q="sel" value="${esc(sel0)}" spellcheck="false" placeholder="a selection: selected, resid 120 145, same residue as within 3 of metal…"></label>
          <label class="field"><span>Take</span><select data-q="expand"><option value="residues">whole residues</option><option value="sidechains">side chains (cut at CA–CB)</option><option value="atoms">the atoms as given</option></select></label></div>
        <p class="note" data-q="regnote"></p>
        <div class="two"><label class="field"><span>QM charge</span><input type="number" data-q="charge" step="1"></label>
          <label class="field"><span>Multiplicity</span><input type="number" data-q="mult" min="1" step="1"></label></div>
        <div class="two" data-q-row="sander"><label class="field"><span>QM program</span><select data-q="theory">${THEORIES.map(([v, l]) => `<option value="${v}" ${v === P.theory ? 'selected' : ''}>${l}</option>`).join('')}</select></label><span></span></div>
        <label class="field cw" data-q-row="method"><span data-q="mlabel">QM method</span><input type="text" data-q="method" spellcheck="false"></label>
        <div class="two" data-q-row="opt"><label class="field" title="Atoms within this distance of the QM atoms (whole residues) are optimised or move; the rest is frozen"><span>Active region (Å)</span><input type="number" data-q="active" min="0" step="0.5" value="${P.active}"></label>
          <label class="field" data-q-row="gaussian" title="Water molecules and ions farther than this from the QM region are left out of the Gaussian input (0 keeps every atom)"><span>Water/ions within (Å)</span><input type="number" data-q="keep" min="0" step="1" value="${P.keep}"></label></div>
        <div class="two" data-q-row="gaussian"><label class="field"><span>Embedding</span><select data-q="embed"><option value="ee" ${P.embed === 'ee' ? 'selected' : ''}>electronic (MM charges polarize the QM region)</option><option value="me" ${P.embed === 'me' ? 'selected' : ''}>mechanical</option></select></label><span></span></div>
        <label class="field cw" data-q-row="basis"><span>Basis section</span><textarea data-q="basis" rows="4" spellcheck="false" placeholder="For Gen/GenECP: the basis-set (and ECP) section, as in any Gaussian input">${esc(P.basis || '')}</textarea></label>
        <div class="two" data-q-row="md"><label class="field"><span>Temperature (K)</span><input type="number" data-q="temp" min="1" step="10" value="${P.temp}"></label>
          <label class="field"><span>Time step (fs)</span><input type="number" data-q="dt" min="0.1" step="0.1" value="${P.dt}"></label></div>
        <div class="two" data-q-row="md"><label class="field"><span>Steps</span><input type="number" data-q="steps" min="1" step="100" value="${P.steps}"></label>
          <label class="field"><span>Write every (steps)</span><input type="number" data-q="stride" min="1" step="1" value="${P.stride}"></label></div>
        <div class="two" data-q-row="sander"><label class="field"><span>MM cutoff (Å)</span><input type="number" data-q="cut" min="6" step="1" value="${P.cut}"></label>
          <label class="field" title="MM charges within this distance act on the QM region"><span>QM cutoff (Å)</span><input type="number" data-q="qmcut" min="6" step="1" value="${P.qmcut}"></label></div>
        <div class="two" data-q-row="sander"><label class="field" title="Residues farther than this from the QM region are held by positional restraints (0: none)"><span>Restrain beyond (Å)</span><input type="number" data-q="restrain" min="0" step="1" value="${P.restrain}"></label><span></span></div>
        <div class="two"><label class="field"><span>Cores</span><input type="number" data-q="nprocs" min="1" step="1" value="${P.nprocs}"></label>
          <label class="field"><span data-q="memlabel">Memory (MB)</span><input type="number" data-q="mem" min="0" step="500" value="${P.mem}"></label></div>
        <label class="field cw"><span>Job name</span><input type="text" data-q="name" value="${esc(fileBase(d.name.replace(/\.[^.]+$/, '')) + '_qmmm')}" spellcheck="false"></label>
        <textarea data-q="preview" readonly spellcheck="false"></textarea>
        <p class="note" data-q="note"></p>
      </div>`;
      const V = (form, k) => $(`[data-q="${k}"]`, form);
      const prog = form => PROGRAMS.find(p => p.id === V(form, 'program').value) || PROGRAMS[0];
      const setRows = form => {
        const p = prog(form), task = V(form, 'task').value, th = V(form, 'theory').value;
        const show = (k, on) => form.querySelectorAll(`[data-q-row="${k}"]`).forEach(e => e.classList.toggle('hidden', !on));
        show('gaussian', p.id === 'gaussian'); show('sander', p.id === 'sander'); show('md', task === 'md');
        show('opt', task !== 'sp' && !(p.id === 'sander' && task === 'md'));
        show('method', p.id !== 'sander' || th === 'ORCA' || th === 'GAUSSIAN');
        show('basis', p.id === 'gaussian' && /\bgen(ecp)?\b/i.test(V(form, 'method').value));
        V(form, 'mlabel').textContent = p.id === 'sander' && th === 'GAUSSIAN' ? 'QM method/basis' : p.methodLabel;
        V(form, 'method').title = p.hint;
        V(form, 'memlabel').textContent = p.id === 'orca' || (p.id === 'sander' && th === 'ORCA') ? 'Memory per core (MB)' : 'Memory (MB)';
      };
      const setProgram = form => {
        const p = prog(form), sel = V(form, 'task'), want = P.task[p.id] || p.tasks[0][0];
        sel.innerHTML = p.tasks.map(([v, l]) => `<option value="${v}" ${v === want ? 'selected' : ''}>${l}</option>`).join('');
        const th = V(form, 'theory').value;
        V(form, 'method').value = P.method[p.id + (p.id === 'sander' ? ':' + th : '')] || (p.id === 'sander' && th === 'GAUSSIAN' ? 'B3LYP/6-31G(d)' : p.method);
        setRows(form);
      };
      const showTopo = form => {
        const t = V(form, 'topo');
        if (topo) t.textContent = `${topo.name} (${topo.top.n} atoms, ${topo.top.nres} residues${topo.top.box ? ', periodic box' : ''})`;
        else {
          const why = d._qmmmTop && d._qmmmTop.error ? ` (the open one could not be read: ${d._qmmmTop.error})` : '';
          t.innerHTML = `<b>needed</b>: choose the Amber prmtop of these ${n} atoms${esc(why)}`;
        }
      };
      let lastQm = [];
      const build = form => {
        if (!form.querySelector(`[data-tag="${tag}"]`)) return;   // the dialog was closed or replaced (one dialog element serves all)
        result = null;
        const note = V(form, 'note'), regnote = V(form, 'regnote'), pv = V(form, 'preview');
        const fail = (msg, where) => { (where || note).textContent = msg; (where || note).classList.add('err'); pv.value = ''; };
        note.classList.remove('err'); regnote.classList.remove('err');
        if (!topo) { regnote.textContent = ''; return fail('QM/MM inputs need the Amber topology (prmtop) of these atoms: open it before its coordinates, or choose it above.'); }
        const text = V(form, 'sel').value.trim();
        if (!text) { regnote.textContent = 'Write which atoms are QM, or select them in the view first (then “selected”).'; pv.value = ''; note.textContent = ''; return; }
        const r = api.REPS.check(text, api.repCtx(d));
        if (!r.ok) return fail(r.error, regnote);
        const picked = api.REPS.indices(r.mask);
        if (!picked.length) return fail('This selection has no atoms.', regnote);
        const p = prog(form), task = V(form, 'task').value;
        let reg;
        try {
          reg = BM.qmmm.region(topo.top, f.xyz, picked, { expand: V(form, 'expand').value, active: task === 'sp' ? 0 : num(V(form, 'active').value, 8) });
        } catch (e) { return fail(e.message, regnote); }
        lastQm = reg.qm;
        const ch = V(form, 'charge'), mu = V(form, 'mult');
        if (form._regKey !== reg.qm.join(',')) { form._regKey = reg.qm.join(','); ch.value = reg.charge; mu.value = reg.multiplicity; }
        const charge = int(ch.value, reg.charge), mult = Math.max(1, int(mu.value, reg.multiplicity));
        regnote.innerHTML = `${reg.qm.length} QM atom${reg.qm.length === 1 ? '' : 's'}, ${reg.cuts.length} link atom${reg.cuts.length === 1 ? '' : 's'}` +
          `${task === 'sp' ? '' : `, ${reg.active.length} active`}; their MM charges add up to ${reg.qmMM.toFixed(2)} e. <a href="#" data-q="show">Select them in the view</a>`;
        const name = fileBase(V(form, 'name').value) || 'qmmm';
        const o = { name, title: V(form, 'name').value, task, charge, mult, nprocs: Math.max(1, int(V(form, 'nprocs').value, 1)), memMB: Math.max(0, int(V(form, 'mem').value, 0)),
          method: V(form, 'method').value.trim(), keywords: V(form, 'method').value.trim(), source: topo.name, embed: V(form, 'embed').value, keepWithin: num(V(form, 'keep').value, 0),
          basis: V(form, 'basis').value, md: { temp: num(V(form, 'temp').value, 300), dt: num(V(form, 'dt').value, 0.5), steps: int(V(form, 'steps').value, 2000), stride: int(V(form, 'stride').value, 10) },
          theory: V(form, 'theory').value, cut: num(V(form, 'cut').value, 10), qmcut: num(V(form, 'qmcut').value, 10), restrain: num(V(form, 'restrain').value, 0), cell: f.cell || d.data.cell || null };
        let out;
        try { out = p.id === 'gaussian' ? BM.qmmm.gaussian(topo.top, f.xyz, reg, o) : p.id === 'orca' ? BM.qmmm.orca(topo.top, f.xyz, reg, o) : BM.qmmm.sander(topo.top, f.xyz, reg, o); }
        catch (e) { return fail(e.message); }
        const progName = p.label + (p.id === 'sander' ? ' with ' + THEORIES.find(t => t[0] === o.theory)[1] : '');
        const readme = BM.qmmm.readme(topo.top, reg, out, { program: progName, task: V(form, 'task').selectedOptions[0].textContent, name, source: topo.name, charge, mult, version: api.version });
        result = { p, o, reg, out, name, readme };
        pv.value = previewOf(out.files[0].text);
        const par = BM.qmmm.parity(reg, charge, mult);
        const warn = reg.warnings.concat(out.warnings, par ? [par] : []), notes = reg.notes.concat(out.notes);
        note.innerHTML = (warn.length ? '<b>Check:</b> ' + warn.map(esc).join(' ') + ' ' : '') + notes.map(esc).join(' ') +
          ` Saves ${esc(name)}_qmmm.zip: ${out.files.map(x => esc(x.name)).join(', ')}${out.needsPrmtop ? ', ' + esc(name) + '.prmtop' : ''}, README.txt.`;
        note.classList.toggle('err', warn.length > 0);
      };
      const later = form => { clearTimeout(timer); timer = setTimeout(() => build(form), 200); };
      const remember = form => {
        const p = prog(form);
        P.program = p.id; P.task[p.id] = V(form, 'task').value; P.theory = V(form, 'theory').value;
        P.method[p.id + (p.id === 'sander' ? ':' + P.theory : '')] = V(form, 'method').value.trim();
        for (const k of ['expand', 'embed']) P[k] = V(form, k).value;
        for (const k of ['active', 'keep', 'nprocs', 'mem', 'temp', 'dt', 'steps', 'stride', 'cut', 'qmcut', 'restrain']) P[k] = num(V(form, k).value, P[k]);
        P.basis = V(form, 'basis').value;
        save(QKEY, P);
      };
      const filesOf = () => result.out.files.concat(result.out.needsPrmtop ? [{ name: result.name + '.prmtop', text: topo.text }] : []);
      const buttons = [{ label: 'Cancel' },
        { label: 'Save .zip', primary: true, onClick: form => {
          if (!result) { toast('Fix the problem shown below first.', true); return true; }
          remember(form);
          const z = BM.qmmm.zip(filesOf().concat([{ name: 'README.txt', text: result.readme }]));
          saveFile(result.name + '_qmmm.zip', new Blob([z], { type: 'application/zip' }));
          return false;
        } }];
      const J = jobs();
      if (J && J.hasServer()) buttons.push({ label: 'Run on ' + esc(J.serverName()) + '…', cls: 'lead', onClick: form => {
        if (!result) { toast('Fix the problem shown below first.', true); return true; }
        remember(form);
        const { p, o, out, name } = result;
        const files = filesOf().concat([{ name: 'README.txt', text: result.readme }]);
        if (p.id === 'gaussian') J.newJob({ program: 'gaussian', name, inputName: out.files[0].name, text: out.files[0].text, threads: o.nprocs });
        else if (p.id === 'orca') J.newJob({ program: 'orca', name, inputName: out.files[0].name, text: out.files[0].text, threads: o.nprocs, files: files.slice(1), prep: out.prep });
        else J.newJob({ program: 'amber', name, commands: out.commands.join('\n'), files, uses: out.uses, threads: out.uses.length ? o.nprocs : 1 });
        return true;
      } });
      dialog('QM/MM input', body, buttons, form => {
        form.closest('dialog').classList.add('wide');
        V(form, 'expand').value = P.expand;
        setProgram(form); showTopo(form); build(form);
        V(form, 'program').addEventListener('change', () => { setProgram(form); build(form); });
        V(form, 'task').addEventListener('change', () => { setRows(form); build(form); });
        V(form, 'theory').addEventListener('change', () => { const p = prog(form); V(form, 'method').value = P.method['sander:' + V(form, 'theory').value] || (V(form, 'theory').value === 'GAUSSIAN' ? 'B3LYP/6-31G(d)' : p.method); setRows(form); build(form); });
        V(form, 'method').addEventListener('input', () => { setRows(form); later(form); });
        form.querySelectorAll('input:not([type=file]), select, textarea:not([data-q="preview"])').forEach(e => {
          if (!['program', 'task', 'theory', 'method'].includes(e.dataset.q)) e.addEventListener(e.tagName === 'SELECT' ? 'change' : 'input', () => later(form));
        });
        V(form, 'pick').addEventListener('click', () => V(form, 'file').click());
        V(form, 'file').addEventListener('change', async e => {
          const file = e.target.files && e.target.files[0];
          e.target.value = '';
          if (!file) return;
          try {
            let text;
            if (/\.gz$/i.test(file.name)) {
              if (typeof DecompressionStream === 'undefined') throw new Error('This browser cannot decompress .gz files; choose the plain prmtop.');
              text = await new Response(file.stream().pipeThrough(new DecompressionStream('gzip'))).text();
            } else text = await file.text();
            const top = BM.qmmm.parsePrmtop(text, file.name);
            if (top.n !== n) throw new Error(`${file.name} has ${top.n} atoms; this document has ${n}.`);
            topo = { text, top, name: file.name };
            d._qmmmTop = topo;
            showTopo(form); build(form);
          } catch (err) { toast(err.message, true); }
        });
        V(form, 'regnote').addEventListener('click', e => {
          if (e.target.closest('[data-q="show"]')) { e.preventDefault(); api.select(d, lastQm); }
        });
      });
    }

    // ============================================================== metal sites (MCPB.py)
    function metalSite() {
      const d = doc();
      if (!d || d.pending) return toast('Open a structure with its metal site first (a protonated PDB with Amber residue names).', true);
      const f = api.curFrame(d);
      const model = { Z: f.Z, xyz: f.xyz, atomNames: f.atomNames, resNames: f.resNames, resIds: f.resIds, chains: f.chains, insCodes: f.insCodes };
      const P = load(MKEY, { cutoff: 2.8, ff: 'ff14SB', water: '', largeOpt: 1, smSpin: 0, lgSpin: 0, nprocs: 8, mem: '16GB' });
      let found = null, result = null, timer = 0;
      const tag = 'm' + Date.now().toString(36) + Math.random().toString(36).slice(2, 6);
      const mine = form => !!form.querySelector(`[data-tag="${tag}"]`);
      const metalCh = {}, metalUse = {}, apply = {}, lig = {};   // apply: by "residue:new name", so it survives a new cutoff
      const body = `<div class="md-tool" data-tag="${tag}">
        <p class="note">MCPB.py (AmberTools) builds a bonded model of each metal site: bonds, angles and charges from Gaussian calculations of the site, then tleap makes the topology. Start from a protonated structure with Amber residue names (pdb4amber, H++, tleap). See <i>Metal sites</i> in the documentation.</p>
        <div class="two"><label class="field" title="Atoms this close to a metal are bonded to it in the model (MCPB.py's cut_off)"><span>Bond cutoff (Å)</span><input type="number" data-m="cutoff" min="1.8" max="3.5" step="0.1" value="${P.cutoff}"></label>
          <label class="field"><span>Name</span><input type="text" data-m="name" value="${esc(fileBase(d.name.replace(/\.[^.]+$/, '')).replace(/[^A-Za-z0-9]/g, '').slice(0, 12) || 'METAL')}" spellcheck="false" title="MCPB.py's group_name: letters and digits"></label></div>
        <div data-m="sites"></div>
        <div data-m="changes"></div>
        <div data-m="ligs"></div>
        <div class="two"><label class="field"><span>Force field</span><select data-m="ff"><option ${P.ff === 'ff14SB' ? 'selected' : ''}>ff14SB</option><option ${P.ff === 'ff19SB' ? 'selected' : ''}>ff19SB</option></select></label>
          <label class="field"><span>Water model</span><select data-m="water"><option value="">as the force field (TIP3P, or OPC with ff19SB)</option><option value="TIP3P">TIP3P</option><option value="OPC">OPC</option><option value="SPCE">SPC/E</option><option value="TIP4PEW">TIP4P-Ew</option></select></label></div>
        <div class="two"><label class="field" title="large_opt: 0 none; 1 optimise the hydrogens of the large model before its charges; 2 optimise all its atoms"><span>Large model</span><select data-m="largeOpt"><option value="0">charges only</option><option value="1">optimise H, then charges</option><option value="2">optimise all, then charges</option></select></label>
          <label class="field" title="Spin multiplicities of the small and large models (0: MCPB.py takes the lowest)"><span>Spin (small, large)</span><span class="inline"><input type="number" data-m="smSpin" min="0" step="1" value="${P.smSpin}"><input type="number" data-m="lgSpin" min="0" step="1" value="${P.lgSpin}"></span></label></div>
        <div class="two"><label class="field"><span>Gaussian cores</span><input type="number" data-m="nprocs" min="1" step="1" value="${P.nprocs}"></label>
          <label class="field"><span>Gaussian memory</span><input type="text" data-m="mem" value="${esc(P.mem)}" spellcheck="false" placeholder="16GB"></label></div>
        <label class="field cw"><span></span><span class="inline"><input type="checkbox" data-m="stop"> Stop after MCPB.py's step 1 (to edit the Gaussian inputs: needed for metals beyond Kr, such as Pt, Ru or Au)</span></label>
        <textarea data-m="preview" readonly spellcheck="false"></textarea>
        <p class="note" data-m="note"></p>
      </div>`;
      const V = (form, k) => $(`[data-m="${k}"]`, form);
      const lab = r => `${r.name} ${r.id}${r.ins || ''}${r.chain ? ' ' + r.chain : ''}`;
      const findNow = form => {
        if (!mine(form)) return;
        found = BM.metalSite.find(model, { cutoff: num(V(form, 'cutoff').value, 2.8) });
        const R = found.residues;
        V(form, 'sites').innerHTML = found.sites.length ? '<h4>Metal sites</h4>' + found.sites.map(s => {
          const on = metalUse[s.metal] !== false && s.ligands.length > 0;
          return `<div class="md-row"><label class="inline"><input type="checkbox" data-site="${s.metal}" ${on ? 'checked' : ''} ${s.ligands.length ? '' : 'disabled'}> <b>${esc(s.el)}</b> (${esc(s.label)})</label>
            <label class="inline">charge <input type="number" data-charge="${s.metal}" value="${metalCh[s.metal] !== undefined ? metalCh[s.metal] : s.charge}" step="1" style="width:4.5em"></label>
            <span class="note">${s.ligands.length ? s.ligands.map(l => `${esc(lab(R[l.res]))} ${esc(l.name)} ${l.d.toFixed(2)} Å`).join(', ') : 'no atom within the cutoff: a free ion'}</span></div>`;
        }).join('') : '';
        const ch = found.changes.filter(c => !c.same);
        V(form, 'changes').innerHTML = ch.length ? '<h4>Residue changes</h4>' + ch.map(c =>
          `<label class="md-row inline"><input type="checkbox" data-apply="${c.res}:${esc(c.to)}" ${apply[c.res + ':' + c.to] !== false ? 'checked' : ''}> ${esc(lab(R[c.res]))}${c.from !== c.to ? ' → ' + esc(c.to) : ''}: ${esc(c.why)}</label>`).join('') : '';
        V(form, 'ligs').innerHTML = found.ligandResidues.length ? '<h4>Other residues (they need parameters)</h4>' + found.ligandResidues.map(l => {
          const o = lig[l.name] || {};
          return `<div class="md-row"><b>${esc(l.name)}</b> <span class="note">×${l.count}, ${l.atoms} atoms</span>
            <label class="inline">net charge <input type="number" data-lq="${esc(l.name)}" value="${Number.isFinite(o.charge) ? o.charge : 0}" step="1" style="width:4.5em"></label>
            <select data-lm="${esc(l.name)}"><option value="bcc" ${!o.mode || o.mode === 'bcc' ? 'selected' : ''}>antechamber (AM1-BCC, GAFF)</option><option value="files" ${o.mode === 'files' ? 'selected' : ''}>my own mol2 + frcmod</option><option value="drop" ${o.mode === 'drop' ? 'selected' : ''}>leave it out</option></select></div>`;
        }).join('') : '';
        if (V(form, 'stop').dataset.user !== '1') V(form, 'stop').checked = found.bound.some(s => s.heavy && metalUse[s.metal] !== false);
      };
      const build = form => {
        if (!mine(form)) return;
        result = null;
        const note = V(form, 'note'), pv = V(form, 'preview');
        note.classList.remove('err');
        const metals = {};
        for (const s of found.sites) metals[s.metal] = { use: metalUse[s.metal] !== false, charge: metalCh[s.metal] !== undefined ? metalCh[s.metal] : s.charge };
        const ap = {};
        found.changes.forEach((c, k) => { if (apply[c.res + ':' + c.to] === false) ap[k] = false; });
        const o = { name: V(form, 'name').value, metals, apply: ap, ligands: lig, forceField: V(form, 'ff').value, waterModel: V(form, 'water').value || undefined,
          largeOpt: int(V(form, 'largeOpt').value, 1), smSpin: int(V(form, 'smSpin').value, 0), lgSpin: int(V(form, 'lgSpin').value, 0),
          nprocs: Math.max(1, int(V(form, 'nprocs').value, 8)), mem: V(form, 'mem').value.trim(), stopAfter1: V(form, 'stop').checked };
        const probs = found.problems.slice();
        try { result = BM.metalSite.prepare(model, found, o); }
        catch (e) { pv.value = ''; note.innerHTML = [esc(e.message)].concat(probs.filter(p => p !== e.message).map(esc)).join(' '); note.classList.add('err'); return; }
        result.opts = o;
        pv.value = previewOf(result.input + '\n# commands\n' + result.commands.join('\n') + (result.stopAfter1 ? '\n# then, after editing the Gaussian inputs:\n' + result.rest.join('\n') : ''));
        const warn = probs.concat(result.warnings);
        note.innerHTML = (warn.length ? '<b>Check:</b> ' + warn.map(esc).join(' ') + ' ' : '') + found.notes.concat(result.notes).map(esc).join(' ') +
          ` Saves ${esc(result.name)}_mcpb.zip: ${result.files.map(x => esc(x.name)).join(', ')}. <a href="#" data-m="show">Select the site atoms in the view</a>`;
        note.classList.toggle('err', warn.length > 0);
      };
      const later = (form, refind) => { clearTimeout(timer); timer = setTimeout(() => { if (refind) findNow(form); build(form); }, 200); };
      const remember = form => {
        Object.assign(P, { cutoff: num(V(form, 'cutoff').value, 2.8), ff: V(form, 'ff').value, water: V(form, 'water').value, largeOpt: int(V(form, 'largeOpt').value, 1),
          smSpin: int(V(form, 'smSpin').value, 0), lgSpin: int(V(form, 'lgSpin').value, 0), nprocs: int(V(form, 'nprocs').value, 8), mem: V(form, 'mem').value.trim() || '16GB' });
        save(MKEY, P);
      };
      const buttons = [{ label: 'Cancel' },
        { label: 'Save .zip', primary: true, onClick: form => {
          if (!result) { toast('Fix the problem shown below first.', true); return true; }
          remember(form);
          saveFile(result.name + '_mcpb.zip', new Blob([BM.qmmm.zip(result.files)], { type: 'application/zip' }));
          return false;
        } }];
      const J = jobs();
      if (J && J.hasServer()) buttons.push({ label: 'Run on ' + esc(J.serverName()) + '…', cls: 'lead', onClick: form => {
        if (!result) { toast('Fix the problem shown below first.', true); return true; }
        remember(form);
        if (result.own.length) toast(`Add ${result.own.map(r => r + '.mol2 and ' + r + '.frcmod').join(', ')} under Other files before sending.`);
        J.newJob({ program: 'amber', name: result.name + ' MCPB.py', commands: result.commands.join('\n'), files: result.files, uses: result.uses, threads: result.opts.nprocs });
        return true;
      } });
      dialog('Metal site parameters (MCPB.py)', body, buttons, form => {
        form.closest('dialog').classList.add('wide');
        V(form, 'largeOpt').value = String(P.largeOpt);
        V(form, 'water').value = P.water || '';
        findNow(form); build(form);
        form.addEventListener('change', e => {
          const t = e.target;
          if (t.dataset.site) {
            metalUse[t.dataset.site] = t.checked;
            if (V(form, 'stop').dataset.user !== '1') V(form, 'stop').checked = found.bound.some(s => s.heavy && metalUse[s.metal] !== false);
          }
          else if (t.dataset.charge) metalCh[t.dataset.charge] = int(t.value, 2);
          else if (t.dataset.apply) apply[t.dataset.apply] = t.checked;
          else if (t.dataset.lm) lig[t.dataset.lm] = Object.assign(lig[t.dataset.lm] || {}, { mode: t.value });
          else if (t.dataset.lq) lig[t.dataset.lq] = Object.assign(lig[t.dataset.lq] || {}, { charge: int(t.value, 0) });
          else if (t.dataset.m === 'stop') t.dataset.user = '1';
          later(form, t.dataset.m === 'cutoff');
        });
        form.addEventListener('input', e => { const k = e.target.dataset.m || ''; if (['cutoff', 'name', 'smSpin', 'lgSpin', 'nprocs', 'mem'].includes(k)) later(form, k === 'cutoff'); });
        V(form, 'note').addEventListener('click', e => {
          if (!e.target.closest('[data-m="show"]')) return;
          e.preventDefault();
          const list = [];
          for (const s of found.bound) if (metalUse[s.metal] !== false) { list.push(s.metal); for (const l of s.ligands) list.push(l.atom); }
          api.select(d, list);
        });
      });
    }

    return { qmmm, metalSite };
  }

  BM.mdToolsUI = { create };
})(typeof window !== 'undefined' ? (window.BM = window.BM || {}) : (globalThis.BM = globalThis.BM || {}));
