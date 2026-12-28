/* BlueMolecule — the Jobs window: calculations sent to your own job servers and followed from here.
 *
 *   A job server (extensions/jobs-server) runs on a computer of yours — a workstation, a group server, a GPU box —
 *   and is reached over Tailscale, an SSH tunnel or HTTPS. Jobs belong to that computer: they go on while this app is
 *   closed, asleep or offline, and the window catches up when the server can be reached again (finished jobs are
 *   announced then). Several servers can be set up; their addresses and tokens stay in this app's settings on this
 *   computer and go only to those servers.
 *
 *   BM.jobsUI.create(api) -> { open, newJob, poll, hasServer, serverName }
 *   BM.jobsUI.threadsOf(inputText), BM.jobsUI.progressText(job)
 *
 * Original code.  Loaded before app.js; app.js calls BM.jobsUI.create(api).
 */
(function (BM) {
  'use strict';
  const KEY = 'bluemolecule.jobs', SEEN_KEY = 'bluemolecule.jobs.seen';
  const API = 1;                                        // the server interface this window speaks
  const FINISHED = ['done', 'failed', 'cancelled', 'interrupted'], ACTIVE = ['uploading', 'queued', 'running'];
  const PIECE = 8 << 20;                                // uploads in pieces of 8 MB
  const READ_PIECE = 16 << 20;                          // downloads in pieces of 16 MB
  const LIVE_MAX = 48 << 20;                            // outputs followed live up to this size
  const SAVE_MAX = 1024 << 20;                          // files saved through the app up to 1 GB
  const NAME_RE = /^[A-Za-z0-9][A-Za-z0-9._+-]{0,119}$/;
  /** How often (ms): the open Jobs list, a log being read, an output followed live, the background check. */
  const TIMING = { list: 4000, log: 3000, live: 10000, poll: 60000 };
  const PILL = { done: 'ok', running: 'run', queued: 'warn', uploading: 'warn', failed: 'bad', interrupted: 'bad', cancelled: '' };
  const STATE_TEXT = { uploading: 'sending', queued: 'queued', running: 'running', done: 'done', failed: 'failed', cancelled: 'cancelled', interrupted: 'interrupted' };
  /** Telegram detail levels of the jobs server (a job can have its own). */
  const NOTIFY = { off: 'No messages', quiet: 'Failures only', normal: 'Start and end', verbose: 'With progress', debug: 'Everything' };
  const EXAMPLES = {
    amber: 'pmemd.cuda -O -i md.in -p system.prmtop -c eq.rst7 -o md.out -r md.rst7 -x md.nc',
    gromacs: 'gmx grompp -f md.mdp -c eq.gro -t eq.cpt -p topol.top -o md.tpr\ngmx mdrun -deffnm md'
  };
  const $ = (s, r) => (r || document).querySelector(s);
  const sleep = ms => new Promise(res => setTimeout(res, ms));
  const enc = encodeURIComponent;

  // ------------------------------------------------------------------------------------------- helpers
  function fmtBytes(n) {
    if (!(n >= 0)) return '';
    const u = ['B', 'KB', 'MB', 'GB', 'TB'];
    let i = 0;
    while (n >= 1024 && i < u.length - 1) { n /= 1024; i++; }
    return (i && n < 10 ? n.toFixed(1) : String(Math.round(n))) + ' ' + u[i];
  }
  function fmtDur(s) {
    if (!(s >= 0)) return '';
    if (s < 60) return Math.round(s) + ' s';
    if (s < 3600) return Math.floor(s / 60) + ' min';
    if (s < 86400) { const h = Math.floor(s / 3600), m = Math.floor((s % 3600) / 60); return h + ' h' + (m ? ' ' + m + ' min' : ''); }
    const d = Math.floor(s / 86400), h = Math.floor((s % 86400) / 3600);
    return d + ' d' + (h ? ' ' + h + ' h' : '');
  }
  const when = t => (t ? new Date(t * 1000).toLocaleString() : '');
  /** Threads asked for in an ORCA or Gaussian input (%pal nprocs, ! PALn, %nprocshared, %cpu); 0 if none. */
  function threadsOf(text) {
    const t = String(text || '');
    let m = /%pal\b(?:(?!\bend\b)[\s\S])*?\bnprocs\s+(\d+)/i.exec(t) || /^\s*!.*?\bPAL(\d+)\b/im.exec(t) || /%nproc(?:shared)?\s*=\s*(\d+)/i.exec(t);
    if (m) return Math.max(1, parseInt(m[1], 10));
    m = /%cpu\s*=\s*([\d, -]+)/i.exec(t);
    if (m) {
      let n = 0;
      for (const part of m[1].split(',')) {
        const r = part.trim().split('-').map(Number);
        if (r.length === 2 && r[1] >= r[0]) n += r[1] - r[0] + 1; else if (r[0] >= 0) n += 1;
      }
      return n || 1;
    }
    return 0;
  }
  /** How far a job got, in a few words (from the progress the server reads in its output). */
  function progressText(j) {
    const p = (j && j.progress) || {}, out = [];
    if (p.percent != null) out.push((p.percent >= 10 ? Math.round(p.percent) : p.percent) + ' %');
    if (p.ns_day != null) out.push(p.ns_day + ' ns/day');
    if (p.cycle != null) out.push((j.program === 'gaussian' ? 'step ' : 'cycle ') + p.cycle);
    if (p.energy != null) out.push('E ' + p.energy.toFixed(6));
    if (p.normal) out.push('normal termination');
    return out.join(' · ');
  }
  function progressTitle(j) {
    const p = j.progress || {}, out = [];
    if (p.step != null) out.push('step ' + p.step + (p.steps ? ' of ' + p.steps : ''));
    if (p.time_ps != null) out.push(p.time_ps + ' ps');
    if (p.temp != null) out.push(p.temp + ' K');
    if (p.energy != null) out.push('energy ' + p.energy + ' Eh');
    if (j.output) out.push(j.output + (j.output_size ? ' (' + fmtBytes(j.output_size) + ')' : ''));
    return out.join(', ');
  }
  function hostOf(url) { try { return new URL(url).hostname; } catch (e) { return String(url); } }
  function loopback(url) { const h = hostOf(url).replace(/^\[|\]$/g, ''); return h === 'localhost' || h === '::1' || /^127\./.test(h); }
  /** An address as typed: https:// added when no scheme is given; no trailing slash, path, query or fragment. */
  function normalizeUrl(s) {
    s = String(s || '').trim();
    if (!s) return '';
    if (!/^[a-z][a-z0-9+.-]*:\/\//i.test(s)) s = 'https://' + s;
    try {
      const u = new URL(s);
      if (u.protocol !== 'https:' && u.protocol !== 'http:') return '';
      return u.protocol + '//' + u.host;
    } catch (e) { return ''; }
  }
  function concat(parts, n) {
    const out = new Uint8Array(n);
    let o = 0;
    for (const p of parts) { out.set(p, o); o += p.byteLength; }
    return out;
  }
  function tagged(e, kind, status) { e.kind = kind; e.status = status; return e; }

  // ------------------------------------------------------------------------------------------- settings
  function loadCfg() {
    try {
      const s = JSON.parse(localStorage.getItem(KEY) || '{}');
      const servers = (Array.isArray(s.servers) ? s.servers : []).filter(x => x && x.id && normalizeUrl(x.url))
        .map(x => ({ id: String(x.id), name: String(x.name || hostOf(x.url)), url: normalizeUrl(x.url), token: String(x.token || '') }));
      return { servers, current: String(s.current || '') };
    } catch (e) { return { servers: [], current: '' }; }
  }
  function loadSeen() { try { const s = JSON.parse(localStorage.getItem(SEEN_KEY) || '{}'); return s && typeof s === 'object' ? s : {}; } catch (e) { return {}; } }

  // ------------------------------------------------------------------------------------------- the window
  function create(api) {
    const { esc, toast, dialog } = api;
    let cfg = loadCfg(), seen = loadSeen();
    const infos = {};        // server id -> {info, at}
    const lists = {};        // server id -> {jobs, time, at, lastOk, error}
    const watches = [];      // outputs followed live: {srv, jobId, name, dec, text, size, d, frames, timer, busy, finished}
    let pollTimer = 0, lastPoll = 0, polling = false, armed = null, viewTimer = 0;

    const saveCfg = () => { try { localStorage.setItem(KEY, JSON.stringify(cfg)); } catch (e) { /* ignore */ } };
    const saveSeen = () => { try { localStorage.setItem(SEEN_KEY, JSON.stringify(seen)); } catch (e) { /* ignore */ } };
    const current = () => cfg.servers.find(s => s.id === cfg.current) || cfg.servers[0] || null;
    const byId = id => cfg.servers.find(s => s.id === id) || null;
    const dlg = () => document.getElementById('dlg');
    const closeDialog = () => { const d = dlg(); if (d && d.open) d.close(); };
    const showing = mark => { const d = dlg(); return !!(d && d.open && document.querySelector('#dlg-form [data-jobs-view="' + mark + '"]')); };

    // ---------------------------------------------------------------- talking to a server
    function unreachable(srv, e) {
      const why = e && e.name === 'AbortError' ? 'no answer' : 'no connection';
      let msg = `${srv.name} cannot be reached (${why}). Check that the connection to it is up (Tailscale, VPN or SSH tunnel) and that its service runs; jobs there go on.`;
      if (/^http:/i.test(srv.url) && !loopback(srv.url)) msg += ' If it does run, this app may block plain http: use an https:// address.';
      return tagged(new Error(msg), 'down');
    }
    async function call(srv, path, o) {
      o = o || {};
      const headers = { Authorization: 'Bearer ' + srv.token };
      let body = o.body;
      if (o.json !== undefined) { headers['Content-Type'] = 'application/json'; body = JSON.stringify(o.json); }
      const ctl = new AbortController(), timer = setTimeout(() => ctl.abort(), o.timeout || 20000);
      try {
        let r;
        try { r = await fetch(srv.url + '/api' + path, { method: o.method || 'GET', headers, body, signal: ctl.signal, cache: 'no-store', credentials: 'omit' }); }
        catch (e) { throw unreachable(srv, e); }
        if (o.raw && r.ok) return { bytes: new Uint8Array(await r.arrayBuffer()), size: parseInt(r.headers.get('X-File-Size'), 10) || 0 };
        const text = await r.text();
        let data = null;
        try { data = text ? JSON.parse(text) : null; } catch (e) { data = null; }
        if (r.status === 401) throw tagged(new Error(`${srv.name} does not accept the token. Copy it again from the server (cat ~/.config/bluemolecule-jobs/token) into Jobs → Servers.`), 'auth', 401);
        if (!r.ok) throw tagged(new Error((data && data.error) || `${srv.name} answered ${r.status} ${r.statusText}.`), 'http', r.status);
        if (!data) throw tagged(new Error(`${srv.name} gave an answer this window cannot read: is it a BlueMolecule Jobs server?`), 'http', r.status);
        return data;
      } catch (e) {
        if (e && e.name === 'AbortError') throw unreachable(srv, e);   // timed out while reading the answer
        throw e;
      } finally { clearTimeout(timer); }
    }
    async function getInfo(srv, fresh) {
      const c = infos[srv.id];
      if (c && !fresh && Date.now() - c.at < 60000) return c.info;
      const info = await call(srv, '/info');
      if (info.service !== 'bluemolecule-jobs') throw tagged(new Error(`${srv.url} is not a BlueMolecule Jobs server.`), 'http');
      infos[srv.id] = { info, at: Date.now() };
      return info;
    }
    async function getJobs(srv) {
      const r = await call(srv, '/jobs', { timeout: 15000 });
      const prev = lists[srv.id];
      lists[srv.id] = { jobs: r.jobs || [], time: r.time, at: Date.now(), lastOk: Date.now(), error: '' };
      notice(srv, lists[srv.id].jobs, prev);
      badge();
      return lists[srv.id];
    }
    const filePath = (id, name) => `/jobs/${enc(id)}/files/${enc(name)}`;
    /** A file of a job as a source the app reads in slices (big trajectories are never copied whole). */
    function remoteSource(srv, id, name, size) {
      return {
        name, size,
        readChunk: async (o, n) => {
          const parts = [];
          let got = 0;
          while (got < n) {
            const want = Math.min(READ_PIECE, n - got);
            const r = await call(srv, `${filePath(id, name)}?offset=${o + got}&max=${want}`, { raw: true, timeout: 180000 });
            if (!r.bytes.byteLength) break;
            parts.push(r.bytes); got += r.bytes.byteLength;
            if (r.bytes.byteLength < want) break;
          }
          return parts.length === 1 ? parts[0] : concat(parts, got);
        }
      };
    }
    /** A file of a job sent in pieces; a piece that did not arrive is sent again from where the server stopped. */
    async function upload(srv, id, file, onProgress) {
      const path = filePath(id, file.name);
      let off = 0, tries = 0;
      if (!file.size) { await call(srv, path + '?offset=0', { method: 'PUT', body: new Blob([]) }); return; }
      while (off < file.size) {
        try {
          const r = await call(srv, `${path}?offset=${off}`, { method: 'PUT', body: file.slice(off, Math.min(file.size, off + PIECE)), timeout: 600000 });
          off = r.size; tries = 0;
          if (onProgress) onProgress(off, file.size);
        } catch (e) {
          if (++tries > 4 || e.kind === 'auth' || (e.kind === 'http' && e.status !== 409)) throw e;
          await sleep(1500 * tries);
          try { off = (await call(srv, `${path}?offset=0&max=0`, { raw: true })).size; } catch (e2) { /* keep the offset */ }
        }
      }
    }

    // ---------------------------------------------------------------- notices and the toolbar badge
    function notice(srv, jobs, prev) {
      const before = seen[srv.id], now = {};
      for (const j of jobs) now[j.id] = j.state;
      if (before) {
        // jobs that ended since this computer last saw them (jobs it never saw running, sent from elsewhere, are not news)
        const ended = jobs.filter(j => FINISHED.indexOf(j.state) >= 0 && before[j.id] && FINISHED.indexOf(before[j.id]) < 0);
        if (ended.length) {
          const away = !prev || !prev.lastOk || Date.now() - prev.lastOk > 180000 ? ' while you were away' : '';
          const bad = ended.some(j => j.state === 'failed' || j.state === 'interrupted');
          if (ended.length === 1) {
            const j = ended[0], verb = { done: 'finished', failed: 'failed', cancelled: 'was cancelled', interrupted: 'was interrupted' }[j.state] || j.state;
            toast(`Job “${j.name}” ${verb} on ${srv.name}${away}.`, bad);
          } else {
            const n = {};
            for (const j of ended) n[j.state] = (n[j.state] || 0) + 1;
            toast(`${ended.length} jobs ended on ${srv.name}${away}: ${Object.keys(n).map(k => n[k] + ' ' + k).join(', ')}.`, bad);
          }
        }
      }
      seen[srv.id] = now;
      saveSeen();
    }
    function badge() {
      const btn = document.getElementById('btn-jobs'), b = document.getElementById('jobs-badge');
      if (!btn || !b) return;
      let n = 0;
      const down = [];
      for (const srv of cfg.servers) {
        const L = lists[srv.id];
        if (L && L.jobs) n += L.jobs.filter(j => ACTIVE.indexOf(j.state) >= 0).length;
        if (L && L.error) down.push(srv.name);
      }
      b.textContent = n ? String(n) : '';
      b.classList.toggle('hidden', !n);
      btn.title = (n ? `Jobs: ${n} queued or running` : 'Jobs: calculations on your own servers') + (down.length ? ` (cannot reach ${down.join(', ')} now)` : '');
    }
    async function poll() {
      if (polling || !cfg.servers.length) return;
      polling = true; lastPoll = Date.now();
      try {
        for (const srv of cfg.servers.slice()) {
          try { await getJobs(srv); } catch (e) { lists[srv.id] = Object.assign({}, lists[srv.id], { error: e.message }); }
        }
      } finally { polling = false; badge(); }
    }
    function startPolling() {
      clearInterval(pollTimer);
      if (cfg.servers.length) pollTimer = setInterval(poll, TIMING.poll);
    }
    const pollSoon = () => { if (cfg.servers.length && Date.now() - lastPoll > 15000) poll(); };
    window.addEventListener('focus', pollSoon);
    window.addEventListener('online', () => setTimeout(pollSoon, 2000));

    // ---------------------------------------------------------------- servers
    function serversDialog(editId, then) {
      const list = cfg.servers;
      let cur = editId === '' ? null : byId(editId) || current();
      const opts = () => list.map(s => `<option value="${esc(s.id)}" ${cur && s.id === cur.id ? 'selected' : ''}>${esc(s.name)}</option>`).join('') +
        `<option value="" ${cur ? '' : 'selected'}>New server…</option>`;
      const body = `<div data-jobs-view="servers" class="jobs-servers">
        <label class="field"><span>Server</span><select data-s="pick">${opts()}</select></label>
        <label class="field"><span>Name</span><input type="text" data-s="name" spellcheck="false" placeholder="shown in the Jobs window (the server's own name if empty)"></label>
        <label class="field"><span>Address</span><input type="text" data-s="url" spellcheck="false" placeholder="https://machine.your-tailnet.ts.net  or  http://127.0.0.1:8790"></label>
        <label class="field"><span>Token</span><input type="password" data-s="token" spellcheck="false" autocomplete="off" placeholder="on the server: cat ~/.config/bluemolecule-jobs/token"></label>
        <p class="note" data-s="note">The server is the BlueMolecule Jobs server (extensions/jobs-server in BlueMolecule's repository), installed on the computer that runs the jobs; its README explains the address to use. The token stays in this app's settings on this computer.</p>
      </div>`;
      const fill = form => {
        $('[data-s="name"]', form).value = cur ? cur.name : '';
        $('[data-s="url"]', form).value = cur ? cur.url : '';
        $('[data-s="token"]', form).value = cur ? cur.token : '';
        const rm = $('[data-dbtn="0"]', form);
        if (rm) { rm.classList.toggle('hidden', !cur); rm.textContent = 'Remove'; rm.dataset.armed = ''; }
      };
      const read = form => {
        const url = normalizeUrl($('[data-s="url"]', form).value), token = $('[data-s="token"]', form).value.trim();
        const name = $('[data-s="name"]', form).value.trim().slice(0, 60);
        return { url, token, name };
      };
      const note = (form, html, err) => { const n = $('[data-s="note"]', form); n.innerHTML = html; n.classList.toggle('err', !!err); };
      const test = async (form, v) => {
        const srv = { id: 'test', name: v.name || hostOf(v.url), url: v.url, token: v.token };
        note(form, 'Connecting to ' + esc(v.url) + '…');
        try {
          const info = await call(srv, '/info', { timeout: 15000 });
          if (info.service !== 'bluemolecule-jobs') throw new Error(`${v.url} is not a BlueMolecule Jobs server.`);
          const progs = Object.keys(info.programs || {}).map(k => esc(info.programs[k].label) + ' ' + (info.programs[k].ready ? '✓' : '—')).join(', ');
          const gpu = info.gpus ? `${info.gpus} GPU${info.gpus > 1 ? 's' : ''}` : 'no GPU';
          let html = `Connected to <b>${esc(info.name || info.host)}</b> (BlueMolecule Jobs ${esc(info.version)}): ${progs}; ${info.cpu_slots} CPU slots, ${gpu}, ${esc(fmtBytes(info.disk_free))} free.`;
          if ((info.api || 0) > API) html += ' <span class="warn">This server is newer than this app: update BlueMolecule.</span>';
          if (info.telegram && info.telegram.enabled) html += ` Telegram messages: ${esc((NOTIFY[info.telegram.level] || info.telegram.level).toLowerCase())}${info.telegram.commands ? ', with commands' : ''}.`;
          if (/^http:/i.test(v.url) && !loopback(v.url)) html += ' <span class="warn">Plain http: use it only inside Tailscale, a VPN or an SSH tunnel.</span>';
          note(form, html);
          return info;
        } catch (e) { note(form, esc(e.message), true); return null; }
      };
      dialog('Job servers', body, [
        {
          label: 'Remove', cls: 'lead', onClick: form => {
            const b = $('[data-dbtn="0"]', form);
            if (!cur) return true;
            if (!b.dataset.armed) { b.dataset.armed = '1'; b.textContent = 'Remove ' + cur.name + '?'; return true; }
            cfg.servers = cfg.servers.filter(s => s.id !== cur.id);
            delete seen[cur.id]; delete lists[cur.id]; delete infos[cur.id]; saveSeen();
            if (cfg.current === cur.id) cfg.current = cfg.servers.length ? cfg.servers[0].id : '';
            saveCfg(); startPolling(); badge();
            toast(cur.name + ' removed (its jobs go on there).');
            if (cfg.servers.length) open(); else closeDialog();
            return true;
          }
        },
        { label: 'Test', onClick: form => { const v = read(form); if (!v.url) note(form, 'Type the address of the server (https://… or http://127.0.0.1:port).', true); else test(form, v); return true; } },
        { label: cfg.servers.length ? 'Back' : 'Cancel', onClick: () => { if (cfg.servers.length) { if (then) then(); else open(); return true; } return false; } },
        {
          label: 'Save', primary: true, onClick: form => {
            const v = read(form);
            if (!v.url) { note(form, 'Type the address of the server (https://… or http://127.0.0.1:port).', true); return true; }
            if (v.token.length < 24) { note(form, 'Paste the token of the server (on the server: cat ~/.config/bluemolecule-jobs/token).', true); return true; }
            (async () => {
              const info = await test(form, v);
              const name = v.name || (info && (info.name || info.host)) || hostOf(v.url);
              if (cur) Object.assign(cur, { name, url: v.url, token: v.token });
              else { cur = { id: 's' + Date.now().toString(36) + Math.random().toString(36).slice(2, 6), name, url: v.url, token: v.token }; cfg.servers.push(cur); }
              cfg.current = cur.id;
              delete infos[cur.id];
              saveCfg(); startPolling();
              if (info) { toast(`${name} saved.`); if (then) then(); else open(); }
              else toast(`${name} saved, but it cannot be reached now (see the note).`, true);
            })();
            return true;
          }
        }
      ], form => {
        fill(form);
        $('[data-s="pick"]', form).addEventListener('change', e => { cur = byId(e.target.value); fill(form); note(form, ''); });
      });
    }

    // ---------------------------------------------------------------- the jobs list
    function open() {
      const srv = current();
      if (!srv) return serversDialog('');
      cfg.current = srv.id;
      armed = null;
      const pick = cfg.servers.length > 1
        ? `<select data-j="server" title="Server">${cfg.servers.map(s => `<option value="${esc(s.id)}" ${s.id === srv.id ? 'selected' : ''}>${esc(s.name)}</option>`).join('')}</select>`
        : `<b>${esc(srv.name)}</b>`;
      const body = `<div data-jobs-view="list" class="jobs">
        <div class="jobs-head">${pick}<span class="note" data-j="status">Connecting to ${esc(srv.url)}…</span></div>
        <div class="jobs-wrap"><table class="list jobs-table" id="jobs-table"><thead><tr><th>Job</th><th>Program</th><th>State</th><th>Progress</th><th>Time</th><th></th></tr></thead><tbody></tbody></table>
        <p class="note hidden" data-j="empty">No jobs on ${esc(srv.name)} yet. New job… sends one; it runs there even while this app is closed.</p></div>
      </div>`;
      dialog('Jobs', body, [
        { label: 'Servers…', cls: 'lead', onClick: () => { serversDialog(srv.id); return true; } },
        { label: 'Close' },
        { label: 'New job…', primary: true, onClick: () => { newJob(); return true; } }
      ], form => {
        form.closest('dialog').classList.add('wide');
        const sel = $('[data-j="server"]', form);
        if (sel) sel.addEventListener('change', () => { cfg.current = sel.value; saveCfg(); open(); });
        $('#jobs-table tbody', form).addEventListener('click', e => { const b = e.target.closest('button[data-a]'); if (b) act(srv, b.dataset.a, b.dataset.id); });
        refresh(srv);
        clearInterval(viewTimer);
        viewTimer = setInterval(() => { if (showing('list')) refresh(srv); else clearInterval(viewTimer); }, TIMING.list);
      });
    }
    async function refresh(srv) {
      const st = document.querySelector('#dlg-form [data-j="status"]');
      try {
        const [L, info] = await Promise.all([getJobs(srv), getInfo(srv).catch(() => null)]);
        if (!showing('list')) return;
        renderRows(srv, L);
        if (st) {
          const gpu = info && info.gpu && info.gpu.length ? ' · GPU ' + info.gpu.map(g => g.util + ' %').join(', ') : '';
          st.textContent = info ? `${info.host} · ${fmtBytes(info.disk_free)} free${gpu} · updated ${new Date().toLocaleTimeString()}` : 'updated ' + new Date().toLocaleTimeString();
          st.classList.remove('err');
        }
      } catch (e) {
        lists[srv.id] = Object.assign({}, lists[srv.id], { error: e.message });
        badge();
        if (!showing('list')) return;
        if (st) { st.textContent = e.message; st.classList.add('err'); }
        const L = lists[srv.id];
        if (L && L.jobs) renderRows(srv, L, true);
      }
    }
    function renderRows(srv, L, stale) {
      const tb = document.querySelector('#jobs-table tbody');
      if (!tb) return;
      const now = (L.time || Date.now() / 1000) + (Date.now() - L.at) / 1000;
      const progs = (infos[srv.id] && infos[srv.id].info.programs) || {};
      tb.innerHTML = L.jobs.map(j => {
        const fin = FINISHED.indexOf(j.state) >= 0, label = (progs[j.program] && progs[j.program].label) || j.program;
        let time = '', tip = 'sent ' + when(j.created);
        if (j.state === 'running') { time = fmtDur(now - j.started); tip += ', started ' + when(j.started); }
        else if (j.state === 'queued') { time = 'waiting ' + fmtDur(now - (j.queued || j.created)); }
        else if (fin && j.started && j.finished) { time = fmtDur(j.finished - j.started); tip += ', ran ' + when(j.started) + ' – ' + when(j.finished); }
        const isArmed = armed && armed.id === j.id && Date.now() < armed.until;
        const btn = (a, text, title) => `<button type="button" class="btn small" data-a="${a}" data-id="${esc(j.id)}"${title ? ` title="${esc(title)}"` : ''}>${text}</button>`;
        const acts = [btn('log', 'Log', 'The end of the output, as it grows'), j.input && j.output_size ? btn('open', 'Open', 'Open the output here; it follows the job while it runs') : '', btn('files', 'Files', 'The files of this job: open or save them')];
        if (ACTIVE.indexOf(j.state) >= 0) acts.push(btn('cancel', 'Cancel'));
        else acts.push(btn('again', 'Again', 'Run it again with the same files'), btn('delete', isArmed ? 'Sure?' : 'Delete', 'Delete the job and its folder on the server'));
        const msg = j.message ? ` title="${esc(j.message)}"` : '';
        return `<tr class="${stale ? 'dim' : ''}"><td class="jname" title="${esc(j.name)} (${esc(j.id)})">${esc(j.name)}</td><td>${esc(label)}${j.gpu ? ' · GPU' : ''}</td>` +
          `<td><span class="pill ${PILL[j.state] || ''}"${msg}>${STATE_TEXT[j.state] || esc(j.state)}</span></td>` +
          `<td class="jprog" title="${esc(progressTitle(j))}">${esc(progressText(j))}</td><td title="${esc(tip)}">${esc(time)}</td><td class="jacts">${acts.join('')}</td></tr>`;
      }).join('');
      const empty = document.querySelector('#dlg-form [data-j="empty"]');
      if (empty) empty.classList.toggle('hidden', L.jobs.length > 0);
    }
    async function act(srv, a, id) {
      const L = lists[srv.id], job = L && L.jobs.find(j => j.id === id);
      if (!job) return;
      try {
        if (a === 'log') return logDialog(srv, job);
        if (a === 'files') return filesDialog(srv, job);
        if (a === 'open') return openOutput(srv, job);
        if (a === 'cancel') { await call(srv, `/jobs/${enc(id)}/cancel`, { method: 'POST', json: {} }); toast(`Cancelling “${job.name}”…`); }
        if (a === 'again') { await call(srv, `/jobs/${enc(id)}/rerun`, { method: 'POST', json: {} }); toast(`“${job.name}” is queued again.`); }
        if (a === 'delete') {
          if (!(armed && armed.id === id && Date.now() < armed.until)) { armed = { id, until: Date.now() + 4000 }; renderRows(srv, L); return; }
          armed = null;
          await call(srv, `/jobs/${enc(id)}`, { method: 'DELETE' });
          toast(`“${job.name}” deleted on ${srv.name}.`);
        }
        refresh(srv);
      } catch (e) { toast(e.message, true); }
    }

    // ---------------------------------------------------------------- log, files
    function logDialog(srv, job) {
      const names = [...new Set([job.output, 'job.log', job.input].filter(Boolean))];
      const body = `<div data-jobs-view="log" class="jobs-log">
        <div class="jobs-head"><select data-l="file">${names.map(n => `<option>${esc(n)}</option>`).join('')}</select><span class="note" data-l="status"></span></div>
        <textarea data-l="text" readonly spellcheck="false"></textarea></div>`;
      let timer = 0, finished = FINISHED.indexOf(job.state) >= 0;
      const load = async form => {
        const name = $('[data-l="file"]', form).value, ta = $('[data-l="text"]', form), st = $('[data-l="status"]', form);
        try {
          const j = finished ? job : await call(srv, `/jobs/${enc(job.id)}`);
          finished = FINISHED.indexOf(j.state) >= 0;
          st.textContent = `${STATE_TEXT[j.state] || j.state}${progressText(j) ? ' · ' + progressText(j) : ''}${finished ? '' : ' · updates as it grows'}`;
          st.classList.remove('err');
          const r = await call(srv, `${filePath(job.id, name)}?tail=65536`, { raw: true });
          if (!showing('log')) return;
          const atEnd = ta.scrollTop + ta.clientHeight >= ta.scrollHeight - 30;
          const text = new TextDecoder('utf-8').decode(r.bytes);
          ta.value = (r.size > r.bytes.byteLength ? '… (the last ' + fmtBytes(r.bytes.byteLength) + ' of ' + fmtBytes(r.size) + ')\n' : '') + text;
          if (atEnd) ta.scrollTop = ta.scrollHeight;
        } catch (e) {
          if (!showing('log')) return;
          if (e.status === 404) ta.value = name + ' is not there (yet).';
          else { st.textContent = e.message; st.classList.add('err'); }
        }
      };
      dialog(`Log of “${esc(job.name)}” on ${esc(srv.name)}`, body, [
        { label: 'Back', onClick: () => { clearInterval(timer); open(); return true; } },
        { label: 'Close', primary: true, onClick: () => { clearInterval(timer); return false; } }
      ], form => {
        form.closest('dialog').classList.add('wide');
        $('[data-l="file"]', form).addEventListener('change', () => load(form));
        load(form);
        timer = setInterval(() => { if (!showing('log')) clearInterval(timer); else if (!finished) load(form); }, TIMING.log);
      });
    }
    async function filesDialog(srv, job) {
      let full, info;
      try { [full, info] = await Promise.all([call(srv, `/jobs/${enc(job.id)}`), getInfo(srv).catch(() => null)]); } catch (e) { toast(e.message, true); return; }
      const files = full.files || [];
      const where = info ? `${info.jobs_dir}/${job.id}` : job.id;
      const body = `<div data-jobs-view="files" class="jobs-files-list">
        <table class="list jobs-table"><thead><tr><th>File</th><th>Size</th><th>Changed</th><th></th></tr></thead><tbody>${files.map((f, k) =>
          `<tr><td class="jname" title="${esc(f.name)}">${esc(f.name)}</td><td>${esc(fmtBytes(f.size))}</td><td>${esc(new Date(f.mtime * 1000).toLocaleString())}</td>` +
          `<td class="jacts"><button type="button" class="btn small" data-f="open" data-k="${k}">Open</button><button type="button" class="btn small" data-f="save" data-k="${k}">Save</button></td></tr>`).join('')}</tbody></table>
        <p class="note">On ${esc(srv.name)}: <code>${esc(where)}</code>. Open a topology (prmtop, psf, gro…) before its trajectory; large trajectories are read from the server in slices.</p></div>`;
      dialog(`Files of “${esc(job.name)}”`, body, [
        { label: 'Copy folder path', cls: 'lead', onClick: () => { api.copyText(where, 'Folder path copied'); return true; } },
        { label: 'Back', onClick: () => { open(); return true; } },
        { label: 'Close', primary: true }
      ], form => {
        form.closest('dialog').classList.add('wide');
        $('tbody', form).addEventListener('click', async e => {
          const b = e.target.closest('button[data-f]');
          if (!b) return;
          const f = files[+b.dataset.k];
          if (b.dataset.f === 'open') { closeDialog(); await api.openFiles([remoteSource(srv, job.id, f.name, f.size)]); return; }
          if (f.size > SAVE_MAX) { toast(`${f.name} is ${fmtBytes(f.size)}: copy it with scp or rsync from ${srv.name} (${where}/${f.name}).`, true); return; }
          b.disabled = true;
          try {
            const parts = [];
            let off = 0;
            for (;;) {
              const r = await call(srv, `${filePath(job.id, f.name)}?offset=${off}&max=${READ_PIECE}`, { raw: true, timeout: 180000 });
              if (r.bytes.byteLength) { parts.push(r.bytes); off += r.bytes.byteLength; }
              api.status(`Downloading ${f.name}: ${r.size ? Math.round(100 * off / r.size) : 100} %`);
              if (!r.bytes.byteLength || off >= r.size) break;
            }
            await api.saveFile(f.name, new Blob(parts));
          } catch (err) { toast(err.message, true); } finally { b.disabled = false; }
        });
      });
    }

    // ---------------------------------------------------------------- outputs followed live
    function stopWatch(w) { clearInterval(w.timer); const k = watches.indexOf(w); if (k >= 0) watches.splice(k, 1); }
    async function openOutput(srv, job) {
      const old = watches.find(w => w.srv.id === srv.id && w.jobId === job.id);
      if (old && old.d && api.state.docs.indexOf(old.d) >= 0) { closeDialog(); api.activate(old.d); return; }
      if (old) stopWatch(old);
      const size = job.output_size || 0, fin = FINISHED.indexOf(job.state) >= 0;
      closeDialog();
      if (size > LIVE_MAX) {
        await api.openFiles([remoteSource(srv, job.id, job.output, size)]);
        if (!fin) toast(`${job.output} is too large to follow live: open it again later for the newest steps.`);
        return;
      }
      const w = { srv, jobId: job.id, name: job.output, dec: new TextDecoder('utf-8'), text: '', size: 0, d: null, frames: -1, timer: 0, busy: false, finished: fin };
      watches.push(w);
      w.busy = true;
      try { await pull(w); } catch (e) { toast(e.message, true); stopWatch(w); return; } finally { w.busy = false; }
      if (w.finished) stopWatch(w);
      else {
        w.timer = setInterval(() => tick(w), TIMING.live);
        if (w.d) toast(`${w.name} follows the job on ${srv.name}: new steps appear here as it runs.`);
        else toast(`${w.name} has no geometry yet: it opens here as soon as it has one.`);
      }
    }
    /** Read what was added to the output and show it (the document opens with the first geometry). */
    async function pull(w) {
      for (;;) {
        const r = await call(w.srv, `${filePath(w.jobId, w.name)}?offset=${w.size}&max=${READ_PIECE}`, { raw: true, timeout: 120000 });
        if (r.bytes.byteLength) { w.text += w.dec.decode(r.bytes, { stream: true }); w.size += r.bytes.byteLength; }
        if (!r.bytes.byteLength || w.size >= r.size) break;
      }
      if (w.finished) w.text += w.dec.decode();
      if (w.size > LIVE_MAX) { stopWatch(w); toast(`${w.name} grew past ${fmtBytes(LIVE_MAX)}: it no longer follows the job; open it again from Jobs when it ends.`); }
      // while the job runs, only whole lines are read (the last one may be half written)
      const text = w.finished ? w.text : w.text.slice(0, w.text.lastIndexOf('\n') + 1);
      let data;
      try { data = BM.parseFile(w.name, text); }
      catch (e) { if (w.finished && !w.d) toast(`${w.name} could not be read: ${e.message}`, true); return; }
      const n = data.frames.length;
      if (!w.d) { w.d = api.openData(w.name, data); w.frames = n; return; }
      if (n !== w.frames || w.finished) { api.replaceData(w.d, data, true); w.frames = n; }
    }
    async function tick(w) {
      if (w.busy) return;
      if (w.d && api.state.docs.indexOf(w.d) < 0) return stopWatch(w);            // its document was closed
      if (w.d && w.d.undo && w.d.undo.length) { stopWatch(w); toast(`${w.name} was edited here: it no longer follows the job.`); return; }
      w.busy = true;
      try {
        const j = await call(w.srv, `/jobs/${enc(w.jobId)}`);
        const fin = FINISHED.indexOf(j.state) >= 0;
        if (fin) w.finished = true;
        if ((j.output_size || 0) > w.size || fin) await pull(w);
        if (fin) {
          stopWatch(w);
          toast(`${w.name}: the job ${j.state === 'done' ? 'finished' : j.state === 'failed' ? 'failed' : 'was ' + j.state} on ${w.srv.name}.`, j.state !== 'done' && j.state !== 'cancelled');
        }
      } catch (e) {
        if (e.status === 404) stopWatch(w);                                          // the job was deleted
        else api.status(e.message);
      } finally { w.busy = false; }
    }

    // ---------------------------------------------------------------- a new job
    /** pre: {program, name, inputName, text, threads} (the calculation dialog's input); the QM/MM and metal-site
     *  helpers add {commands (text), files: [{name, text | blob}], prep: [command lines before the input], uses: [program ids]} */
    async function newJob(pre) {
      pre = pre || {};
      const srv = current();
      if (!srv) return serversDialog('');
      let info;
      try { info = await getInfo(srv, true); } catch (e) { toast(e.message, true); return; }
      const progs = Object.keys(info.programs || {}).map(id => Object.assign({ id }, info.programs[id]));
      const start = progs.find(p => p.ready && p.id === pre.program) || progs.find(p => p.ready);
      if (!start) { toast(`No program is ready on ${srv.name}: see the settings of its jobs server (config.json).`, true); return; }
      const files = [];
      for (const f of pre.files || []) {
        const blob = f.blob || new Blob([f.text || ''], { type: 'text/plain' });
        files.push(typeof File === 'function' ? new File([blob], f.name) : Object.assign(blob, { name: f.name }));
      }
      const prep = (pre.prep || []).slice(), uses = (pre.uses || []).slice();
      const feats = info.features || [], missing = (prep.length && feats.indexOf('prep') < 0) || (uses.length && feats.indexOf('uses') < 0) ||
        String(pre.commands || '').split('\n').some(l => /^\s*bm-/.test(l) && feats.indexOf(l.trim().split(/\s+/)[0]) < 0);
      const label = id => (info.programs && info.programs[id] && info.programs[id].label) || id;
      const extra = [prep.length ? `First: <code>${prep.map(esc).join('</code>, <code>')}</code>.` : '',
        uses.length ? `With the setup of ${uses.map(u => esc(label(u))).join(' and ')} on ${esc(srv.name)} (${uses.map(u => esc(label(u))).join(' and ')} must be ready there).` : '',
        missing ? `<b>The jobs server on ${esc(srv.name)} is version ${esc(info.version || '?')}: this job needs 1.2 or newer. Update it (extensions/jobs-server: bash install.sh) and try again.</b>` : ''].filter(Boolean).join(' ');
      let threadsSet = !!pre.threads, gpuSet = false, sending = false;
      const body = `<div data-jobs-view="new" class="jobs-new">
        <div class="two"><label class="field"><span>Program</span><select data-n="program">${progs.map(p =>
          `<option value="${esc(p.id)}" ${p.id === start.id ? 'selected' : ''} ${p.ready ? '' : 'disabled'} title="${esc(p.ready ? '' : p.problem || '')}">${esc(p.label)}${p.ready ? '' : ' (not set up)'}</option>`).join('')}</select></label>
          <label class="field"><span>Job name</span><input type="text" data-n="name" spellcheck="false" value="${esc(pre.name || '')}" placeholder="a name for the list"></label></div>
        <div data-n-row="input" class="crow">
          <div class="field cw"><span>Input file</span><span class="inline"><input type="text" data-n="iname" class="grow" spellcheck="false" value="${esc(pre.inputName || '')}"><button type="button" class="btn small" data-n="pick-input">Open file…</button></span></div>
          <textarea data-n="input" spellcheck="false" placeholder="The input: paste it, open a file, or use Export → Calculation input… → Run on ${esc(srv.name)}…"></textarea>
        </div>
        <div data-n-row="commands" class="crow">
          <textarea data-n="commands" class="jobs-cmds" spellcheck="false"></textarea>
          <p class="note" data-n="cmdnote"></p>
        </div>
        ${extra ? `<p class="note ${missing ? 'err' : ''}" data-n="extra">${extra}</p>` : ''}
        <div class="field cw"><span>Other files</span><span class="inline"><button type="button" class="btn small" data-n="pick-files">Add files…</button><span class="note" data-n="sum">none</span></span></div>
        <div data-n="files" class="jobs-filelist"></div>
        <div class="two"><label class="field"><span>Threads</span><input type="number" data-n="threads" min="1" max="4096" step="1" value="${Math.max(1, pre.threads || 1)}"></label>
          <label class="field"><span>GPU</span><span class="inline"><input type="checkbox" data-n="gpu" ${info.gpus ? '' : 'disabled'}> ${info.gpus ? 'one GPU of the server (GPU jobs take turns)' : 'this server has no GPU set up'}</span></label></div>
        ${info.telegram && info.telegram.enabled ? `<label class="field"><span>Telegram</span><select data-n="notify" title="Messages about this job in the server's Telegram chat">
          <option value="">As set on the server: ${esc((NOTIFY[info.telegram.level] || info.telegram.level).toLowerCase())}</option>${Object.keys(NOTIFY).map(k => `<option value="${k}">${NOTIFY[k]}</option>`).join('')}</select></label>` : ''}
        <p class="note" data-n="note">Jobs run on ${esc(srv.name)} in the order they arrive, as CPU threads and GPUs free up; they go on while this app is closed.</p>
        <input type="file" data-n="file-input" class="hidden"><input type="file" data-n="files-input" multiple class="hidden">
      </div>`;
      const N = (form, k) => $(`[data-n="${k}"]`, form);
      const prog = form => progs.find(p => p.id === N(form, 'program').value) || start;
      const note = (form, text, err) => { const n = N(form, 'note'); n.textContent = text; n.classList.toggle('err', !!err); };
      const fixExt = (form, p) => {
        const box = N(form, 'iname'), exts = p.input || [];
        if (!exts.length) return;
        let v = box.value.trim() || (N(form, 'name').value.trim().replace(/[^A-Za-z0-9._+-]+/g, '_').replace(/^[^A-Za-z0-9]+/, '') || 'job') + exts[0];
        if (!exts.some(x => v.toLowerCase().endsWith(x))) v = v.replace(/\.[^.]*$/, '') + exts[0];
        box.value = v;
      };
      const setProgram = form => {
        const p = prog(form), input = p.kind === 'input';
        $('[data-n-row="input"]', form).classList.toggle('hidden', !input);
        $('[data-n-row="commands"]', form).classList.toggle('hidden', input);
        if (input) fixExt(form, p);
        else {
          const exes = p.executables || [];
          N(form, 'commands').placeholder = EXAMPLES[p.id] || (exes[0] ? exes[0] + ' …' : '');
          N(form, 'cmdnote').textContent = `One command per line, run in the job's folder one after another, as on a command line but without shell syntax (; | > $ …). ${p.label} runs ${exes.join(', ') || 'nothing yet'} here; “mpirun -np N program …” works too.`;
        }
        autoGpu(form);
      };
      const autoGpu = form => {
        if (gpuSet || !info.gpus) return;
        const p = prog(form), cmds = N(form, 'commands').value;
        N(form, 'gpu').checked = p.kind === 'commands' && /\.cuda\b|\bpmemd\.hip\b|\bmdrun\b/.test(cmds);
      };
      const autoThreads = form => {
        if (threadsSet) return;
        const n = threadsOf(N(form, 'input').value);
        if (n) N(form, 'threads').value = n;
      };
      const renderFiles = form => {
        let total = 0;
        N(form, 'files').innerHTML = files.map((f, k) => { total += f.size; return `<span class="jobs-file">${esc(f.name)} <span class="note">${esc(fmtBytes(f.size))}</span><button type="button" class="btn small icon-only" data-rm="${k}" title="Leave it out">×</button></span>`; }).join('');
        N(form, 'sum').textContent = files.length ? `${files.length} file${files.length > 1 ? 's' : ''}, ${fmtBytes(total)}` : 'none';
      };
      const send = async form => {
        const p = prog(form), name = N(form, 'name').value.trim() || (p.kind === 'input' ? N(form, 'iname').value.replace(/\.[^.]*$/, '') : p.label + ' job');
        const req = { program: p.id, name, threads: Math.max(1, parseInt(N(form, 'threads').value, 10) || 1), gpu: !!N(form, 'gpu').checked, files: files.map(f => f.name) };
        if (p.kind === 'input') {
          fixExt(form, p);
          const text = N(form, 'input').value;
          if (!text.trim()) return note(form, 'The input is empty.', true);
          if (!NAME_RE.test(N(form, 'iname').value)) return note(form, 'The input file name can have letters, digits and . _ + - only.', true);
          req.input = { name: N(form, 'iname').value, text };
        } else {
          const lines = N(form, 'commands').value.split('\n').map(s => s.trim()).filter(s => s && s[0] !== '#');
          if (!lines.length) return note(form, 'Write the command lines to run.', true);
          const bad = lines.find(s => /[;&|`$<>\\]/.test(s));
          if (bad) return note(form, `“${bad}”: shell syntax (; & | \` $ < > \\) is not used here; write one command per line, without redirections.`, true);
          req.commands = lines;
        }
        const nt = N(form, 'notify');
        if (nt && nt.value) req.notify = nt.value;
        if (missing) return note(form, `Update the jobs server on ${srv.name} to version 1.2 or newer first (extensions/jobs-server: bash install.sh).`, true);
        if (prep.length && p.kind === 'input') req.prep = prep;
        if (uses.length) req.uses = uses.filter(u => u !== p.id);
        const badFile = files.find(f => !NAME_RE.test(f.name));
        if (badFile) return note(form, `Rename “${badFile.name}” first: file names can have letters, digits and . _ + - only.`, true);
        sending = true;
        const btn = $('[data-dbtn="1"]', form);
        if (btn) btn.disabled = true;
        try {
          note(form, 'Sending the job…');
          const job = await call(srv, '/jobs', { method: 'POST', json: req, timeout: 60000 });
          for (const f of files) {
            await upload(srv, job.id, f, (o, n) => { if (showing('new')) note(form, `Sending ${f.name}: ${Math.round(100 * o / n)} % (${fmtBytes(o)} of ${fmtBytes(n)})`); });
          }
          if (files.length) await call(srv, `/jobs/${enc(job.id)}/start`, { method: 'POST', json: {} });
          seen[srv.id] = Object.assign({}, seen[srv.id], { [job.id]: 'queued' }); saveSeen();
          toast(`“${name}” sent to ${srv.name}.`);
          if (showing('new')) open(); else poll();
        } catch (e) {
          if (showing('new')) note(form, e.message, true); else toast(e.message, true);
        } finally { sending = false; if (btn) btn.disabled = false; }
      };
      dialog(`New job on ${esc(srv.name)}`, body, [
        { label: 'Cancel', onClick: () => { if (sending) { toast('The job is still being sent; it goes on in the background.'); return false; } return false; } },
        { label: 'Send', primary: true, onClick: form => { if (!sending) send(form); return true; } }
      ], form => {
        form.closest('dialog').classList.add('wide');
        if (pre.text) N(form, 'input').value = pre.text;
        if (pre.commands) N(form, 'commands').value = pre.commands;
        setProgram(form);
        renderFiles(form);
        if (!pre.threads) autoThreads(form);
        N(form, 'program').addEventListener('change', () => setProgram(form));
        N(form, 'input').addEventListener('input', () => autoThreads(form));
        N(form, 'commands').addEventListener('input', () => autoGpu(form));
        N(form, 'threads').addEventListener('input', () => { threadsSet = true; });
        N(form, 'gpu').addEventListener('change', () => { gpuSet = true; });
        N(form, 'name').addEventListener('change', () => { if (!N(form, 'iname').value.trim()) fixExt(form, prog(form)); });
        N(form, 'pick-input').addEventListener('click', () => N(form, 'file-input').click());
        N(form, 'file-input').addEventListener('change', async e => {
          const f = e.target.files && e.target.files[0];
          if (!f) return;
          if (f.size > (8 << 20)) { note(form, `${f.name} is ${fmtBytes(f.size)}: inputs are small text files (add big files under Other files).`, true); return; }
          N(form, 'input').value = await f.text();
          N(form, 'iname').value = f.name;
          if (!N(form, 'name').value.trim()) N(form, 'name').value = f.name.replace(/\.[^.]*$/, '');
          const ext = (f.name.match(/\.[^.]+$/) || [''])[0].toLowerCase(), match = progs.find(p => p.ready && (p.input || []).indexOf(ext) >= 0);
          if (match && match.id !== prog(form).id) { N(form, 'program').value = match.id; setProgram(form); }
          fixExt(form, prog(form));
          autoThreads(form);
          e.target.value = '';
        });
        N(form, 'pick-files').addEventListener('click', () => N(form, 'files-input').click());
        N(form, 'files-input').addEventListener('change', e => {
          for (const f of Array.from(e.target.files || [])) {
            const k = files.findIndex(x => x.name === f.name);
            if (k >= 0) files[k] = f; else files.push(f);
          }
          e.target.value = '';
          renderFiles(form);
        });
        N(form, 'files').addEventListener('click', e => { const b = e.target.closest('[data-rm]'); if (b) { files.splice(+b.dataset.rm, 1); renderFiles(form); } });
      });
    }

    if (cfg.servers.length) { setTimeout(poll, 4000); startPolling(); }
    return {
      open, newJob, poll,
      hasServer: () => cfg.servers.length > 0,
      serverName: () => (current() || {}).name || '',
      watching: () => watches.map(w => ({ server: w.srv.name, job: w.jobId, name: w.name, size: w.size, frames: w.frames, open: !!w.d }))
    };
  }

  BM.jobsUI = { create, threadsOf, progressText, normalizeUrl, fmtBytes, fmtDur, API, TIMING };
})(typeof window !== 'undefined' ? (window.BM = window.BM || {}) : (globalThis.BM = globalThis.BM || {}));
