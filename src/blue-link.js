/* Blue link: what the Blue suite's apps send each other (BlueMolecule, BlueMolPlot, BlueMolDraft).
 *
 *   A link is a small JSON file, one per hand-over, with the extension of the app that should open it:
 *   .bmollink (BlueMolecule), .bplotlink (BlueMolPlot), .bdraftlink (BlueMolDraft). "Send to …" writes it and the
 *   desktop app opens it in the other app (BM/BP/BD.native.sendLink); without the desktop app it is saved, to be
 *   opened there with File → Open. The same file, the same code, in all three apps (docs/blue-link.md).
 *
 *   {
 *     "format": "blue-link", "version": 1,
 *     "from": { "app": "BlueMolecule", "version": "2.8.0" }, "to": "bluemolplot",
 *     "title": "IR spectrum of water.out", "created": "2026-12-27T03:00:00.000Z",
 *     "items": [
 *       { "type": "table", "name": "IR spectrum", "comments": "…",
 *         "columns": [ { "name": "Wavenumber", "units": "cm⁻¹", "role": "X", "values": [ … ] },
 *                      { "name": "Intensity", "units": "km/mol", "role": "Y", "values": [ … ] } ],
 *         "graph": { "title": "…", "series": [ { "x": 0, "y": 1, "name": "…", "type": "line" } ],
 *                    "x": { "title": "…", "reverse": true }, "y": { "title": "…" } } },
 *       { "type": "molecule", "name": "water", "smiles": "O", "format": "mol", "data": "…molfile…" }
 *     ]
 *   }
 *
 *   A table's graph uses its own columns (x, y: column indices); "type" is a BlueMolPlot plot type (line, scatter,
 *   stem, column…). A molecule has "smiles", a structure ("format" mol, sdf, xyz, pdb or cml with its text in
 *   "data"), or both. Newer versions only add fields: an app reads what it knows and says what it left out.
 *
 *   BlueLink.make(from, to, title, items) -> link;  BlueLink.stringify(link) -> text;  BlueLink.parse(text) -> link
 *   BlueLink.table(name, columns, graph, comments), BlueLink.molecule(name, fields)
 *   BlueLink.fileName(link) -> 'title.bplotlink';  BlueLink.isLink(name, text);  BlueLink.APPS
 *
 * Original code. No DOM, no dependencies: it runs in the three apps and in Node (tests).
 */
(function (root) {
  'use strict';
  const FORMAT = 'blue-link', VERSION = 1;
  const APPS = {
    bluemolecule: { name: 'BlueMolecule', ext: 'bmollink', takes: ['molecule'] },
    bluemolplot: { name: 'BlueMolPlot', ext: 'bplotlink', takes: ['table'] },
    bluemoldraft: { name: 'BlueMolDraft', ext: 'bdraftlink', takes: ['molecule'] }
  };
  const TYPES = ['table', 'molecule'];
  const MOL_FORMATS = ['mol', 'sdf', 'xyz', 'pdb', 'cml'];
  const MAX_TEXT = 64 << 20;          // a link is a hand-over, not an archive
  const MAX_ITEMS = 200, MAX_COLUMNS = 500, MAX_VALUES = 5e6;

  function fail(msg) { throw new Error('This Blue link ' + msg); }
  const str = (v, max) => (typeof v === 'string' ? v : v == null ? '' : String(v)).slice(0, max || 500);
  const appKey = a => { const k = String(a || '').toLowerCase().replace(/[^a-z]/g, ''); return APPS[k] ? k : null; };

  /** A table: columns [{name, units, role ('X', 'Y', 'yErr', 'xErr', 'label'), values}], an optional graph. */
  function table(name, columns, graph, comments) {
    const t = { type: 'table', name: str(name, 200), columns: (columns || []).map(c => ({ name: str(c.name, 200), units: str(c.units, 100), role: c.role || 'Y', values: Array.from(c.values || []) })) };
    if (comments) t.comments = str(comments, 4000);
    if (graph) t.graph = graph;
    return t;
  }
  /** A molecule: {smiles, format, data, charge, multiplicity, source} (at least smiles or format + data). */
  function molecule(name, f) {
    f = f || {};
    const m = { type: 'molecule', name: str(name, 200) || 'molecule' };
    if (f.smiles) m.smiles = str(f.smiles, 100000);
    if (f.format && f.data) { m.format = f.format; m.data = String(f.data); }
    for (const k of ['charge', 'multiplicity']) if (Number.isInteger(f[k])) m[k] = f[k];
    if (f.source) m.source = str(f.source, 300);
    return m;
  }
  function make(from, to, title, items) {
    const k = appKey(to);
    if (!k) throw new Error('Unknown Blue app: ' + to);
    return { format: FORMAT, version: VERSION, from: { app: str(from && from.app, 40), version: str(from && from.version, 40) }, to: k,
      title: str(title, 300), created: new Date().toISOString(), items: items || [] };
  }
  const stringify = link => JSON.stringify(link);
  /** 'IR spectrum of water.bplotlink': the title as a file name, with the extension of the app it goes to. */
  function fileName(link) {
    const base = str(link.title, 80).replace(/[^A-Za-z0-9._+-]+/g, '_').replace(/^[._]+|[._]+$/g, '') || 'blue-link';
    return base + '.' + APPS[link.to].ext;
  }
  /** Whether a file is a Blue link: by its extension, or by its first characters. */
  function isLink(name, text) {
    if (/\.(bmollink|bplotlink|bdraftlink)$/i.test(String(name || ''))) return true;
    const head = String(text || '').slice(0, 300);
    return /^\s*\{/.test(head) && /"format"\s*:\s*"blue-link"/.test(head);
  }
  /** The link in a file, checked: what an app may rely on is there and of the right kind; anything else is dropped
   *  with a note in link.warnings. */
  function parse(text) {
    text = String(text || '');
    if (text.length > MAX_TEXT) fail('is larger than 64 MB.');
    let o;
    try { o = JSON.parse(text.replace(/^\uFEFF/, '')); } catch (e) { fail('could not be read (it is not JSON): ' + e.message); }
    if (!o || o.format !== FORMAT) fail('is not one: it has no "format": "blue-link".');
    if (!(o.version >= 1)) fail('has no version.');
    if (o.version > VERSION) fail('was written by a newer app (version ' + o.version + '): update this app to read it.');
    if (!Array.isArray(o.items) || !o.items.length) fail('holds nothing.');
    const warnings = [], items = [];
    for (const it of o.items.slice(0, MAX_ITEMS)) {
      if (!it || TYPES.indexOf(it.type) < 0) { warnings.push('an item of type "' + str(it && it.type, 40) + '" was left out'); continue; }
      if (it.type === 'table') {
        const cols = (Array.isArray(it.columns) ? it.columns : []).slice(0, MAX_COLUMNS).filter(c => c && Array.isArray(c.values) && c.values.length <= MAX_VALUES);
        if (!cols.length) { warnings.push('the table "' + str(it.name, 80) + '" has no columns'); continue; }
        const t = table(it.name, cols.map(c => ({ name: c.name, units: c.units, role: ['X', 'Y', 'yErr', 'xErr', 'label'].indexOf(c.role) >= 0 ? c.role : 'Y',
          values: c.values.map(v => (typeof v === 'number' || typeof v === 'string' || v === null ? v : String(v))) })), null, it.comments);
        if (it.graph && typeof it.graph === 'object') {
          const n = t.columns.length, ok = i => Number.isInteger(i) && i >= 0 && i < n;
          const series = (Array.isArray(it.graph.series) ? it.graph.series : []).filter(s => s && ok(s.y) && (s.x === undefined || ok(s.x)))
            .map(s => { const o2 = { y: s.y, name: str(s.name, 200), type: /^[a-z0-9]{1,20}$/.test(s.type || '') ? s.type : 'line' }; if (s.x !== undefined) o2.x = s.x; if (ok(s.yErr)) o2.yErr = s.yErr; if (s.axis === 'y2') o2.axis = 'y2'; if (/^#[0-9a-f]{3,8}$/i.test(s.color || '')) o2.color = s.color; return o2; });
          const axis = a => { if (!a || typeof a !== 'object') return undefined; const r = {}; if (a.title !== undefined) r.title = str(a.title, 200); if (a.reverse) r.reverse = true; if (['linear', 'log10'].indexOf(a.scale) >= 0) r.scale = a.scale; if (isFinite(a.min) && isFinite(a.max) && a.max > a.min) { r.min = +a.min; r.max = +a.max; } return r; };
          if (series.length) t.graph = { title: str(it.graph.title, 200), series, x: axis(it.graph.x), y: axis(it.graph.y), y2: axis(it.graph.y2), legend: it.graph.legend === false ? false : undefined };
        }
        items.push(t);
      } else {
        const fmt = MOL_FORMATS.indexOf(it.format) >= 0 && typeof it.data === 'string' ? it.format : null;
        if (!it.smiles && !fmt) { warnings.push('the molecule "' + str(it.name, 80) + '" has no structure'); continue; }
        items.push(molecule(it.name, { smiles: typeof it.smiles === 'string' ? it.smiles : '', format: fmt, data: fmt ? it.data : '', charge: it.charge, multiplicity: it.multiplicity, source: it.source }));
      }
    }
    if (!items.length) fail('holds nothing this app can read' + (warnings.length ? ' (' + warnings.join('; ') + ')' : '') + '.');
    const from = o.from && typeof o.from === 'object' ? { app: str(o.from.app, 40), version: str(o.from.version, 40) } : { app: '', version: '' };
    return { format: FORMAT, version: o.version, from, to: appKey(o.to), title: str(o.title, 300), created: str(o.created, 40), items, warnings };
  }
  /** Columns of numbers from a CSV text (a plot's data export): comment lines (#) skipped, the header names them. */
  function csvColumns(csv) {
    const lines = String(csv || '').split(/\r?\n/).filter(l => l.trim() && !/^\s*#/.test(l));
    if (lines.length < 2) return [];
    const split = l => { const out = []; let cur = '', q = false; for (const ch of l) { if (ch === '"') q = !q; else if (ch === ',' && !q) { out.push(cur); cur = ''; } else cur += ch; } out.push(cur); return out.map(s => s.trim()); };
    const head = split(lines[0]);
    const rows = lines.slice(1).map(split);
    return head.map((h, k) => {
      const vals = rows.map(r => r[k] === undefined || r[k] === '' ? null : (isFinite(+r[k]) ? +r[k] : r[k]));
      const m = /^(.*?)[_ ]?\(([^()]*)\)$/.exec(h) || /^(.*?)_(hartree|ppm|eV|kcal_mol|kJ_mol|cm_1|nm|km_mol|ps|ns|K|A|Å)$/.exec(h);
      return { name: (m ? m[1] : h).replace(/_/g, ' '), units: m ? m[2].replace(/_/g, ' ') : '', role: k === 0 ? 'X' : 'Y', values: vals };
    });
  }

  root.BlueLink = { FORMAT, VERSION, APPS, make, table, molecule, stringify, parse, fileName, isLink, csvColumns };
})(typeof window !== 'undefined' ? window : globalThis);
