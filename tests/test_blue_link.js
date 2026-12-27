// Checks of the Blue link (src/blue-link.js): what the Blue suite's apps send each other. The same test is in
// BlueMolecule, BlueMolPlot and BlueMolDraft, next to the same src/blue-link.js.
// Usage: node tests/test_blue_link.js
'use strict';
const path = require('path');
require(path.join(__dirname, '..', 'src', 'blue-link.js'));
const L = globalThis.BlueLink;

let passed = 0, failed = 0;
const check = (cond, msg) => { if (cond) passed++; else { failed++; console.log('  FAIL:', msg); } };
const throws = (fn, re, msg) => { try { fn(); check(false, msg + ' (no error)'); } catch (e) { check(re.test(e.message), msg + ': ' + e.message); } };

// ---------------------------------------------------------------- making and reading back
const graph = { title: 'IR', series: [{ x: 0, y: 1, name: 'curve', type: 'line' }, { x: 2, y: 3, name: 'sticks', type: 'stem' }], x: { title: 'Wavenumber (cm⁻¹)', reverse: true }, y: { title: 'Absorbance' } };
const t = L.table('IR spectrum', [
  { name: 'Wavenumber', units: 'cm⁻¹', role: 'X', values: [4000, 3000, 2000] }, { name: 'Absorbance', values: [0, 0.5, 1] },
  { name: 'Wavenumber', units: 'cm⁻¹', role: 'X', values: [1600] }, { name: 'Intensity', units: 'km/mol', values: [71.2] }], graph, 'From water.log');
const m = L.molecule('water', { smiles: 'O', format: 'mol', data: 'water\n\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 O   0  0\nM  END\n', charge: 0, multiplicity: 1, source: 'water.log' });
const link = L.make({ app: 'BlueMolecule', version: '2.8.0' }, 'bluemolplot', 'IR spectrum of water.log', [t, m]);
check(link.format === 'blue-link' && link.version === 1 && link.to === 'bluemolplot' && link.from.app === 'BlueMolecule' && /^\d{4}-\d\d-\d\dT/.test(link.created), 'a link names its format, version, sender, receiver and time');
check(L.fileName(link) === 'IR_spectrum_of_water.log.bplotlink', 'its file name is its title, with the receiver\'s extension: ' + L.fileName(link));
check(L.fileName(L.make({ app: 'X' }, 'BlueMolDraft', '', [m])) === 'blue-link.bdraftlink', 'an untitled link to BlueMolDraft: ' + L.fileName(L.make({ app: 'X' }, 'BlueMolDraft', '', [m])));
const back = L.parse(L.stringify(link));
check(back.items.length === 2 && back.warnings.length === 0, 'it reads back whole');
const tb = back.items[0];
check(tb.type === 'table' && tb.columns.length === 4 && tb.columns[0].role === 'X' && tb.columns[1].role === 'Y' && tb.columns[3].values[0] === 71.2 && tb.columns[0].units === 'cm⁻¹', 'the table keeps its columns, roles, units and values');
check(tb.graph && tb.graph.series.length === 2 && tb.graph.series[1].type === 'stem' && tb.graph.x.reverse === true && tb.graph.x.title === 'Wavenumber (cm⁻¹)', 'and its graph (series, types, a reversed axis)');
const mb = back.items[1];
check(mb.type === 'molecule' && mb.smiles === 'O' && mb.format === 'mol' && /M {2}END/.test(mb.data) && mb.charge === 0 && mb.multiplicity === 1 && mb.source === 'water.log', 'the molecule keeps its SMILES, structure, charge and multiplicity');

// ---------------------------------------------------------------- what a reader can rely on
throws(() => L.parse('not json'), /not JSON/, 'text that is not JSON');
throws(() => L.parse('{"format":"other","version":1,"items":[]}'), /no "format": "blue-link"/, 'another format');
throws(() => L.parse('{"format":"blue-link","version":2,"items":[{}]}'), /newer app/, 'a newer version asks for an update');
throws(() => L.parse('{"format":"blue-link","version":1,"items":[]}'), /holds nothing/, 'an empty link');
throws(() => L.parse('{"format":"blue-link","version":1,"items":[{"type":"movie"}]}'), /nothing this app can read.*movie/, 'only unknown items');
let w = L.parse(JSON.stringify({ format: 'blue-link', version: 1, to: 'bluemolecule', items: [{ type: 'sound' }, { type: 'molecule', name: 'x' }, { type: 'molecule', name: 'ok', smiles: 'CC' }] }));
check(w.items.length === 1 && w.warnings.length === 2 && /sound/.test(w.warnings[0]) && /no structure/.test(w.warnings[1]), 'unknown items and empty molecules are left out, with notes: ' + w.warnings.join(' | '));
w = L.parse(JSON.stringify({ format: 'blue-link', version: 1, to: 'bluemolplot', items: [{ type: 'table', name: 't', columns: [{ name: 'a', values: [1, 2] }], graph: { series: [{ x: 0, y: 5 }, { y: 0, type: 'bad type!' }, { y: 0, color: 'red' }], x: { scale: 'weird', min: 3, max: 1 } } }] }));
const g2 = w.items[0].graph;
check(g2.series.length === 2 && g2.series[0].type === 'line' && g2.series[1].color === undefined && g2.x.scale === undefined && g2.x.min === undefined, 'a graph keeps only series of existing columns, known types, plain colours and sane axes: ' + JSON.stringify(g2));
w = L.parse(JSON.stringify({ format: 'blue-link', version: 1, items: [{ type: 'molecule', name: 'm', format: 'exe', data: 'MZ…', smiles: 'C' }] }));
check(w.items[0].format === undefined && w.items[0].smiles === 'C', 'an unknown structure format is dropped (the SMILES stays)');
w = L.parse(JSON.stringify({ format: 'blue-link', version: 1, items: [{ type: 'table', name: 'roles', columns: [{ name: 'a', role: 'evil', values: [1, {}] }] }] }));
check(w.items[0].columns[0].role === 'Y' && w.items[0].columns[0].values[1] === '[object Object]', 'unknown roles become Y; values are numbers, texts or empty');
check(L.parse('\uFEFF' + L.stringify(link)).items.length === 2, 'a byte-order mark is allowed');

// ---------------------------------------------------------------- recognising links; CSV columns
check(L.isLink('a.bplotlink') && L.isLink('B.BMOLLINK') && L.isLink('x.bdraftlink') && !L.isLink('a.json', '{"x":1}') && L.isLink('a.json', '{"format": "blue-link", "version": 1}'), 'links are known by extension or by their first characters');
check(L.APPS.bluemolplot.ext === 'bplotlink' && L.APPS.bluemolecule.ext === 'bmollink' && L.APPS.bluemoldraft.ext === 'bdraftlink', 'each app has its own extension');
throws(() => L.make({ app: 'x' }, 'excel', 't', []), /Unknown Blue app/, 'only Blue apps');
const cc = L.csvColumns('# BlueMolecule energy profile\ngeometry,energy_hartree,delta_kcal_mol\n1,-76.1,0\n2,-76.2,"−62.7"\n');
check(cc.length === 3 && cc[0].role === 'X' && cc[1].name === 'energy' && cc[1].units === 'hartree' && cc[2].units === 'kcal mol' && cc[1].values[1] === -76.2 && cc[2].values[1] === '−62.7',
  'CSV columns: comments skipped, units from the names, numbers read: ' + JSON.stringify(cc.map(c => [c.name, c.units])));

console.log('Blue link checks: ' + passed + ' passed, ' + failed + ' failed');
process.exit(failed ? 1 : 0);
