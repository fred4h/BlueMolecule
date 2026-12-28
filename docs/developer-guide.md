# Developer guide

BlueMolecule is plain JavaScript, HTML and CSS for the viewer, and Python standard library for the launcher and the
Linux window. The optional macOS app is a single Swift file, and the Windows launcher a single C# file. There are no
runtime dependencies, no framework and no
build step for development: open `src/index.html` in a browser and you are running the current source.

## Repository layout

```text
src/                 the viewer: index.html, style.css and 33 JavaScript modules
desktop/             the desktop program (Tauri 2): src-tauri/ with the Rust host, configuration, installers' files
.github/workflows/   cloud builds: desktop.yml (every push), release.yml (published releases)
launcher/            bluemolecule.py: command line, window selection, local server, Open Babel bridge
extensions/          companion programs run outside the app; jobs-server/: the job service of the Jobs window
native/linux/        Qt WebEngine window (bluemolecule_qt.py), install.sh / uninstall.sh, desktop file, MIME types
native/macos/        WKWebView app (BlueMolecule.swift), Info.plist, "Install BlueMolecule.command"
native/windows/      launcher (BlueMolecule.cs), install.ps1 / uninstall.ps1, "Install BlueMolecule.cmd"
native/icons/        app icons rendered from tools/icon.svg and BlueMolecule.ico (generated, kept in the repository)
tools/               build.py, the icon, fixture and example generators, docs_screenshots.js
tests/               test suites, run_all.py, fixtures/ (example files), synth.js (synthetic macromolecules)
docs/                this documentation; docs/images/ is produced by tools/docs_screenshots.js
dist/                build output (not in the repository; published as release assets)
```

## Architecture

Every module in `src/` is an immediately invoked function that adds its part to one global object, `BM`. The same
files load unchanged in the browser and in Node.js, which is how the tests run the readers, writers and chemistry
without a browser. `tools/build.py` inlines the scripts and the stylesheet into a single `dist/BlueMolecule.html`.

| Module | Role |
|---|---|
| `elements.js` | Element data: symbols, masses, covalent and van der Waals radii, colours |
| `bigfile.js` | Reading files of any size as line arrays: chunked decoding, gzip streams, memory guard (`BM.bigfile`) |
| `condense.js` | Condensed reading of huge Gaussian and ORCA outputs and XYZ trajectories: only the lines the readers use, geometries and normal modes as number arrays, the loading choices (`BM.condense`) |
| `parsers.js` | Format detection, the reader registry and the core readers: Gaussian, ORCA, XYZ, cube, Molden, fchk, MOL/SDF, PDB, GRO; ONIOM and QM/MM layers |
| `readers-qc.js` | GAMESS, NWChem, Q-Chem, Psi4, xtb, MOPAC, CP2K and Turbomole (`coord`, `gradient`) readers; GAMESS point groups |
| `readers-qc2.js` | Molpro, Dalton, Turbomole program-output and GAMESS punch-file readers (2.3), with the helpers of `readers-qc.js` |
| `readers-struct.js` | Crystal, materials and MD readers: CIF, mmCIF, Mol2, CML, CJSON, VASP, Quantum ESPRESSO, CASTEP, XSF, Amber (text and NetCDF), CHARMM, LAMMPS, TRR, XTC, DCD |
| `writers.js` | The save-format registry, the basic writers and the calculation-input writers for 10 programs |
| `writers-struct.js` | Structure, crystal and periodic-code writers for Save as |
| `geom.js` | Bonds, distances, angles, dihedrals, formula, editing helpers |
| `chem.js` | SMILES reading and writing, bond-order perception, valences and hydrogens, 3D structure generation |
| `ff.js` | The clean-up force field (`BM.ff`) |
| `templates.js` | The building library: molecules, groups, ligands, coordination geometries (`BM.templates`) |
| `symmetry.js` | Point-group detection, symmetry operations, symmetrization (`BM.sym`) |
| `crystal.js` | Crystal tools: lattice parameters, fractional coordinates, supercells, surface slabs from Miller indices, cell edits, boxes (`BM.crystal`) |
| `conformers.js` | Conformer search: rotatable bonds, torsion combinations relaxed with the clean-up force field, distinct conformers by RMSD (`BM.conformers`) |
| `fetchdb.js` | Downloads from PubChem (PUG REST: the 3D conformer as SDF, or the SMILES) and the RCSB PDB (mmCIF entries and assemblies): queries checked, time-outs, cancelling, progress, errors in plain words (`BM.fetchdb`). The app's dialog keeps the user's permission |
| `analysis.js` | Convergence series, RMSD (Kabsch), scan and IRC profiles, NMR sticks, MO levels (`BM.analysis`) |
| `isosurface.js` | Isosurfaces of volumetric data (surface nets) |
| `orbitals.js` | Orbitals and densities from the basis set and MO coefficients of fchk and Molden files: shells of any angular momentum, the overlap matrix (Obara–Saika), each program's normalisation convention found by orthonormality, the grid kernel run in Web Workers, Molden output (`BM.orbitals`) |
| `molsurf.js` | Molecular surfaces (van der Waals, solvent accessible, solvent excluded) as fields on a grid, the potential of point charges, volume interpolation and the potential's colours (`BM.molsurf`) |
| `spectrum.js` | Spectrum simulation and the plotting component (canvas and SVG) |
| `reps.js` | Selection language, residue classification, sugar identification, display rows and presets (`BM.reps`) |
| `cartoon.js` | Cartoon, trace, ring and SNFG geometry (`BM.cartoon`) |
| `imagex.js` | The image encoders of Save image: deflate/zlib, PNG, JPEG, WebP (lossless), TIFF, PDF, ICC profiles (`BM.imagex`) |
| `vibtools.js` | Normal-mode tools for transition states: minimum or saddle point from the frequencies, the two ends of a mode and their meshes, bonds that form and break, routes and keywords of forward and reverse optimisations (`BM.vibtools`) |
| `renderer.js` | The WebGL 2 renderer: instanced spheres and cylinders, per-atom styles, overlays, labels, picking; scene effects (materials, shadow map, ambient occlusion, outlines, depth of field, floor, gradient) and tiled image rendering |
| `examples.js` | Built-in examples (generated by `tools/make_examples.py`) |
| `native-bridge.js` | Talks to the host: macOS app, Linux Qt window, launcher or plain browser (`BM.native`) |
| `build-ui.js` | Build tools and the Build tab |
| `jobs.js` | The Jobs window: job servers (addresses and tokens in the settings), the jobs list, new jobs with uploads in pieces, logs, files read from the server in slices, outputs followed live, notices of jobs that ended (`BM.jobsUI`) |
| `blue-link.js` | The Blue link file shared with BlueMolPlot and BlueMolDraft (`BlueLink`; the same file in the three apps) |
| `qmmm-build.js` | QM/MM inputs: a full Amber prmtop reader, the QM region (cut bonds, link atoms, charge, active atoms), the Gaussian ONIOM, ORCA QM/MM and sander writers, rst7 and .zip (`BM.qmmm`) |
| `metal-site.js` | MCPB.py helper: metal sites and their ligands, residue forms, the PDB, ion and ligand files, the MCPB.py input and the commands (`BM.metalSite`) |
| `md-tools-ui.js` | The QM/MM input and metal-site dialogs (`BM.mdToolsUI`) |
| `app.js` | The application: documents, panels, plots, dialogs, menus, preferences (`BM.app`) |

The readers, writers, chemistry, selection, analysis and normal-mode modules contain no DOM code, so they can be tested in Node.

## The data model

A reader returns a **Dataset**. Lengths are in Å, energies in Hartree, dipoles in Debye and frequencies in cm⁻¹.
The full shape is documented at `newDataset()` and `newFrame()` in `src/parsers.js`. In outline:

```js
{
  format, program, title,
  meta: { route, keywords, method, basis, charge, multiplicity, jobTypes, normalTermination, solvent, qmmm, … },
  frames: [{ Z, xyz /* Float64Array(3N) */, energy, energies /* named components */, label, converged,
             opt /* maxForce, rmsForce, maxDisp, rmsDisp, energyChange, gradNorm + …Thr, …Conv */,
             atomNames, resNames, resIds, scan, irc }],
  vibrations,      // { freqs, modes, ir, raman, sym, … }
  excitedStates,   // [{ index, energyEV, wavelengthNM, f, R, label, transitions: [{ from, to, coeff }], s2 }]
  charges,         // { Mulliken: [...], Hirshfeld: [...], … }
  orbitals, thermo, dipole, cell, volumes, nmr, jobs, optSteps, ircPath,
  basis,           // fchk, Molden: { source, shells: [{ atom, center (Bohr), l, pure, exps, coefs }], nbf }
  mos,             // fchk, Molden: { restricted, alpha: { energies, occupations, symmetries, coeffs }, beta }
  layers,          // QM/MM and ONIOM: { scheme, atomLayer, frozen, active, linkAtoms, mmTypes, mmCharges, labels,
                   //   source: 'input' | 'checkpoint' | 'population' | 'rebuilt' | 'document' | null,
                   //   population: {how: 'charges' | 'changed', qm, mid, links, tables}, rebuilt: {qm, links}, from }
                   //   atomLayer null = not listed in the file (BM.oniomLayersFromPopulation reads it from Gaussian's
                   //   sub-calculation Mulliken charges, BM.qmRegionFromLinks rebuilds it from the link atoms, when they can)
  warnings         // shown as "Reader notes"
}
```

Each frame is a complete geometry. For QM/MM and ONIOM, a frame is the full system at one optimisation step, and
`frame.energy` is the total only. Sub-calculation energies go into `frame.energies` (see the comment at the top of
`parsers.js`).

## Adding a reader

Register it from any module loaded after `parsers.js`:

```js
BM.registerFormat({
  id: 'myprog-out',                 // unique id
  name: 'MyProg output',            // shown to users
  extensions: ['out', 'log'],       // hints only: detection is by content first
  kind: 'output',                   // 'output' | 'structure' | 'topology' | 'trajectory'
  sniff: head => (/MyProg version/.test(head) ? 0.95 : 0),   // score for the first 64 KB of text
  parse: (textOrLines, fileName) => {                          // text, or an array of lines for big files
    const ds = BM.emptyDataset('myprog-out', fileName);
    // … fill ds.frames, ds.meta, ds.vibrations, …; throw new Error('readable message') on bad input
    return ds;
  },
});
```

Rules:
- **Sniff scores:** 0.9 or more means "certainly this format"; about 0.5 means "probably". A score is raised when
  the extension also matches. The strong built-in readers (Gaussian, ORCA, fchk, Molden) win against weaker
  scores.
- **Accept line arrays.** Big files arrive as `string[]`. Use a helper like `lines = t => Array.isArray(t) ? t :
  String(t).split(/\r\n|\r|\n/)` and never join a big array into one string.
- **Messages are for users.** Errors and `ds.warnings` should say what is wrong and what to do.
- **Write it from the format's public description**, never from another program's code
  ([clean room](vibe-coding.md#clean-room-statement)).
- **Add a fixture and tests.** Put a small example under `tests/fixtures/` (a trimmed real file is best, if you may
  share it) and add checks to the matching `tests/test_*.js`.

Binary formats use `parseBinary(bytes, fileName)` and `binary: true` instead of `parse`. See the DCD, TRR, XTC and
NetCDF readers in `readers-struct.js`, which also read big files in slices (`parseSource(source, fileName, opts)`:
a frame stride, a range or the last N frames; `{probe: true}` reads only the header for the loading dialog). A
binary format that hides behind a text extension (an Amber NetCDF restart named `.rst7`) declares `magic(bytes)` and
`magicExtensions`; the app then looks at the first bytes of such files.

**Condensed reading.** For huge outputs, `condense.js` filters the lines before the reader sees them. Each
condenser keeps exactly the lines its reader uses and replaces geometry and normal-mode blocks by placeholder lines
(starting with U+0001) whose numbers travel in typed arrays on `lines.bmSide`. When you change what the Gaussian,
ORCA or XYZ reader reads, change the condenser too: `tests/test_condense.js` compares condensed and full reads of
every example output and of cut versions of them.

## Adding a save format

```js
BM.registerSaveFormat({
  id: 'myformat', name: 'My format', ext: 'myf',
  kind: 'structure',             // 'structure' | 'trajectory' | 'volume'
  needs: [],                     // e.g. ['frames'] or ['volume']: offered only when the document has them
  write: ctx => '…',             // ctx: { Z, xyz, bonds, cell, title, meta, atomNames, resNames, resIds, frames, … }
});
```

The new format then appears in **Save as…**. Tests go in `tests/test_writers.js` or `tests/test_writers_struct.js`,
ideally as a round trip that writes, reads back and compares.

## The hosts and the native bridge

`BM.native` hides how the page is hosted. Its `kind` is one of:

| `kind` | Host | Transport |
|---|---|---|
| `tauri-app` | The desktop program, `desktop/src-tauri/src/main.rs` (Tauri 2) | Tauri commands (`bm_save`, `bm_read`…) and `bm-open` events |
| `linux-app` | `native/linux/bluemolecule_qt.py` (Qt WebEngine, 1.x) | QWebChannel: `bmHost.post(name, json)` |
| `macos-app` | `native/macos/BlueMolecule.swift` (WKWebView) | `webkit.messageHandlers` |
| `launcher` | `launcher/bluemolecule.py` serving the page to a browser app window | HTTP on `127.0.0.1` |
| `launcher` | `native/windows/BlueMolecule.exe`: a copy of the page with the files embedded, opened in an Edge app window | `window.BM_LAUNCH` only: files as `data:` URLs, no ping or Open Babel |
| `browser` | A plain browser | None: the page uses downloads and the clipboard API |

The messages are:
- `bmReady`;
- `bmSave`, which goes through the host's Save dialog;
- `bmCopy`;
- `bmObabel`, with one Open Babel contract for all hosts: `{op: 'formats'|'convert', input (base64), inFormat,
  outFormat, options[]}` → `{ok, output (base64), error}`;
- `bmRead`, which reads large files piece by piece in the Qt window;
- `log`.

Replies come back through `BM.native._resolve(id, result)`. Files opened by the host arrive through
`_receiveFile(name, base64)`, or `_receiveLargeFile(name, size, fileId)` for files of 32 MB and more.

**The desktop program** answers the same requests as Tauri commands, with raw bytes for `bm_read` (16 MB per call)
instead of base64. Every document it hands to the page, from the command line, **Open with**, a second launch or
its Open dialog, arrives as `{name, size, fileId}` and is read on demand, so big files are never copied whole. The
page can read only files the user named. Web links open in the default browser. `BM.native.openDialog` and
`BM.native.updates` exist only there. `window.BM_TAURI` gives the version, the system, the free memory and whether
this build can update itself.

**The network.** The page itself makes requests in two places only, both started by the user:
- the update check, through the host (`BM.native.updates`, desktop program only);
- **Download** (`src/fetchdb.js`), with the page's own `fetch`: plain GET requests without cookies or a referrer to
  `pubchem.ncbi.nlm.nih.gov` and `files.rcsb.org`, which answer any origin (CORS), so it works the same in the
  desktop window, in a browser and from `file://`. The dialog sends nothing until the user has ticked **Allow
  downloads** (stored as `bluemolecule.downloads.allow` in `localStorage`), and then one to three requests per
  download, well within PubChem's limit of five a second. No Tauri permission is involved, and the desktop window
  sets no content security policy.

**The launcher** chooses the window (Qt, Chromium-family app window or Firefox; see
[the 1.5 installation guide](https://github.com/fred4h/BlueMolecule/blob/v1.5.0/docs/installation.md#its-own-window-the-native-qt-window)). For the browser windows it runs a small
server:
- The server binds to `127.0.0.1` only, on port 47591 or the next free one.
- All paths are under a random per-session token: `GET /TOKEN/` serves the page, `GET /TOKEN/file/N/name` the
  files named on the command line, `POST /TOKEN/ping?state=…` is the heartbeat and `POST /TOKEN/obabel` runs Open
  Babel.
- The server checks the `Host` header (against DNS rebinding) and the `Origin` of POST requests.
- Open Babel runs with an argument list, never a shell. Format codes are validated, and options that could name
  files are refused.
- The launcher quits when the window has been closed or stops sending heartbeats.

## Building

```bash
python3 tools/build.py                 # dist/BlueMolecule.html + the package for this OS
python3 tools/build.py --target all    # the Linux, Windows and macOS packages
```

The build needs only Python 3. Two kinds of generated files are kept in the repository so that this stays true:
- `src/examples.js`: delete it and build again to regenerate it with `tools/make_examples.py` (needs numpy);
- `native/icons/*.png`: delete them to re-render them from `tools/icon.svg` with `tools/render_icons.js` (needs
  Node.js and Playwright);
- `native/icons/BlueMolecule.ico`, the Windows icon: regenerate it from the PNGs with `python3 tools/make_ico.py`
  (needs Pillow).

The version number lives in `tools/build.py`, `src/app.js`, `launcher/bluemolecule.py`,
`native/linux/bluemolecule_qt.py`, `desktop/src-tauri/tauri.conf.json` and `desktop/src-tauri/Cargo.toml`; keep them
equal (the release workflow refuses a tag that differs). `native-bridge.js` has its own bridge-protocol version.

The desktop program is built with Rust and Node.js; see [desktop/README.md](../desktop/README.md).

### Cloud builds

`.github/workflows/desktop.yml` runs for every push that touches the page or the desktop program. On Linux, Windows
and macOS it builds the installers and starts the program once with `--self-test`: the page and its WebGL 2 view,
a small molecule and a 900 MB log opened through the native bridge, a save, and a picture of the view. It also
downloads aspirin and sodium chloride from PubChem and 1CRN from the PDB in each system's web engine, and reports
the results under `downloads` without requiring them to pass (the runner's network is not BlueMolecule's). The
installers are kept as artifacts of the run (on its Actions page). The reports (build log, self-test results and
pictures, package contents) are copied to the `ci-reports` branch, `runs/<run id>/`, newest in `latest.txt`.

### Releases

1. Make sure the version is the same everywhere (above) and the changelog is written; merge to `main`.
2. Publish a release on GitHub with the tag `vX.Y.Z`. `.github/workflows/release.yml` then builds the three systems
   (macOS as one universal app), signs the update packages, and attaches the installers, `latest.json` (what the
   updater reads) and `BlueMolecule.html` to the release.
3. If a release build fails, fix the workflow on `main` and build the release again without a new tag:
   `gh workflow run release.yml --repo fred4h/BlueMolecule -f tag=vX.Y.Z`. That uses the workflow of `main` with the
   code of the tag, and attaches to the existing release.

The update key is set up once, by the maintainer:

```bash
npx @tauri-apps/cli@2 signer generate -w ~/.tauri/bluemolecule.key
```

- `~/.tauri/bluemolecule.key.pub` goes into the repository as `desktop/updater-key.pub`.
- The private key `~/.tauri/bluemolecule.key` and its password go into the repository's **Settings → Secrets and
  variables → Actions** as `TAURI_SIGNING_PRIVATE_KEY` and `TAURI_SIGNING_PRIVATE_KEY_PASSWORD`. Keep a copy
  somewhere safe: without it, installed copies can no longer be updated.
- Before building, the release workflow signs a small file with the secret key and checks with
  `tools/update_key_id.py` that its key ID is the one of `desktop/updater-key.pub`; if not, it stops and names both.

Since 2.6.6 the key is 48E0FD7D8C1E163D (2.6.5 and earlier carried 32CC10D2EB151263). A new key reaches installed
copies only through a version that carries it: copies with the old key must install that version by hand once.
Changing the key while the old one is still in the secrets avoids this: release one version built with the new public
key but signed with the old private key, then put the new private key in the secrets.

The installers are not code-signed for Windows or notarized for macOS (the macOS app is signed ad hoc).

`node tools/docs_screenshots.js`, run after a build, regenerates the screenshots in `docs/images/`.

## Tests

```bash
python3 tests/run_all.py             # unit tests: Node.js and Python (about a minute)
python3 tests/run_all.py --browser   # also build, then the browser tests (a few minutes)
python3 tests/run_all.py --big       # also the 600 MB to 10 GB files (slow; ~4 GB of RAM and disk)
```

Requirements:
- Node.js and Python 3. The tests were run with Node.js 22 and Python 3.13; the Python code also parses as
  Python 3.8;
- for the browser tests, Playwright with Chromium: `npm install playwright && npx playwright install chromium`.

Each suite can also be run alone, e.g. `node tests/test_parsers.js`.

| Suites | What they test |
|---|---|
| `test_parsers.js`, `test_parsers2.js`, `test_readers_qc.js`, `test_readers_struct.js`, `test_qmmm.js` | Readers and format detection against `tests/fixtures/` (expected values in `expected.json` files) |
| `test_readers_qc2.js` | The 2.3 readers: Molpro, Dalton, Turbomole programs, GAMESS punch files and point groups, fchk excited states and optimisation history; each fixture also cut at 59 places |
| `test_orbitals.js`, `browser_orbitals_test.js` | Orbitals, densities and spin densities from fchk and Molden files against the values and overlaps of `tools/mini_scf.py`, in each program's convention; the solid harmonics up to l = 6; the Molden round trip; cut and damaged files; molecular surfaces against their analytic radii; the potential of point charges; in Chromium, the Surfaces tab, the workers and the potential colours |
| `browser_layers_test.js` | Layers an output does not list: a Gaussian `Geom=AllCheck` ONIOM job rebuilt from its link atoms and shown with the QM/MM display, one read from the population analysis, one that cannot be rebuilt (with its Contents item), taking layers from another open document (only documents with the same atoms offered) or from a file opened with **Open file with the layers…** (a file without layers copies nothing), a GaussView-style input with residues, ORCA without the QM atom list (the cases themselves are in `test_qmmm.js`) |
| `browser_263_test.js` | 2.6.3 fixes: exports, Save As and calculation inputs while a vibration is animated use the stored geometry; every side-panel tab visible; the smallest desktop window (820 × 560): plot and 3D view keep room, the plot controls get their own scrolling row, the start screen fits and scrolls; plain updater messages |
| `browser_264_test.js` | 2.6.4 fixes: undo restores frozen atoms; edits keep chain IDs; a new element renames the atom; displacing along a mode is an undoable edit; the charges table after deleting atoms; supercell bonds between copies; slab layer limit; coordinates attached to a topology only with matching elements; UV-Vis without energies |
| `test_fetchdb.js`, `browser_fetch_test.js` | Downloads with a stand-in for the network: the addresses asked for (names encoded), no cookies, the 3D conformer and SMILES paths, the older SMILES property, errors, time-outs, cancelling, progress across pieces of UTF-8; in Chromium, the dialog: nothing sent before the permission or for a bad ID, PubChem, the SMILES path, the PDB and its assembly, Cancel, unticking, the Info tab's source |
| `test_crystal_conformers.js`, `browser_build25_test.js` | Lattice parameters, supercells and slabs of rock salt and of a triclinic crystal (layer spacings, unimodular bases, bulk distances, terminations), cell edits and boxes; rotatable bonds and conformer searches (butane, hexane, decane); in Chromium, the Crystal and Conformers sections with undo and Save as |
| `test_writers.js`, `test_writers_struct.js`, `test_audit.js` | Writers, round trips, regression tests from the code audit |
| `test_chem.js`, `test_ff.js`, `test_templates.js`, `test_symmetry.js`, `test_analysis.js` | SMILES, bond orders, hydrogens, force field, building library, point groups, convergence analysis |
| `test_running_jobs.js` | Outputs of jobs that are still running: every example output cut at thousands of places (line ends, inside energy numbers, at random), read as text and as lines; no energy or plotted point that the complete file does not contain |
| `test_condense.js` | Condensed reading (huge outputs): the same dataset as a full read for every example output and its cut versions, and each loading choice (every Nth, last N, range, vibrations) |
| `test_freq_sections.js` | Gaussian frequency sections of many blocks in the layout of real outputs, read in full and condensed: imaginary modes, asterisks for values too wide for their column, unknown lines among the labels, damaged rows, a second section |
| `test_real_layouts.js` | Layouts found in real outputs (the 2.0.1 check against the public test files of cclib and MDAnalysis), rebuilt from the example files: correlated energies, ORCA excited states and CD, ORCA 6 QM/MM energies and QM regions, frequencies by finite differences (Psi4 and Q-Chem), Q-Chem orbital symmetries, cut tables, inputs of several jobs, MOPAC UHF, the two CP2K input readers |
| `test_imagex.js` | The image encoders: deflate checked with Node's zlib, PNG, TIFF and PDF decoded, JPEG and WebP by structure, ICC profiles, sRGB to Display P3; every format decoded by Pillow when it is installed |
| `test_vibtools.js` | Normal-mode tools on the transition-state example (`g16_sn2_ts_optfreq.log`): minimum, transition state or saddle point, the ends of a mode, bonds that form and break, the meshes of both ends, forward and reverse routes and keywords, negative Hessian eigenvalues of Gaussian and Q-Chem TS searches |
| `test_netcdf.js` | Amber NetCDF trajectories and restarts written by SciPy (and CDF-5 by `tests/make_netcdf.py`): coordinates, boxes, times, slices, damaged and streaming files, NetCDF 4 refusal |
| `test_reps.js`, `test_cartoon.js` | Selection language, residue and sugar classification, presets, cartoon geometry (synthetic structures from `tests/synth.js`) |
| `test_native_bridge.js`, `test_launcher.py`, `test_native_packaging.py` | Host bridge, launcher (server, security, window selection with simulated browsers and a simulated Qt), packages and installers |
| `test_windows_package.py`, `browser_windows_launch_test.js` | The Windows package without Windows: C# 5 and PowerShell 5.1 syntax limits, delimiter balance, registry symmetry of install and uninstall, the icon, and the launch page opened from `file://` in Chromium |
| `test_renderer.js`, `browser_*.js`, `test_bigfiles.js` | The renderer and the interface in headless Chromium (they save screenshots to `tests/shots/`), injection safety, large files |
| `browser_ui_test.js` | Interface details: drop-down menus by mouse, drag and keyboard, the calculation-input file names, arrow keys in the lists, right-click deletion, running jobs, the transition-state tools of the Vibrations tab |
| `browser_tauri_bridge_test.js` | The page side of the desktop program against a stand-in for Tauri: documents from the command line and later launches, reading on demand, the Open and Save dialogs, Open Babel, the clipboard, web links, the updater dialog, the self-test script and its downloads |
| `browser_15_test.js` | Version 1.5: plot zoom (box, buttons, double-click, selection, every plot type, exports), the energy-components plot, the loading dialog and Load other parts for outputs, XYZ, DCD and NetCDF, NetCDF after a prmtop |
| `test_jobs_agent.py` | The jobs server (`extensions/jobs-server`) with stand-in programs (shell scripts that write output as ORCA, Gaussian, pmemd and gmx do, a little at a time): the token and CORS, programs found after their setup lines, input and command-line jobs, uploads in pieces, progress, the GPU and CPU lanes, cancel, run again, delete, refused commands and names, a program added in the settings, a job running through a restart of the service and one that ends while it is stopped, HTTPS of its own; Telegram messages and commands against a stand-in Bot API; helpers before an input (`orca_mm`), programs used by a job and the `bm-link0` and `bm-leap-bonds` helpers (an MCPB.py chain to tleap) |
| `test_qmmm_build.js` | The QM/MM builder on a synthetic Amber system written by `qmmm_synth.js` (no tleap needed): the prmtop reader, QM regions and their warnings, every section of the Gaussian, ORCA and sander inputs, rst7, the .zip (checked with Python's zipfile) |
| `test_metal_site.js` | The MCPB.py helper: sites, ligands, residue changes, metals split out of their residues, the PDB, the MCPB.py input, the commands and the script |
| `browser_mdtools_test.js` | Both dialogs in the page, saving .zip files and sending ORCA QM/MM, sander + ORCA and MCPB.py jobs to the jobs server with stand-in programs |
| `browser_jobs_test.js` | The Jobs window against that server (`test_jobs_agent.py --fixture`): first connection and a wrong token, Run on the server from the calculation dialog, a real ORCA output followed live until it reads like the whole file, log, files saved and opened from the server, an Amber job with a 20 MB upload on the GPU, cancel, delete, notices, names as text, the server stopped and back |

**Fixtures.**
- Most example files were generated by `tools/make_fixtures.py`, which needs numpy, to imitate each program's
  output.
- The orbital fixtures come from `tools/mini_scf.py`, a small Hartree–Fock code written for the tests, with its own
  integrals and solid harmonics. Each `.fchk` and `.molden` file has a `.json` file next to it: the basis set and
  orbitals a reader should return, orbital values, densities and spin densities at 24 points, and the overlap
  matrix. Some Molden files use the conventions of other programs (ORCA's, Cartesian functions normalised like x^l).
- `tools/make_fixtures_qc2.py` writes the fixtures of the 2.3 readers (Molpro, Dalton, Turbomole, GAMESS punch,
  fchk) from the same water model, in the layouts of real outputs, with `tests/fixtures/qc/expected_qc2.json`.
- `tools/make_big_fixture.py` writes the large logs used by `--big`; `tests/bigsynth.js` streams synthetic QM/MM
  logs of any size (5 and 10 GB in `--big`) without writing them to disk.
- `tests/make_netcdf.py` writes the NetCDF files in `tests/fixtures/netcdf/` with SciPy (needs NumPy and SciPy; the
  files are committed).

Real outputs are very welcome as additional fixtures ([CONTRIBUTING.md](../CONTRIBUTING.md)), trimmed and free of
anything confidential.

## Conventions

- Plain modern JavaScript (`'use strict'`), no dependencies. The launcher and Qt window use the Python standard
  library only (plus Qt for the window).
- Keep readers and writers free of DOM code. Pure functions with explicit inputs are easy to test in Node.
- Escape everything that comes from a file before it goes into HTML: use `esc()` in `app.js`, or `textContent`.
  `tests/browser_xss_test.js` checks this.
- Every bug fix comes with a test that fails without it.
- Run `python3 tests/run_all.py --browser` before opening a pull request.
