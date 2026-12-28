# The Blue link

BlueMolecule, [BlueMolPlot](https://github.com/fred4h/BlueMolPlot) and [BlueMolDraft](https://github.com/fred4h/BlueMolDraft)
hand work to each other with **Send to …** commands:

| From | To | What goes |
|---|---|---|
| BlueMolecule: a plot (**→ BlueMolPlot** above the plot) | BlueMolPlot | The plot's data as a worksheet, and the graph: spectra (curve and sticks, axes as shown), optimisation and scan profiles, convergence, charges… |
| BlueMolecule: **Export → Send to BlueMolDraft** | BlueMolDraft | The structure, or the selected atoms, as a 2D drawing (its SMILES, which BlueMolDraft lays out, and a molfile) |
| BlueMolDraft: **Open in BlueMolecule (3D)** | BlueMolecule | The drawing, built in 3D from its SMILES |
| BlueMolDraft: the spectrum panel's **→ BlueMolPlot** | BlueMolPlot | The predicted ¹H or ¹³C NMR spectrum (curve and peaks) or the MS isotope pattern |

In the desktop apps, **Send** starts the other app (or uses the one already open) and the work appears there. The apps
find each other through a small file each one updates when it starts, so **start each app once** after installing
it. In a browser, or when the other app is not found, the link is saved as a file. Open it in the other app with
**File → Open**, or double-click it where the desktop apps are installed.

## The link file

A link is a small JSON file. Its extension names the app it is for:
- `.bmollink` for BlueMolecule;
- `.bplotlink` for BlueMolPlot;
- `.bdraftlink` for BlueMolDraft.

```json
{
  "format": "blue-link", "version": 1,
  "from": { "app": "BlueMolecule", "version": "2.8.0" }, "to": "bluemolplot",
  "title": "IR spectrum of water.log", "created": "2026-12-27T03:00:00.000Z",
  "items": [
    { "type": "table", "name": "IR spectrum", "comments": "From water.log",
      "columns": [ { "name": "Wavenumber", "units": "cm⁻¹", "role": "X", "values": [4000, 3999] },
                   { "name": "Absorbance", "units": "", "role": "Y", "values": [0.01, 0.02] } ],
      "graph": { "title": "IR spectrum of water.log",
                 "series": [ { "x": 0, "y": 1, "name": "Absorbance", "type": "line" } ],
                 "x": { "title": "Wavenumber (cm⁻¹)", "reverse": true }, "y": { "title": "Absorbance" } } },
    { "type": "molecule", "name": "water", "smiles": "O", "format": "mol", "data": "…molfile…",
      "charge": 0, "multiplicity": 1, "source": "water.log" }
  ]
}
```

**A table** is a list of columns. Each column has:
- `name` and `units`;
- `role`: `X`, `Y`, `yErr`, `xErr` or `label`;
- `values`: numbers, texts or `null`.

Columns may differ in length. Its optional `graph` draws series from its own columns, by index:
- `type` is a BlueMolPlot plot type: `line`, `scatter`, `linesymbol`, `stem`, `column`, …
- the axes (`x`, `y`, `y2`) take `title`, `reverse`, `scale` (`linear`, `log10`), and `min`/`max`.

**A molecule** has a `smiles`, a structure (`format`: `mol`, `sdf`, `xyz`, `pdb` or `cml`, with its text in `data`),
or both, and optionally `charge`, `multiplicity` and `source`. BlueMolecule builds a 2D drawing in 3D from its SMILES
and opens a 3D structure as it is. BlueMolDraft prefers the SMILES, which it lays out in 2D.

**Reading links.** An app reads what it knows and lists what it left out. A link from a newer version
(`"version"` > 1) asks for an update. A link larger than 64 MB is refused.

## How the desktop apps start each other

Each desktop app writes where it is into `blue-suite/apps.json` in the user's data folder when it starts:
- `~/.local/share` on Linux;
- `~/Library/Application Support` on macOS;
- `%APPDATA%` on Windows.

The path is the AppImage file on Linux, or the `.app` bundle on macOS. **Send** writes the link into a new folder
under the temporary folder (`blue-suite-links`; links older than a day are removed) and starts the other app with it:
1. from the path in `apps.json`;
2. else from where it is usually installed: on Linux the `.deb` programs (`bluemolecule`, `blueplot`,
   `bluemoldraft`), on macOS by its bundle identifier, on Windows its install folder;
3. else, on Windows only, by the file type its installer registers.

An app that is already open takes the link in its window, as it takes a file opened twice. The code is the same in
all three apps: `src/blue-link.js` (the format) and `desktop/src-tauri/src/bluelink.rs` (writing and starting).
