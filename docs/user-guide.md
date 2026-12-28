# User guide

This page is a tour of the window and the everyday actions: opening files, moving around, measuring, playing
geometries, using the plot panel and exporting. The specialised topics have their own pages:
- [analysing outputs](analysing-outputs.md);
- [QM/MM and ONIOM](qmmm-oniom.md);
- [representations](representations.md);
- [building and editing](building-and-editing.md).

## The window

![The BlueMolecule window](images/optimisation.png)

| Area | What it holds |
|---|---|
| **Toolbar** (top) | New, Open, Download, Export, display style, labels, colouring, toggles, background, view menu, image, display settings, light/dark theme, help |
| **Document list** (top left) | Every open file, with a badge for its format. Click one to switch; **×** closes it |
| **Tabs** (left) | Only the tabs that apply to the file: **Info**, **Display**, **Steps**, **Vibrations**, **States**, **Surfaces**, **Build** |
| **3D view** (centre) | The molecule. The build tools are at its left edge, the measurement chip at the top and the playbar near the bottom when there are several geometries or an animated mode |
| **Plot panel** (bottom) | Every plot available for the file: optimisation, scan or IRC, spectra, orbital levels, charges |
| **Status bar** (bottom edge) | Messages, what is under the mouse (atom, residue, sugar, layer), and the atom count, formula and energy |

Drag the borders between the sidebar, the 3D view and the plot panel to resize them. **⌃** at the right of the plot
panel collapses it. Until you resize it, the plot panel takes at most 40% of the window height; when it is narrow, its
controls get a row of their own that scrolls sideways. When a file has many tabs, they continue on a second row.

## Opening files

- **Open** in the toolbar, or **Ctrl/⌘ + O**. You can select several files at once.
- **Drag and drop** files anywhere in the window.
- From a terminal: `bluemolecule opt.log freq.out orbital.cube`.
- From your file manager: **Open With → BlueMolecule** on Linux and Windows (see [installation](installation.md)).
- From the **start screen**:
  - **Open files…**;
  - **New molecule** (an empty document for building);
  - **PubChem or PDB…** (see [Downloading from PubChem and the PDB](#downloading-from-pubchem-and-the-pdb));
  - a SMILES box that builds a 3D structure;
  - four built-in examples: a Gaussian optimisation + frequency job, an ORCA TD-DFT job, a benzene π-orbital cube
    and cisplatin.

The **format is detected from the content**, not only from the extension. For example, `.out` files from ORCA,
Q-Chem, Psi4, NWChem, GAMESS, MOPAC, CP2K and xtb are told apart by their headers. Files compressed with gzip
(`.gz`) are decompressed while they are read. If BlueMolecule cannot read a file and [Open Babel](installation.md#open-babel-optional)
is installed, the file is converted with Open Babel. The Info tab then says so.

For an output or trajectory of **1 GB or more**, a dialog first asks what to load: every Nth step or frame, a range
or the last N, and which vibrations to keep for animation. **Load other parts…** in the Info tab changes the choice
later ([details](large-files-and-trajectories.md#choosing-what-to-load)).

Each file becomes a **document** with its own view, selection, display rows and edits. Anything the reader found
odd is listed under **Reader notes** in the Info tab. Examples are a missing geometry, an unfinished job or skipped
frames.

**Molecular-dynamics files** often split atoms and coordinates across two files:
- Open the **topology or structure first** (Amber prmtop, CHARMM/NAMD PSF, PDB or GRO), then the coordinates or
  trajectory (inpcrd/rst7, Amber NetCDF, DCD, TRR, XTC) with the same number of atoms.
- A topology opened on its own shows a **Coordinates pending** card with an **Open coordinates…** button.
- A trajectory opened without a matching topology is refused, with a message saying what to open first.

See [Large files and trajectories](large-files-and-trajectories.md).

## Downloading from PubChem and the PDB

**Download** in the toolbar (the cloud icon), or **PubChem or PDB…** on the start screen, fetches a structure from a
public database. It is **off until you allow it**: tick **Allow downloads from PubChem and the Protein Data Bank** in
the dialog. BlueMolecule remembers the tick; untick it to turn downloads off again.

| Database | Type | You get |
|---|---|---|
| **PubChem** | a name (`caffeine`, `acetic acid`) or a CID (`2519`, `CID 2519`) | PubChem's 3D conformer, as an SD file |
| **Protein Data Bank** | a PDB ID (`1CRN`, or the extended form `pdb_00001crn`) | the entry as mmCIF, with its chains, residues, secondary structure and models |

- **Biological assembly**: for the PDB, tick **biological assembly 1** to get the first assembly defined for the
  entry instead of the deposited coordinates (the asymmetric unit). It is often the functional molecule, for example
  a dimer when the deposited coordinates hold one chain. Copies of a chain are named like `A-2`.
- **No 3D conformer**: PubChem has none for some compounds (salts and mixtures, large or very flexible molecules,
  some elements). BlueMolecule then asks for the compound's SMILES and builds a 3D structure with its own builder and
  clean-up force field. The Info tab says so under **Reader notes**; check such a structure before you use it.
- **Several matches**: a name that matches several PubChem compounds gives the first one. Use the CID to choose.
- **Where it came from**: the Info tab shows the database, the ID and the date under **Downloaded**; the address is in
  its tooltip.
- **Errors**: an unknown name or ID, a busy server or no network connection are said in the dialog, which stays open
  so you can try again. **Cancel** or **Esc** stops a download.

What is sent: what you typed, as part of the address, to `pubchem.ncbi.nlm.nih.gov` or `files.rcsb.org`, and only
when you press **Download**. The request carries what every web request does (your network address, and the name and
version of the web engine), but no files, cookies or other data. Please cite the databases, and the publication of
each PDB entry, when you use their data.

## Moving around

| Action | Mouse or key |
|---|---|
| Rotate | Left-drag |
| Move (pan) | Right-drag, or Shift + drag |
| Rotate in the screen plane | Alt/Option + drag |
| Zoom | Mouse wheel or pinch |
| Centre on an atom | Double-click the atom |
| Reset the view | **R**, or View menu → Reset view |
| Look along X, Y or Z; centre on the selection | View menu (the eye icon) |
| Perspective or orthographic | **P**, or **Persp** in the toolbar |

## Keyboard shortcuts

Press **?** in the window to see this list.

| Key | Action |
|---|---|
| **Ctrl/⌘ + O** | Open files |
| **Ctrl/⌘ + Shift + S** | Save as… (any format) |
| **Space** | Play or pause the geometries or the vibration |
| **← / →** | Previous or next geometry |
| **↑ / ↓** | Previous or next row of the Steps, Vibrations or States list (**Page Up / Page Down** jump 10 rows) |
| **Home / End** | First or last geometry (or row) |
| **1 2 3 4** | Ball & stick, sticks, spacefill, wire |
| **H** | Show or hide hydrogens |
| **L** | Cycle the atom labels |
| **B** | Show or hide bond lengths |
| **P** | Perspective or orthographic |
| **R** | Reset the view |
| **Esc** | Stop the animation or clean-up, clear the selection |
| **N S D T K M** | Build tools: Navigate, Select, Draw, Template, Bond-centric, Manipulate ([building](building-and-editing.md)) |
| **Ctrl/⌘ + A** | Select all atoms |
| **Delete / Backspace** | Delete the selected atoms |
| **Right-click an atom** | Delete it, in the Draw, Template, Bond-centric and Manipulate tools (right-drag still pans) |
| **Ctrl/⌘ + Z** | Undo. **Ctrl/⌘ + Shift + Z** or **Ctrl + Y**: redo |
| **?** | Help and shortcuts |

## The toolbar

- **New**: an empty document for building a molecule.
- **Open**: open files.
- **Download**: a molecule from PubChem or a structure from the Protein Data Bank (see
  [Downloading from PubChem and the PDB](#downloading-from-pubchem-and-the-pdb)). Narrow windows show only its icon.
- **Export**:
  - Save as…, Calculation input…, Image…, Vibration animation (see [Saving and exporting](#saving-and-exporting));
  - QM/MM input… (Gaussian ONIOM, ORCA or sander inputs from an Amber topology; see [QM/MM inputs](qmmm-inputs.md));
  - Metal site parameters (MCPB.py)… (see [Metal sites](metal-sites.md));
  - Send to BlueMolDraft (the structure, or the selected atoms, as a 2D drawing; see [the Blue link](blue-link.md)).
- **Jobs**: calculations on your own servers. Send them, follow them, open their files (see [Jobs](jobs.md)). Its
  number counts the jobs queued or running. Narrow windows show only its icon.
- **Ball & stick / Sticks / Spacefill / Wire**: the basic display style for the whole document. With display rows
  (the Display tab), these set the style of the "All atoms" view; see [representations](representations.md).
- **Labels**: none, element symbol, atom number, symbol + number, or atomic charges.
- **Colour**: by element, or by atomic charge when the file has charges.
- **H**: hydrogens on or off.
- **Å**: bond lengths on or off.
- **Persp**: perspective or orthographic projection.
- **Depth**: depth cueing (fog).
- **Axes**: the axes indicator.
- **Bg**: navy, black, white or grey background.
- **View menu**: reset, look along X, Y or Z, centre on the selection.
- **Camera icon**: save an image of the view (PNG, JPEG, WebP, TIFF or PDF; see [Saving images](#saving-images)).
- **Display settings (gear icon)**:
  - sizes: atom size, bond radius, spacefill scale;
  - the bond tolerance used to find bonds;
  - dummy and ghost atoms;
  - bond orders (double, triple and aromatic bonds drawn as such);
  - hydrogen bonds, the dipole-moment arrow and the unit cell;
  - the scene: a preset look, the material and the effects (see [Scenes and effects](#scenes-and-effects)).
- **Sun/moon icon**: light or dark interface.
- **?**: help and shortcuts.

BlueMolecule remembers these settings between sessions, along with the vibration-animation settings, the build-tool
options, the panel sizes and your last choices in the Save as and Calculation input dialogs.

### Scenes and effects

![The Studio scene: a background gradient, glossy atoms, ambient occlusion, and a floor with the molecule's shadow](images/scene-studio.png)

The **Scene** menu in the display settings (gear icon) gives the picture a ready-made look. Each scene sets the background, the
material and the effects together:

| Scene | Background | Material | Effects |
|---|---|---|---|
| Default | navy | standard | none (depth cueing on) |
| Publication | white | matte | ambient occlusion, thin outlines |
| Studio | grey, lighter at the top | glossy | ambient occlusion, shadows, floor |
| Dark | black, lighter at the top | glossy | ambient occlusion (depth cueing on) |
| Cartoon | white | flat | thick outlines |

Every effect can also be set by hand (the scene then shows **Custom**):
- **Material**: standard, glossy (strong highlights), matte (almost none) or flat (cartoon shading in bands).
- **Ambient occlusion**: soft shading where atoms crowd each other, in crevices and between neighbouring atoms. It is
  strongest in spacefill.
- **Outlines**: dark lines around atoms and bonds, from 0.5 to 4 pixels wide.
- **Depth of field**: blur in front of and behind the centre of the view (the point the view turns around).
- **Shadows**: shadows cast by the structure on itself and on the floor. The light then comes from above.
- **Floor**: a soft round floor under the structure, which follows the view.
- **Background gradient**: the background colour at the bottom, lighter (or, on white, cooler) at the top.

Saved images have the same scene. The effects are worked out on the screen's pixels (ambient occlusion, outlines
and depth of field are screen-space approximations): they make a picture look better, but they are not a physical
rendering.

Above 60,000 atoms, shadows, ambient occlusion and depth of field are paused, because they slow the view down. The
menu then says so. Tick **Effects on very large systems too** to keep them on.

## The tabs

| Tab | Appears when | Contents |
|---|---|---|
| **Info** | Always | A **Contents** overview of everything in the file (click an item to open its tab or plot), the file and program, route or keywords, the molecule (formula, atoms, weight, method, basis, charge, multiplicity, solvent), energies, thermochemistry, orbitals, dipole, charges, unit cell, layer and macromolecule counts, reader notes. See [Analysing outputs](analysing-outputs.md#the-info-tab) |
| **Display** | Always | Display rows: which atoms are shown, how and in what colour. Presets, selections and colour schemes. See [Representations](representations.md) |
| **Steps** | More than one geometry | Every geometry with its energy and ΔE, the convergence criteria of the current one, and a job selector |
| **Vibrations** | Frequencies in the file | Frequencies, symmetries and intensities; minimum or transition state; animation, arrows, both ends of a mode, bonds that form and break, displacing along a mode, forward and reverse inputs |
| **States** | Excited states in the file | Energies, wavelengths, oscillator strengths and the orbital transitions of each state |
| **Surfaces** | Always | Orbitals and densities computed from fchk and Molden files, molecular surfaces, the electrostatic potential on a surface, and the isosurfaces of volumes (cube, XSF grid): isovalue, opacity, colours. See [Analysing outputs](analysing-outputs.md#orbitals-and-volumes) |
| **Build** | Always | Building and editing tools. See [Building and editing](building-and-editing.md) |

## Selecting and measuring

- **Click an atom** to select it. Its element, number and coordinates appear in the measurement chip, and the status
  bar describes it: residue, sugar, layer or charge.
- **Click 2, 3 or 4 atoms** to measure a distance, an angle or a dihedral angle. The values update while you
  play through geometries.
- **Click empty space** or press **Esc** to clear the selection.
- The **Select** tool (**S**) adds box selection and fragment selection by double-click
  ([building](building-and-editing.md#the-build-tools)).
- In the [selection language](selection-language.md), `selected` refers to the atoms selected in the view. For
  example, `same residue as selected` shows the whole residues of the clicked atoms.

## Geometries and animation

A file with several geometries (an optimisation, scan, IRC, trajectory or several jobs) shows a **playbar** in
the 3D view. It has previous and next buttons, play/pause, a slider, the current geometry with its energy, and a
speed control (frames per second). The **Steps** tab lists every geometry. Click a row to jump to it.

When a vibrational mode is selected, the playbar animates the mode instead. It shows the frequency and symmetry,
the amplitude and speed, an arrows toggle and a close button.

## The plot panel

The **plot picker** at the left of the plot panel lists every plot available for the file, in groups:

| Group | Plots |
|---|---|
| Optimisation | Energy, ΔE vs final, the QM/MM or ONIOM energy components, each convergence criterion against its threshold, RMSD to the final geometry, largest atomic step, all criteria / threshold |
| Scan / IRC, or Geometries | Energy against the scan coordinate or the reaction coordinate, or an energy profile over the geometries |
| Spectra | IR, Raman, UV-Vis, ECD, NMR |
| Orbitals | MO energy-level diagram |
| Charges | Atomic charges per atom |

The number next to the picker is how many plots the file offers. The controls to the right of the picker change
with the plot: broadening, units, ranges and so on (see [Analysing outputs](analysing-outputs.md)).

**Click the plot** to select a geometry, mode, state, orbital level, atom or NMR signal; the 3D view follows.
**CSV**, **PNG** and **SVG** save the current plot: the curve and the sticks as CSV, or the picture.

### Zooming into a plot

- **Drag a box** on the plot to zoom into it. A flat box zooms the x axis only, and a tall, narrow one the y axis
  only. Orbital level diagrams zoom in energy.
- The **magnifier buttons** at the right of the plot panel zoom in and out around the middle of the view. The third
  button, **Fit**, shows the whole plot again; it is lit while the plot is zoomed. A **double-click** on the plot
  does the same.
- A **click** without dragging still selects, also in a zoomed plot.
- Each plot keeps its zoom while you select points, while a running job adds steps and when you change a setting
  such as the line width. Another unit, reference, range or y quantity starts unzoomed.
- **CSV, PNG and SVG follow the zoom.** The pictures show what is on screen. The CSV keeps only the rows inside the
  zoomed range (the energies, for orbital levels), and a line under its title says so.

## Saving and exporting

The **Export** menu offers:

- **Save as…** (**Ctrl/⌘ + Shift + S**): the current geometry, or all geometries for trajectory formats, in any of
  24 formats. These include XYZ and extended XYZ, SDF, Mol2, PDB, CIF, POSCAR, Quantum ESPRESSO and CP2K inputs,
  XSF, GRO, LAMMPS data, Molden (with vibrations), cube (with the volume), CML, CJSON, SMILES and Turbomole
  coord. When Open Babel is installed, its formats appear as an extra group. See [File formats](file-formats.md#saving).
- **Calculation input…**: an input file for Gaussian, ORCA, Psi4, Q-Chem, NWChem, GAMESS, MOPAC, xtb, Molpro or
  Turbomole, with task, method, basis, charge, multiplicity, implicit solvent, cores and memory. See
  [Building and editing](building-and-editing.md#calculation-inputs).
- **Image…** (or the camera icon): the current view with its labels and legend, in the proportions of the view.
  For publications, choose a white background in the toolbar first. See [Saving images](#saving-images).
- **Vibration animation**: the selected mode as a multi-frame XYZ file, which other viewers can play.

While a vibration is being animated, **Save as…**, **Calculation input…** and the surfaces use the geometry as it is
stored, not the moving picture. To save a geometry displaced along a mode, use **Displace along the selected mode**
in the Vibrations tab.

Saving opens the system's Save dialog: in the Linux, Windows and macOS versions, and in Chrome or Edge. Firefox and
Safari save to the downloads folder. Geometries changed in the Build tab are saved as edited. The original file is
never modified.

### Saving images

| Format | Notes |
|---|---|
| PNG | Lossless; transparency; compression from none to best |
| JPEG | Quality 1 to 100; no transparency (the background of the view is kept); at most 65,535 pixels wide or high |
| WebP | Lossless; transparency; at most 16,384 pixels wide or high |
| TIFF | Lossless (Deflate or uncompressed); transparency |
| PDF | One page of the print size, with the image (lossless, transparency kept); for documents and posters |

- **Size**: a width in pixels, centimetres or inches; the height follows the proportions of the view. For a print
  size, **Resolution** gives the number of pixels: 8.5 cm at 300 DPI is 1,004 pixels. The resolution is also written
  into the file, so that other programs show it at that size. The dialog shows the size in pixels, centimetres and
  inches as you type.
- **Large images** (posters) are drawn in tiles of 2,048 pixels and put together, so they can be larger than your
  graphics card allows in one piece. The limit is 250 million pixels, for example 20,000 × 12,500.
- **Colour profile**: **sRGB** (recommended) tags the file as sRGB, the colours BlueMolecule draws in.
  **Display P3** stores the same colours as Display P3 values, with the P3 profile, for documents set up in P3 (it
  does not add colours). **None** writes no profile. CMYK for print is not offered: convert in your layout program.
- BlueMolecule writes every format itself, so an image is the same file in every browser and in the desktop
  program.
- The scene and its effects are part of the image (see [Scenes and effects](#scenes-and-effects)); the tiles are
  drawn with a margin, so ambient occlusion and blur match across their edges.

