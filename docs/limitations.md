# Status and limitations

BlueMolecule is [vibe-coded](vibe-coding.md). It was written and tested with synthetic example files and, from 2.0.1,
also checked against public collections of real output files. This page lists, as honestly as possible, what has
been checked, what has not, and what the program does not do yet.

## What has been checked

- **About 38,000 automated checks in 55 test suites** (24,500 of them cut example outputs as a running job would
  leave them), all passing for this release
  ([how to run them](developer-guide.md#tests)). They cover:
  - every reader and writer, including format detection and the units and conventions of each program;
  - the chemistry routines;
  - the selection language;
  - the launcher, including its local-server security checks;
  - the jobs server and the Jobs window, with stand-in programs;
  - the packaging;
  - the interface itself, in a headless browser.
- **Large files:** synthetic 600 MB Gaussian and ORCA logs, a 1.2 GB log, a 1.1 GB DCD trajectory, and synthetic
  5 GB and 10 GB Gaussian ONIOM optimisation and frequency logs, with `tests/run_all.py --big`.
- **Amber NetCDF:** besides files written by SciPy, real trajectories written by pmemd 16, sander 9 and cpptraj 6.4
  (public test files of the MDAnalysis project, not included here) were read and compared with SciPy's reading:
  the same coordinates, boxes and times.
- **Real output files (2.0.1):** every reader was run on the public test files of the cclib project (437 outputs of
  Gaussian, ORCA, GAMESS-US and Firefly, NWChem, Q-Chem, Psi4, MOPAC and xtb, and Gaussian and Q-Chem fchk files;
  2.3 added Molpro, Dalton, Turbomole and GAMESS punch files, below)
  and of the MDAnalysis project (structures, topologies and trajectories), none of them included here. Geometries,
  energies, frequencies and IR intensities, excited states, dipoles, thermochemistry, orbital energies and charges
  were compared with cclib's own reading of the same files; every file was also read cut at 10 places and damaged
  on purpose; and the interface was driven with 23 of them and 31 example files in a headless browser (every
  control, then 1,900 random actions). The differences found are fixed in 2.0.1 (see the [changelog](../CHANGELOG.md));
  `tests/test_real_layouts.js` keeps their layouts.
- **The 2.3 readers:** the Molpro (2006, 2012, 2018), Dalton (2013, 2015, 2018), Turbomole (5.9 to 7.5) and GAMESS
  punch files of the cclib project, and its Gaussian and Q-Chem fchk files with excited states and optimisations,
  were read and compared with cclib's reading of the same files, cut at 12 places and damaged on purpose. The punch
  files were also compared with the GAMESS outputs of the same jobs: the same atoms in the same order, geometries,
  energies, frequencies (the imaginary one of a transition state included) and normal modes. The differences left are
  cclib's (it reads the punch files' AIMPAC coordinates as Ångström, and Molpro's MP4(SDQ) instead of MP4(SDTQ)).
  `tests/test_readers_qc2.js` keeps their layouts.
- **Orbitals and densities (2.4):** the values were compared with other programs for the same wavefunctions (the
  public test files of the IOData, ChemTools and cclib projects, not included here):
  - the density of Gaussian 09's `cubegen` at its points (to the 6 digits it prints), a density cube written by
    NCIPLOT (to its 5 digits), and the densities of HORTON and Multiwfn (differences below 10⁻⁷ of the value);
  - orbital values of a Fortran code (differences below 10⁻⁸);
  - the overlap matrices that Q-Chem writes into its fchk files, pure d to g functions included (differences below
    10⁻⁷);
  - the orthonormality of the orbitals of 170 files: 139 Gaussian, Q-Chem and Psi4 fchk files, and 31 Molden files
    from ORCA, Psi4 (before 1.0, 1.0, 1.3.2 and others), CFOUR, Turbomole, Molpro and Molden itself, with up to h
    functions.

  The tests in the repository use fixtures from an independent Hartree–Fock code (`tools/mini_scf.py`): orbital
  values, densities and overlaps, in each program's convention.
- **Gaussian frequencies:** real Gaussian 09 and 16 frequency outputs (public test files of the cclib project, not
  included here, with up to 18 blocks of normal modes and the hpmodes layout) read the same in full and condensed.
  `tests/test_freq_sections.js` adds layouts seen in big jobs: values too wide for their column (asterisks), unknown
  lines among the labels, atom numbers beyond the column width.
- **The desktop program:** every change is built on Linux, Windows and macOS by the cloud builds and started once
  there with a self-test: the 3D view (WebGL 2) in each system's web engine, a 900 MB log and a molecule opened
  through the native bridge, a save, and a picture of the view.
- **ONIOM layers rebuilt from link atoms (2.6.1):** checked on a real Gaussian 09 ONIOM(B3LYP:UFF) optimisation and
  frequency output from the public test files of the garleek project. Its frequency job takes the molecule from the
  checkpoint, and the layers rebuilt from its link atom match those of its input.
- **ONIOM layers from the population analysis (2.6.2):** checked on 50 real Gaussian 09 and 16 ONIOM outputs from
  the public test files of the garleek and qmmm-namd projects (Gaussian's own MM and external MM, mechanical and
  electronic embedding, QM regions of 3 to 22 atoms, an osmium complex among them), each with its molecule echo
  replaced by a checkpoint structure. The layers were read for 29 of them, always the same as those of the input; for
  the other 21 (embedded single points with nonzero MM charges, and outputs whose sub-calculation inputs are printed)
  they were left unknown, never wrong. A real optimisation and frequency output with MM charges added to its tables
  gave its layers from the charges that change between them.
- **Downloads (2.6):** the self-test of the cloud builds downloaded from the live PubChem and PDB services in the web
  engine of each system (WebKitGTK on Linux, WebView2 on Windows, WebKit on macOS): aspirin's 3D conformer (21
  atoms, CID 2244), sodium chloride through its SMILES (PubChem has no 3D conformer for it), the 1CRN entry and its
  first assembly (327 atoms), and a missing entry, which gave the right message. The tests in the repository answer
  in the services' place (`tests/test_fetchdb.js`, `tests/browser_fetch_test.js`).
- **Script injection:** crafted files with HTML in titles, atom and residue names, labels and file names. None of it
  may become markup in the page (`tests/browser_xss_test.js`).
- **Screenshots** of the interface, produced by the browser tests, were inspected during development.

## Not yet verified

- **Real output files beyond those collections.** Most example files were generated to imitate each program's
  output. Real outputs from other versions, print levels, keywords and unusual job types may contain layouts the
  readers do not handle. In particular, these have not been checked against real files:
  - ORCA QM/MM outputs other than ORCA 6.1 optimisations (one real ORCA 6.1 output was checked for 2.0.2), as
    their wording differs between versions;
  - Gaussian ONIOM microiterations;
  - CP2K QM/MM;
  - xtb ONIOM.
- **Real huge outputs.** Condensed reading was tested on synthetic logs of up to 10 GB and on every example output.
  A real multi-gigabyte QM/MM output has not been opened with it yet.
- **The desktop installers by hand.** The cloud builds start the program on each system, but nobody has yet
  installed the Windows and macOS installers on a personal computer, clicked through their warnings, used **Open
  with** from Explorer or the Finder, or installed an update with the built-in updater.
- **The 1.x macOS app and Windows launcher** (no longer released) were never compiled or run on a Mac or a PC.
- **The Linux Qt window** has been tested against a simulated Qt in the test suite, and the app-window fallbacks in
  a headless browser. It still needs confirmation on real desktops.
- **The macromolecule views** were tested on generated protein, membrane, glycan and DNA structures, not yet on
  structures from the PDB or from simulation set-up tools.
- **Jobs and the jobs server (2.7.0)** were tested with stand-in programs that write output the way ORCA, Gaussian,
  pmemd and gmx do, and the server on one Linux machine. That covers sending, uploads in pieces, the queue, cancel,
  restarts, live following with a real ORCA output, and HTTPS of its own. It has not yet run real ORCA, Gaussian,
  Amber or GROMACS jobs, and has not been used over Tailscale or from the desktop app on macOS and Windows.
- **Telegram messages (jobs server 1.1)** were tested against a stand-in Bot API, not with a real bot.
- **QM/MM inputs and MCPB.py (2.8.0)** were checked on synthetic Amber topologies and structures written in the
  tests, and as jobs with stand-in ORCA, Gaussian, sander, MCPB.py, antechamber and tleap. Not yet tried:
  - real Gaussian, ORCA or sander runs of these inputs;
  - a topology made by tleap for a real protein;
  - MCPB.py itself.

  Check the first steps of each run ([QM/MM inputs](qmmm-inputs.md#what-to-check),
  [Metal sites](metal-sites.md#what-to-check)).
- **The Blue link (2.8.0)** was tested with link files and in the browser. It has not yet been tried between
  installed desktop apps.

## Known limitations

| Area | Limitation |
|---|---|
| Orbitals | Computed from fchk and Molden files only, not from `.wfn` or `.wfx` files, ORCA's `.gbw` or the coefficients printed in outputs. The density is that of the orbitals in the file, so the SCF density for most jobs: the MP2, CC or CI densities that some fchk files hold are not used. Files with more than 4,000 basis functions are not checked for orthonormality. A density takes longer the more occupied orbitals there are: minutes for hundreds of atoms |
| Electrostatic potential | Taken from point charges or from a potential cube; it is not computed from the wavefunction |
| Molecular surfaces | Computed on a grid (0.25 Å apart up to 300 atoms, 0.4 Å up to 3,000, 0.6 Å beyond), for the geometry shown when they are computed. Cavities smaller than the grid spacing are filled |
| Secondary structure | A simplified DSSP: α-helices and β-ladders only (no 3₁₀ or π helices, no turns), computed once per structure rather than per trajectory frame. Records in PDB or mmCIF files are used when present |
| Cartoons | Rebuilt during trajectory playback only for systems up to 20,000 atoms |
| Glycans | Identification by shape works for six-membered (pyranose) rings; unknown five-membered (furanose) rings get white symbols |
| Trajectories | Amber NetCDF 4 files (HDF5 inside) and text (ASCII) `mdcrd` trajectories are not read; convert them to NetCDF 3. The loading dialog appears from 1 GB; smaller long trajectories are thinned automatically when they would need more than about 512 MB |
| Huge outputs | Condensed reading (only what the readers use) covers Gaussian and ORCA outputs and XYZ trajectories. Huge outputs of other programs are read whole, within the JavaScript engine's limit of about 4 GB |
| Molpro | The output (`.out`) prints only the first and the optimised geometry (Molpro 2006: only the first), with the optimisation as a table; the log (`.log`) has every step. Excited states (CIS, EOM, MRCI states) are not read |
| Dalton | When the output prints no coordinates (response runs), the molecule comes from the output's echo of the `.mol` file, cut at 50 columns; a `.mol` file with symmetry generators is not read that way. Raman intensities are activities, 45α² + 7β² (Dalton's Pol.Int. + Depol.Int.) |
| Turbomole programs | No example of `ridft`, `egrad` or `rdgrad` outputs was available; `mpshift` NMR shieldings are not read. An output without coordinates (`define`, `uff`) cannot be opened: open the job's `coord` file |
| GAMESS punch files | Without the AIMPAC section, the atoms generated by symmetry may be numbered differently from the GAMESS output, and the normal modes are not shown (they follow GAMESS's numbering). Charge and multiplicity are not in the file |
| Scene effects | Ambient occlusion, outlines and depth of field are screen-space approximations; shadows come from one light. Above 60,000 atoms the heavy effects wait to be asked for |
| Images | No CMYK colour profile (convert in a layout program); WebP is written lossless only |
| Negative Hessian eigenvalues | Counted from Gaussian and Q-Chem optimisation steps only; ORCA, Psi4 and the other programs do not get this plot |
| fchk files | No ECD rotatory strengths and no orbital contributions of the excited states; no IRC paths. Q-Chem fchk files hold no energies, so their steps have none. A checkpoint file's optimisation history is used only for an optimisation or scan job whose last step is the current geometry |
| Gaussian inputs | ONIOM layers are read from Cartesian inputs only, not from Z-matrix inputs |
| Layers not in the output | A Gaussian job that takes its molecule from the checkpoint (`Geom=Check`) lists no layers; nor does an ORCA QM/MM output without `QMAtoms`. For Gaussian they are read from the population analysis of the high-level calculation, which needs a second table at another geometry with electronic embedding (a single point with `EmbedCharge` cannot be read this way) and fails with `Pop=None`. Otherwise they are rebuilt from the link atoms only when the atoms bonded to their QM side are exactly as many as the program counted, which fails when part of the QM region is bonded to no link atom (waters, ions, a separate ligand). Otherwise they are taken from another file with the same atoms ([QM/MM and ONIOM](qmmm-oniom.md#outputs-that-do-not-list-the-layers)) |
| Clean-up | A generic force field for tidying sketches; not a published force field and not a physical method |
| Downloads | PubChem: the first compound a name matches, as its first 3D conformer. Compounds without one (salts, mixtures, large or very flexible molecules) are built from their SMILES by BlueMolecule's own builder. PDB: mmCIF only, and only the first biological assembly. A download is read whole into memory. BlueMolecule has no network settings of its own: downloads use those of the system or the browser |
| Conformer search | Ring conformations are not explored, and the energies come from the generic clean-up force field, so the ranking is rough. Up to 300 atoms |
| Crystal tools | Supercells repeat the cell along a, b and c (no other supercell matrices in the interface). Slabs are cut from the lattice of the cell as given: a conventional cell gives the surface cell of its lattice, which may be larger than the primitive one. The termination is chosen by a shift, not from a list of distinct terminations |
| Jobs | The jobs server runs jobs on its own machine, in its own queue; it does not submit to Slurm, PBS or LSF. Progress is read for ORCA, Gaussian, Amber and GROMACS only. Outputs are followed live up to 48 MB, and files are saved through the app up to 1 GB (larger ones with scp or rsync). Plain `http://` addresses other than 127.0.0.1 may be blocked by the desktop app; use HTTPS. A reboot of the server stops running jobs (they show as interrupted) |
| QM/MM inputs | From Amber topologies only (prmtop; not CHARMM PSF or GROMACS). For Gaussian: torsions of periodicity 1–4, one 1-4 scaling for the whole system, Lennard-Jones by the combination rule (no NBFIX, no 12-6-4), no CMAP, no extra points. ORCA's force field comes from `orca_mm`, sander places its own link atoms. The QM region is chosen by selection; there is no automatic QM region |
| Metal sites | MCPB.py's bonded model only (not nonbonded or cationic dummy models); one charge per element in a run; metals beyond Kr need the Gaussian inputs edited after step 1 (6-31G* has no basis for them) |
| Browser-only use | The single HTML file has no Open Babel and is limited by the browser's memory |
| Language | The interface and documentation are in English only |

## Ideas for future versions

Not promised, and in no particular order:
- the electrostatic potential computed from the wavefunction;
- ASCII Amber trajectories (`mdcrd`).

Validating the readers against real outputs comes before all of these. [Reports with example files](../CONTRIBUTING.md)
help most.
