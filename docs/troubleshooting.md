# Troubleshooting

## First step: the log and the version

- **Version:** Help (the **?** button) shows it in its title.
- **Log** of the desktop program:
  - Linux: `~/.local/share/org.bluemolecule.BlueMolecule/logs/bluemolecule.log`
  - Windows: `%LOCALAPPDATA%\org.bluemolecule.BlueMolecule\logs\bluemolecule.log`
  - macOS: `~/Library/Logs/org.bluemolecule.BlueMolecule/bluemolecule.log`
- Starting it from a terminal shows its messages: `bluemolecule calc.log` on Linux,
  `/Applications/BlueMolecule.app/Contents/MacOS/bluemolecule` on macOS.

Include the version, your system and what the log says in bug reports.

## The window does not start, or stays white (Linux)

The desktop program uses WebKitGTK. With some graphics drivers, especially NVIDIA on Wayland, its window stays
white or the program closes. Start it with one of these, and tell us which one helped:

```bash
WEBKIT_DISABLE_DMABUF_RENDERER=1 bluemolecule
WEBKIT_DISABLE_COMPOSITING_MODE=1 bluemolecule
```

If one works, you can put it before `bluemolecule` in the `Exec=` line of a copy of
`/usr/share/applications/BlueMolecule.desktop` in `~/.local/share/applications/`.

## Two BlueMolecule entries, or the old window opens (Linux)

A BlueMolecule 1.x installation is still there: its command in `~/.local/bin` comes before the new one. Remove it
with `./uninstall.sh` from the unpacked 1.x folder ([details](installation.md#coming-from-bluemolecule-1x)).

## Windows and macOS warnings

- **"Windows protected your PC"** when you start the installer: click **More info → Run anyway**. The installer is
  not code-signed.
- **macOS says it cannot check BlueMolecule for malicious software:** open it once, then click **Open Anyway** in
  **System Settings → Privacy & Security** (on older macOS: right-click the app, **Open**). See
  [installation](installation.md#macos).
- **macOS says BlueMolecule "is damaged":** this is the download quarantine. Run
  `xattr -dr com.apple.quarantine /Applications/BlueMolecule.app` in Terminal.

## Updates

- **"This is a test build of BlueMolecule, which does not look for updates":** only the installers from the
  Releases page update themselves; builds made elsewhere (for example the test builds of the cloud) do not.
- **"A new release is probably still being prepared"** or **"no update for this system yet":** a release's files
  appear about ten minutes after it is published. Try again a little later.
- **"The update did not carry a valid BlueMolecule signature" when updating 2.6.5 or earlier:** releases are signed
  with a new key since 2.6.6, which older versions do not know. Download the new version once from the
  [Releases page](https://github.com/fred4h/BlueMolecule/releases/latest); later updates install as before.
- **"BlueMolecule could not reach GitHub":** the computer is offline, or a proxy or firewall blocks GitHub. Try
  again later, or download the new version from the Releases page.
- **"The check did not succeed":** another failure; the dialog shows the updater's own message under it. Try again
  later, or download the new version from the Releases page.

## Downloads from PubChem or the PDB

- **Download is greyed out:** tick **Allow downloads from PubChem and the Protein Data Bank** in the dialog first.
- **"The server could not be reached":** the computer is offline, or a firewall or proxy blocks
  `pubchem.ncbi.nlm.nih.gov` or `files.rcsb.org`. BlueMolecule uses the system's network settings (the browser's for
  the HTML file).
- **"PubChem has no compound named …":** PubChem did not recognise the name. Try another name, or look the compound up
  on the PubChem website and type its CID.
- **"PubChem is busy" or "The PDB is busy":** the service asked for a pause. Try again in a moment.
- **A different compound than expected:** a name can match several compounds, and the first one is used. Type the CID
  instead.
- **"The PDB has no entry …, or no biological assembly for it":** check the ID; for an assembly, untick
  **biological assembly 1** to get the deposited coordinates.

## Jobs on your servers

- **"… cannot be reached":** check, in order:
  - the service runs on the server (`systemctl --user status bluemolecule-jobs`);
  - Tailscale, the VPN or the SSH tunnel is up on both sides;
  - the address in **Jobs → Servers…** is right.

  Jobs already sent keep running meanwhile. From your computer, `curl <address>/api/info` should answer with a
  "token" error (401), which means the server was reached.
- **A plain `http://` address does not connect** (except `http://127.0.0.1` through an SSH tunnel): the desktop app
  may block plain http. Use HTTPS (`tailscale serve`, the server's own certificate or a proxy).
- **"… does not accept the token":** copy it again from the server (`cat ~/.config/bluemolecule-jobs/token`).
- **A program is missing in New job…, or marked "not set up":** run the server's check,
  `python3 ~/.local/share/bluemolecule-jobs/bluemolecule-jobs.py --check`, and see
  [Programs](../extensions/jobs-server/README.md#programs).
- **A job failed:** **Log** shows `job.log`, with the setup messages and the program's errors, and the end of the
  output.

More in [Jobs](jobs.md) and the server's [troubleshooting](../extensions/jobs-server/README.md#troubleshooting).

## "Open With BlueMolecule" is missing for a file type

On Linux and macOS, the installer registers `.xyz .cube .cub .fchk .fch .molden .mol .sdf .mol2 .pdb .ent .cif
.mmcif .gro .gjf .cml .cjson .xsf .axsf`; on Windows, also `.log`, `.out`, `.inp` and the MD formats. On Linux and
macOS, outputs such as `.log` and `.out` are plain text to the desktop. Open them from inside BlueMolecule, by drag
and drop, or from the terminal with `bluemolecule file.log`. You can also choose BlueMolecule once in your file
manager's **Open With → Other application** dialog.

## A file does not open, or opens wrongly

- **"The format of … was not recognised"**: the content did not match any reader. Check that the file is complete
  and is one of the [supported formats](file-formats.md). With Open Babel installed, unknown formats are converted
  automatically.
- **A trajectory "has coordinates but no atom types"**: open the topology or structure (prmtop, psf, pdb, gro)
  first, then the trajectory ([details](large-files-and-trajectories.md#molecular-dynamics-trajectories)).
- **Missing data**, such as no vibrations, no excited states or wrong layers: look at **Reader notes** in the Info
  tab. Then please [report it](../CONTRIBUTING.md#reporting-a-file-that-is-read-wrongly) with a trimmed example
  file. This is the most valuable kind of bug report.
- **"Not enough memory"**: see [Large files](large-files-and-trajectories.md#when-memory-runs-out-anyway). Open
  the file again and load less of it (every Nth step, the last steps, vibrations without displacements), close
  other documents, or use the Qt window or a Chromium-based browser.
- **A NetCDF file is "a NetCDF 4 file"**: convert it to NetCDF 3 with `nccopy -k 64-bit-offset in.nc out.nc`
  ([details](large-files-and-trajectories.md#molecular-dynamics-trajectories)).

## A QM/MM or ONIOM output shows no layers

The output does not say which atom is in which layer. This happens with a Gaussian job that takes its molecule from
the checkpoint (`Geom=Check`, `Geom=AllCheck`), as in the second and later jobs of a series. BlueMolecule reads the
layers from the population analysis of the high-level calculation, or rebuilds them from the link atoms, when the
atoms it finds are exactly as many as Gaussian counted. When neither works (for example a single point with
electronic embedding, or `Pop=None`), click **ONIOM layers: not listed** in the Info tab, then **Open file with the
layers…**, and choose the input (`.gjf`, `.com`) or the output that started the series
([details](qmmm-oniom.md#outputs-that-do-not-list-the-layers)).

## The QM/MM energy graph looks wrong

BlueMolecule plots one total energy per optimisation step ([details](qmmm-oniom.md#energies-one-point-per-optimisation-step)).
If the curve still jumps between unrelated values, the output contains a layout the reader does not know. Please
report it with the output.

## The 3D view is blank or slow

BlueMolecule needs **WebGL 2**.
- On Linux, check that your graphics driver is installed. On old or virtual machines, the browser may fall back to
  slow software rendering.
- For very large systems, use the Lines or Hidden styles for the environment
  ([representations](representations.md)).

## Saving does not show a dialog

In Firefox and Safari, the single HTML file saves to the downloads folder. Check that folder. Chrome, Edge and the
installed versions show a Save dialog.

## Open Babel is not found

Install it ([how](installation.md#open-babel-optional)), make sure `obabel` runs in a terminal, and restart
BlueMolecule. It looks on your `PATH` and in the usual Homebrew, conda and `Program Files` folders. The Open Babel group
in Save as… shows "checking…" until `obabel` answers.
