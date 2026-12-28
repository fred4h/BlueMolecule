# QM/MM inputs: Gaussian ONIOM, ORCA QM/MM, sander QM/MM

> **Vibe-coded, and not yet tried with the real programs.** An AI assistant wrote this helper from its author's
> requests and the programs' manuals. It was checked on synthetic Amber topologies and with stand-in programs, not
> with real Gaussian, ORCA or Amber runs. Before you trust a result, check the QM region, the charge and the
> multiplicity, and look at the first steps of the run. [How it was made](vibe-coding.md).

**Export › QM/MM input…** writes QM/MM inputs for a system prepared for Amber. You need its topology (prmtop) and a
geometry: open the prmtop, then its coordinates (rst7/inpcrd, a frame of a NetCDF or DCD trajectory). The geometry
used is the frame shown. Then choose the QM atoms and a program:

| Program | Tasks | What is written |
|---|---|---|
| **Gaussian ONIOM** (QM:Amber) | optimisation, transition state, frequencies, single point | one `.gjf` with every MM parameter of the topology inside it |
| **ORCA QM/MM** | optimisation, frequencies, molecular dynamics, single point | the `.inp`, a PDB of all atoms in the topology's order, the prmtop |
| **sander QM/MM** (Amber) | molecular dynamics, minimisation | `mdin`, `rst7` and prmtop; with ORCA or Gaussian, their template too |

The dialog shows the main file as you change things, with notes on what to check. Two buttons finish it:

- **Save .zip** saves every file plus a `README.txt`. The README lists the QM atoms by residue, the bonds cut at the
  boundary, the charge, the multiplicity and the commands to run.
- **Run on *server*…** sends the files as a [job](jobs.md). This needs version 1.2 of the jobs server for ORCA
  QM/MM and for sander with ORCA or Gaussian.

- [The QM region](#the-qm-region)
- [Gaussian ONIOM](#gaussian-oniom)
- [ORCA QM/MM](#orca-qmmm)
- [sander QM/MM](#sander-qmmm)
- [What to check](#what-to-check)

## The QM region

**QM atoms** takes a [selection](selection-language.md):

- `selected` uses the atoms picked in the view;
- `resid 64 120 145 or resname ZN` names residues;
- `same residue as within 3 of metal` takes every residue near a metal.

**Take** says how much of those residues goes in:

- **whole residues** (the default): every atom of each residue the selection touches;
- **side chains (cut at CA–CB)**: from CB outwards for amino acids; other residues (ligands, metals, water) go in
  whole;
- **the atoms as given**.

The note under the selection gives the number of QM atoms, link atoms and active atoms, and how much MM charge the QM
atoms carry. *Select them in the view* shows them.

**Link atoms.** Where the boundary cuts a bond, the MM atom is replaced in the QM calculation by a hydrogen on the
bond. The dialog warns about cuts that are best avoided:

- a bond to a metal (keep a metal and the atoms bonded to it together);
- a bond to a hydrogen;
- a peptide bond;
- any bond other than a single C–C bond between sp³ carbons;
- an MM atom bonded to two QM atoms.

**Charge and multiplicity** are suggested:

- the charge is the MM charges of the QM atoms added up and rounded (a warning appears when they do not add up to a
  whole number);
- the multiplicity is the lowest one the electron count allows (link hydrogens included).

For open-shell metals (Fe, Cu(II), Mn, Co…), set the multiplicity yourself.

**Active region.** For optimisations and ORCA MD, atoms within this distance of the QM atoms (whole residues) are
optimised or move, and the rest is frozen. 0 keeps only the QM atoms active.

## Gaussian ONIOM

The input is `ONIOM(method:AMBER=SoftOnly)=EmbedCharge`. It holds everything Gaussian needs:

- **Atoms:** each atom as `C-CT--0.0360 0 x y z L`: element, type and charge, then the freeze code (0 optimised,
  −1 frozen), the coordinates and the layer.
- **Link atoms:** `H-HLK n` on the MM atom bonded to QM atom *n*.
- **Connectivity:** the topology's bonds. The H–H "bond" of rigid water is left out.
- **MM parameters**, read from the topology:
  - `HrmStr1` (bonds), `HrmBnd1` (angles), `AmbTrs` (torsions, periodicities 1–4) and `ImpTrs` (impropers);
  - `VDW`: radius and well depth worked out from the topology's Lennard-Jones A and B coefficients;
  - `NonBon`: Amber's 1-4 scaling, or the topology's own.

  `SoftOnly` makes Gaussian use these parameters and nothing else. Its built-in Amber parameters are not mixed in.

Atom types are renamed where Gaussian could confuse them:

- `C*` becomes `CS`, `2C` becomes `T2C`;
- a GAFF `ca` next to an Amber `CA` becomes `ca1`.

Angle and torsion types that Gaussian makes from the connectivity but the topology lacks get zero force constants.
A note says how many there were.

**Options**

- **Embedding:** electronic (the MM charges polarise the QM region; the default) or mechanical.
- **Water/ions within (Å):** leave out water molecules and ions farther than this from the QM region, to keep the
  input small. 0 keeps everything; proteins and ligands always stay.
- **Basis section:** with `GenECP` (an ECP for Pt, Ru, Au…), paste the basis and ECP section. It goes after the MM
  parameters, where Gaussian expects it.

**Limits.** The dialog warns when the topology has something Gaussian's Amber force field cannot hold:

- torsion terms with a periodicity above 4;
- CMAP corrections (ff19SB);
- Lennard-Jones pairs off the combination rule (NBFIX, 12-6-4 ions);
- several 1-4 scalings in one system (protein with GLYCAM sugars; Gaussian takes one);
- massless extra points (4-point water such as OPC or TIP4P-Ew), which Gaussian cannot use at all. Use ORCA or
  sander for those systems, or re-solvate with a 3-point water.

## ORCA QM/MM

The input uses ORCA's `%qmmm` block. It reads its force field from `NAME.ORCAFF.prms`, which ORCA's own converter
makes from the prmtop:

    orca_mm -convff -AMBER NAME.prmtop
    orca NAME.inp > NAME.out

A job on the jobs server runs `orca_mm` first by itself.

**What the input holds**

- `QMAtoms {…} end` and `ActiveAtoms {…} end`, counted from 0, as ranges. A very long active list goes into the
  PDB's B-factor column instead, with `Use_Active_InfoFromPDB true`.
- `*pdbfile charge multiplicity NAME.pdb`: the charge and multiplicity are those of the QM region.
- ORCA adds the link atoms itself.

The **QM keywords** go on the `! QMMM …` line. The def2 basis sets carry their own ECPs for heavy metals. Large active
regions use `L-Opt`.

**Molecular dynamics** writes a `%md` block:

    %md
      Timestep 0.5_fs
      Restart IfExists
      Initvel 300_K No_Overwrite
      Thermostat NHC 300_K Timecon 100_fs
      Dump Position Stride 10 Filename "NAME.md.xyz"
      Run 2000
    end

Only the active atoms move. Run the same input again to continue from `NAME.mdrestart`.

`orca_mm` takes the elements from the topology. A note asks you to check that metals got the right element in ORCA's
output.

## sander QM/MM

The `mdin` has `ifqnt=1` and a `&qmmm` namelist:

- `qmmask='@…'`, the QM atoms counted from 1;
- `qmcharge` and `spin`;
- `qmcut`;
- `qmshake=0`;
- `writepdb=1`.

sander places the link atoms itself.

**QM program**

- **DFTB3** or **PM6**, built into sander. They are closed-shell only, and DFTB3's 3OB parameters cover few metals.
  The dialog says when an element has no parameters.
- **ORCA** or **Gaussian**, run by sander at every step (`qm_theory='EXTERN'`). The keywords go into `orc_job.tpl` or
  `gau_job.tpl`, which sander reads (`use_template=1`). The job runs sander with ORCA's or Gaussian's setup from the
  jobs server, so sander finds it. With an external program the QM atoms see the MM charges within `qmcut` (no QM
  Ewald).

**Settings**

- **MD:** Langevin thermostat, SHAKE on the MM hydrogens only.
- **Minimisation:** steepest descent, then conjugate gradient.
- **Periodic systems** (a box in the topology): PME, and the box from the current frame.
- **Restrain beyond (Å):** holds residues farther from the QM region with positional restraints.

## What to check

1. **The QM region.** Open `README.txt`. Every residue whose chemistry matters should be there, and the cut bonds
   should be C–C single bonds.
2. **Charge and multiplicity.** For metals, ligands and cut residues, count by hand.
3. **The first steps.** Check the first steps of the run: an energy that jumps or a QM region that falls apart means
   something above is wrong.
4. **Gaussian only: the MM energies.** Compare a single point of the MM part with sander's
   (`#p Amber=SoftOnly Geom=Connectivity` on the same atoms, no ONIOM). The bonded terms should agree; the
   non-bonded ones differ with cutoffs and periodic boundaries.

These helpers prepare inputs. They do not replace reading each program's manual on QM/MM: the
[Gaussian ONIOM](https://gaussian.com/oniom/) page, ORCA's *Multiscale simulations* chapter and the Amber manual's
QM/MM chapter.
