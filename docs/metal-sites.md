# Metal sites: bonded parameters with MCPB.py

> **Vibe-coded, and not yet tried with the real programs.** An AI assistant wrote this helper from its author's
> requests and the MCPB.py tutorials. It was checked on synthetic structures and with stand-in programs, not with
> real MCPB.py, Gaussian or tleap runs. Check the files at each step listed below.
> [How it was made](vibe-coding.md).

Most force fields have no parameters for a metal bonded to a protein: a zinc held by cysteines and histidines, a
heme iron, a platinum drug on a histidine.

**MCPB.py** (AmberTools; P. Li and K. M. Merz Jr., *J. Chem. Inf. Model.* 2016, 56, 599) builds a **bonded model**
of each site:

- it cuts the site out (a small and a large model);
- it runs Gaussian on them;
- it derives the metal's bond and angle force constants and the site's charges;
- it writes a tleap input for the whole system.

**Export › Metal site parameters (MCPB.py)…** prepares all of it and runs it as a [job](jobs.md), or writes a script.

## Start from a protonated structure

MCPB.py needs every hydrogen, and residue and atom names that tleap knows. Prepare the structure first, then open
the result (PDB, mmCIF or Mol2) in BlueMolecule:

- `pdb4amber --reduce`;
- H++ or PDB2PQR;
- `savepdb` from tleap.

## The dialog

**Metal sites.** Each metal with the heavy atoms within the **bond cutoff** (2.8 Å, MCPB.py's `cut_off`), with
their distances.

- Tick the sites to parametrize. A metal with nothing within the cutoff is a free ion; a nonbonded model fits it.
- Each site has a **charge** (Zn²⁺, Fe²⁺/³⁺, Cu⁺/²⁺, Pt²⁺…).
- Na⁺, K⁺ and other alkali ions are counter-ions, not sites.

**Residue changes**, proposed from the site (untick any you do not want):

| Residue | Change |
|---|---|
| Histidine binding through ND1 | becomes HIE; an HD1 on that N is removed |
| Histidine binding through NE2 | becomes HID |
| Cysteine binding through SG | becomes CYM (thiolate); its HG is removed |
| Cysteines in a disulfide | become CYX |
| ASH or GLU binding through a carboxylate O | becomes ASP or GLU |

A histidine whose binding N carries the only ring hydrogen is flagged. Re-protonate it on the other N first: MCPB.py
builds its QM models from the atoms in the file.

**Other residues.** Every residue tleap would not know (a heme, a drug, an ammonia or chloride of a Pt complex…)
needs charges (mol2) and parameters (frcmod). For each one, choose:

- **antechamber (AM1-BCC, GAFF)**: made in the job, with the **net charge** you give;
- **my own mol2 + frcmod**: add them to the job (or the folder) yourself, with the residue and atom names of the PDB;
- **leave it out**: crystallisation additives such as SO4 or GOL.

**Options**

- **Force field:** ff14SB, or ff19SB (with OPC water).
- **Water model.**
- **Large model:** charges only, or optimise its hydrogens or all its atoms first (MCPB.py's `large_opt`, 1 by
  default here).
- **Spin of the small and large models:** 0 lets MCPB.py take the lowest. Set it for open-shell metals, such as
  high-spin Fe(II) (5) or Cu(II) (2).
- **Gaussian cores and memory.**

## What is written

- `NAME.pdb`: the structure for MCPB.py.
  - Residues are numbered from 1, with TER between chains and at chain breaks.
  - The residue changes above are applied.
  - Each metal is a residue of its own, named by its element (MCPB.py tells metals by these names); a heme's iron is
    taken out of the heme.
- `ZN.pdb`, `FE.pdb`…: one per kind of ion, for `metalpdb2mol2.py`.
- `LIG.pdb`: one per other residue made by antechamber.
- `NAME.in`: the MCPB.py input, with these lines:

      original_pdb NAME.pdb
      group_name NAME
      cut_off 2.8
      ion_ids 1520
      ion_mol2files ZN.mol2
      naa_mol2files LIG.mol2
      frcmod_files LIG.frcmod
      large_opt 1
      force_field ff14SB
      water_model TIP3P
      gaff 1

- `NAME_ss_bonds.txt`: the disulfide bonds. MCPB.py writes only the metal bonds into its tleap input, so these lines
  go in before tleap runs.
- `run_mcpb.sh`: the same steps as a script, for running by hand.
- `README_mcpb.txt`: the sites, the changes, the steps and the checks.

## The steps

    metalpdb2mol2.py -i ZN.pdb -o ZN.mol2 -c 2
    antechamber -fi pdb -fo mol2 -i LIG.pdb -o LIG.mol2 -c bcc -nc 0 -at gaff -rn LIG -pf y
    parmchk2 -i LIG.mol2 -o LIG.frcmod -f mol2
    MCPB.py -i NAME.in -s 1                 # the small and large models, three Gaussian inputs
    bm-link0 NAME_small_opt.com 8 16GB      # threads and memory of each Gaussian input (also _small_fc, _large_mk)
    g16 NAME_small_opt.com
    g16 NAME_small_fc.com
    formchk NAME_small_opt.chk NAME_small_opt.fchk
    g16 NAME_large_mk.com
    MCPB.py -i NAME.in -s 2                 # force constants (Seminario)
    MCPB.py -i NAME.in -s 3                 # RESP charges
    MCPB.py -i NAME.in -s 4                 # the tleap input
    bm-leap-bonds NAME_tleap.in NAME_ss_bonds.txt
    tleap -s -f NAME_tleap.in               # NAME_dry.prmtop, NAME_solv.prmtop and their coordinates

`bm-link0` and `bm-leap-bonds` are small helpers of the jobs server (version 1.2). `run_mcpb.sh` does the same with
`sed`.

The job is an Amber job that also uses Gaussian's setup on the server. Its log is `job.log`, with each step stamped.

## Metals beyond krypton (Pt, Ru, Au…)

MCPB.py's Gaussian inputs use 6-31G*, which has no basis for these metals. For them the job stops after step 1 (the
box *Stop after MCPB.py's step 1* is ticked). On the server, open the job's folder and edit the three `.com` files:

- `/GenECP` instead of `/6-31G*`, with a basis and ECP section for the metal (LANL2DZ, SDD or def2-TZVP);
- or use `ChkBasis` in the frequency job, which reads the basis from the checkpoint.

Then run the remaining steps listed in `README_mcpb.txt` and at the end of `run_mcpb.sh`.

## What to check

1. **After step 1.** Open `NAME_small_opt.com` and `NAME_large_mk.com` in BlueMolecule. Check that the metal has
   exactly its ligands, and the charge and multiplicity on the second line.
2. **After the Gaussian jobs.** `NAME_small_opt.log` ends normally, and `NAME_small_fc.log` has no imaginary
   frequency (open both in BlueMolecule).
3. **After step 2.** The metal–ligand force constants in `NAME_mcpbpy.frcmod` are reasonable.
4. **After tleap.**
   - Its output (in `job.log`) has no errors.
   - The total charge is what you expect.
   - The metal bonds are in `NAME_dry.prmtop`: open it with `NAME_dry.inpcrd` in BlueMolecule.

The [MCPB.py tutorials](https://ambermd.org/tutorials/advanced/tutorial20/mcpbpy.php) explain each step in detail.
The finished topology can go straight to [QM/MM inputs](qmmm-inputs.md) or an MD job.
