# Protein Interface Analysis (PTI)

**Protein Interface Analysis (PTI)** is a PyMOL 2.4+ GUI plugin for two-object
interface analysis. It finds interface residues automatically, draws hydrogen
bonds (5.0 Å default; 3.0/2.5 Å selectable), and optionally shows salt bridges,
hydrophobic contacts and π–π stacking. One click exports a transparent
1600×1200 PNG, a CSV interaction table and a reproducible `.pse` session.

- Source and releases: <https://github.com/naliehu/pymol-pti>
- License: BSD-3-Clause

## Supported pairs

| Partner A | Partner B | Example |
|---|---|---|
| protein | protein / peptide | protein–protein complex |
| protein / nucleic acid | ligand (HETATM) | protein–small molecule, cofactor |
| protein | nucleic acid | protein–DNA / protein–RNA |
| protein / nucleic acid / ligand | water, ion | crystal-water or metal-ion interface |

Exactly two molecular objects must be loaded. A third object is rejected with a
clear message; select the intended partners explicitly. Two objects that are
both water/ions are not treated as an interface.

## Installation

### Plugin Manager (recommended)

1. Download `pymol_pti-1.2.0.zip` from the GitHub Releases page.
2. In PyMOL open **Plugin → Plugin Manager → Install New Plugin**.
3. Choose the ZIP file and install it.
4. Restart PyMOL and open **Plugin → Protein Interface Analysis (PTI)**.

### Manual

Run from the unpacked repository:

```bash
python install.py
```

The installer copies the `pymol_pti` package into PyMOL's `pmg_tk/startup`
directory. Use `python install.py --uninstall` to remove it.

## Quick start

```pymol
load complex.pdb, raw
create protA, raw and chain A
create protB, raw and chain B
delete raw
```

When exactly two molecular objects exist, PTI analyzes automatically within
0.8 s. Select A/B in the panel and click **Analyze & label** if needed.

- **H-bond cutoff**: 5.0 Å (default), 3.0 Å or 2.5 Å.
- **Salt bridges** and **hydrophobic contacts**: off by default; enable in the
  panel. Default cutoff 4.0 Å for both.
- **π–π stacking**: native geometry for Phe/Tyr/Trp/His and nucleic-acid bases,
  centroid cutoff 5.5 Å. Ligand aromatic rings are not guessed; provide the
  original PDB and an optional PLIP environment to add them.

## PyMOL commands

| Command | Purpose |
|---|---|
| `pti_panel` | Open/raise the Qt panel |
| `pti_analyze [A, B]` | Analyze and label interface residues |
| `pti_figure [A, B, png]` | Analyze and export the transparent figure bundle |
| `pti_clear` | Remove PTI objects, selections, labels and distance lines |
| `pti_version` | Print the plugin version |

## Optional PLIP supplement for ligand π–π

Native π–π intentionally skips ligand aromatic rings. To add them, create a
Python 3.10 environment with PLIP and Open Babel, then point the plugin at it:

```bat
conda create -n plip-env -c conda-forge python=3.10 openbabel=3.1.1 plip=2.3.0
set PTI_PLIP_PYTHON=%USERPROFILE%\plip-env\python.exe
```

In the panel enable **π–π (PLIP supplement)** and select the **original PDB**.
The plugin runs `plip.plipcmd` on that PDB; the PyMOL-exported PDB is not used
for PLIP because it may lose ligand bond/aromaticity information.

## Limitations

- Interface analysis works on atoms with residue names/numbers. Objects without
  residue information are rejected with an explanation; run `alter`/`modify` to
  assign residue names first.
- Hydrogen bonds are heavy-atom distance/angle heuristics unless hydrogens are
  present; no protonation optimization is performed.
- The plugin is tested with PyMOL 2.4.0 and Python 3.7.7 on Windows. PyMOL 2.4+
  and its matching Python are required.
- PLIP is GPL-2.0-or-later and is invoked as an optional external program, not
  bundled with this plugin.

## Citation

If PTI helps your work, cite the GitHub repository and the methods it builds on
(PyMOL; PLIP for optional ligand π–π).
