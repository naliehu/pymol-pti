# Protein Interface Analysis (PTI) — a PyMOL plugin for protein interface analysis

**English** | [简体中文](README.zh-CN.md) | [日本語](README.ja.md)

A Qt GUI plugin for **PyMOL ≥ 2.4.0** that automates the whole chain: load two
molecules → find interface residues automatically → draw hydrogen bonds, salt
bridges, hydrophobic contacts and π–π stacking → export a transparent PNG.

**Supported by v1.2.0:**

| Side A | Side B | Typical use |
|---|---|---|
| Protein | Protein / peptide | Protein–protein complexes |
| Protein / nucleic acid | Ligand (HETATM) | Protein–small molecule, protein–cofactor |
| Protein | Nucleic acid (DNA/RNA) | Protein–DNA, protein–RNA |
| Protein / nucleic acid / ligand | Water, ions | Crystal water / metal-ion interfaces |

Default behaviour: **5.0 Å hydrogen bonds**, interface residues found and
labelled automatically, **native π–π stacking enabled**; salt bridges and
hydrophobic contacts are disabled by default; thresholds can be switched to
**3.0 / 2.5 Å**.

---

## 1. Feature overview

| Feature | Default | Notes |
|---|---|---|
| Automatic interface residues | On | With exactly two molecular objects a QTimer checks every 0.8 s and analyses automatically; one label per interface residue |
| Hydrogen bonds | On, 5.0 Å | Heavy-atom distance + donor/acceptor + angle; supports protein, nucleic acid, ligands, water |
| Salt bridges | Off | Charged protein groups, nucleic-acid phosphate, ligand carboxyl/phosphate oxygen, metal ions; 4.0 Å default |
| Hydrophobic interface | Off | Protein side-chain carbons + nucleic-acid/ligand carbons; 4.0 Å default, orange dashed lines |
| π–π stacking | On, 5.5 Å | Native geometric detection (Phe/Tyr/Trp/His + nucleic-acid bases); ligand rings can optionally be supplemented by external PLIP |
| Transparent PNG | One click | 1600×1200, 150 dpi, RGBA, alpha=0 at all four corners |
| CSV / PSE | One click | Interaction table + reproducible session |
| No-result message | Built in | Says so explicitly when nothing is found within the thresholds; never raises |
| Object-count validation | Built in | Stops with a message when there are 0/1/≥3 molecular objects |

---

## 2. Files and module responsibilities

```text
pymol-pti/
├─ pymol_pti/                  # plugin package (the only top-level directory in the ZIP)
│  ├─ __init__.py              # menu, PyMOL commands, auto-analysis timer
│  ├─ gui.py                   # Qt GUI panel
│  ├─ controller.py            # object validation, orchestration, summary, auto-analysis
│  ├─ core.py                  # pure-Python geometry/chemistry kernel (no PyMOL dependency)
│  ├─ pymol_io.py              # PyMOL read/write, selections, labels, distance objects, display
│  ├─ render.py                # transparent PNG/CSV/PSE export
│  ├─ plip_bridge.py           # optional external PLIP invocation and XML parsing
│  └─ constants.py             # version, colours, thresholds, residue classification tables
├─ pti_plugin.py               # compatibility entry point
├─ install.py                  # install/uninstall into the PyMOL startup directory
├─ tests/                      # headless and GUI acceptance tests
├─ testdata/1YCR.pdb           # protein–peptide test data
├─ test_output/                # test artefacts (not shipped in the release ZIP)
└─ dist/                       # release ZIP
```

### 2.1 Module responsibilities

- **`__init__.py`**: `__init_plugin__` registers the menu `PluginQt > Protein Interface Analysis (PTI)`, registers the 5 commands and starts the 0.8 s auto-analysis timer; when the Qt menu API is unavailable it falls back to the classic `app.menuBar`, and if that also fails `pti_panel` remains usable.
- **`gui.py`**: object drop-downs, threshold drop-down, salt-bridge/hydrophobic/π–π/label/auto-analysis checkboxes, optional PLIP path, output settings, buttons, log and status bar.
- **`controller.py`**: the single orchestration layer; validates "exactly two molecular objects", calls `core.analyze`, optionally supplements with PLIP, calls `pymol_io.apply_result` and `render.export_bundle`, and maintains `STATE` plus the human-readable summary.
- **`core.py`**: pure-Python kernel taking a list of `AtomRecord`; grid neighbour search, interface residues, hydrogen bonds, salt bridges, hydrophobic contacts, π–π geometry; imports no PyMOL, so it is unit-testable.
- **`pymol_io.py`**: object discovery and classification, `AtomRecord` reading, `PTI_*` selections/distance objects/labels/CGO display, cleanup.
- **`render.py`**: transparent ray rendering, framing, PNG/CSV/PSE; failed exports degrade to a warning.
- **`plip_bridge.py`**: discovers an external PLIP environment, runs `plip.plipcmd`, parses `pi_stack` from `report.xml` and maps results back to objects A/B. PLIP is not distributed with the plugin.
- **`constants.py`**: version, thresholds, colours, residue classification, donor/acceptor tables, π-ring templates, object prefixes.

---

## 3. Installation

### Option A: one-shot installer (recommended)

Run this from the repository root (replace `<PyMOL install dir>` with the real
path on your machine; on Windows that is typically `C:\Program Files\PyMOL` or
`C:\Users\<username>\PyMOL`):

```powershell
& "<PyMOL install dir>\python.exe" .\install.py
```

Without arguments, `install.py` auto-detects the startup directory inside the
install tree:

```text
<PyMOL install dir>\Lib\site-packages\pmg_tk\startup
```

You can also pass the target directory explicitly: `& "<PyMOL install dir>\python.exe" .\install.py --dir "<startup dir>"`.

Restart PyMOL after installing; the menu appears as:

```text
Plugin > PluginQt > Protein Interface Analysis (PTI)
```

> On this machine `pymol.plugins.get_startup_path(True)` returns an empty list under PyMOL 2.4, and a standalone `%APPDATA%\pymol\startup` is not necessarily loaded either. `install.py` therefore probes `pmg_tk/startup` inside the install tree first and only falls back to `%APPDATA%\pymol\startup` (with a message) when that fails.

### Option B: install the ZIP through Plugin Manager

1. Get `dist/pymol_pti-1.2.0.zip`.
2. `Plugin > Plugin Manager > Install New Plugin`.
3. Pick the ZIP; it contains a single top-level package `pymol_pti/` with `__init__.py`.
4. Restart PyMOL.

### Option C: manual copy

```powershell
Copy-Item -Recurse -Force .\pymol_pti `
  "<PyMOL install dir>\Lib\site-packages\pmg_tk\startup\pymol_pti"
```

Do not copy `__pycache__`.

### Uninstall

```powershell
& "<PyMOL install dir>\python.exe" .\install.py --uninstall
```

Or delete the `pymol_pti` folder under `startup` and restart PyMOL.

---

## 4. Quick start

### 4.1 Prepare two molecular objects

The plugin requires **exactly two molecular objects**, and object names must not
contain spaces or special characters. All four combinations are supported:

```text
# protein–protein/peptide (two objects)
load complex.pdb, raw
create receptor, raw and chain A
create peptide,  raw and chain B
delete raw

# protein–ligand (one protein object, one ligand object)
load protein.pdb, receptor
load ligand.pdb,  ligand

# protein–nucleic acid
load protein.pdb, protein
load dna.pdb,     dna

# protein–water/ions
load complex.pdb, raw
create protein, raw and polymer
create waters,  raw and resn HOH
create ions,    raw and resn ZN+MG+CA+NA+CL
delete raw
```

If the complex is **a single object** (protein + ligand/water/ions in one PDB),
split it into two objects first:

```text
create receptor, 1ABC and polymer
create ligand,   1ABC and resn LIG
# or create waters, 1ABC and resn HOH
delete 1ABC
```

> The plugin never splits several molecules inside one object automatically; that keeps the acceptance boundary honest — "object count must be exactly two, otherwise analysis stops".

### 4.2 GUI workflow (recommended)

1. Load two objects (e.g. `receptor`, `ligand`).
2. Menu `Plugin > PluginQt > Protein Interface Analysis (PTI)` to open the panel.
3. Keep the defaults: 5.0 Å, salt bridges/hydrophobic unchecked, `Label interface residues`, `π–π stacking` and `Auto analysis` checked.
4. Analysis runs automatically within 0.8 s of loading; you can also press **Analyze and label**.
5. Press **One-click analyze and export** → PNG/CSV/PSE.
6. For 3 Å / 2.5 Å: switch the drop-down and re-analyse.
7. For salt bridges/hydrophobic: tick the boxes and re-analyse.
8. For ligand π–π: tick PLIP, point it at the original complex PDB, then analyse manually.

The default output directory is `%USERPROFILE%\PTI_output`; with the file name
left empty it becomes `PTI_<objectA>_<objectB>.png`.

### 4.3 Command-line workflow

```text
pti_panel

# pick the two current objects automatically; 5 Å hydrogen bonds + native π–π
pti_analyze

# explicit objects, 5 Å, hbonds on, salt off, hydrophobic off, labels on
pti_analyze receptor, ligand, 5.0, 1, 0, 0, 1

# 3 Å + salt bridges + hydrophobic + labels
pti_analyze receptor, ligand, 3.0, 1, 1, 1, 1

# analyse and export straight into a directory
pti_analyze receptor, ligand, 2.5, 1, 0, 0, 1, 1, C:/figures

# export the current view only, as a transparent PNG
pti_export C:/figures/view.png

pti_auto 0
pti_summary
pti_clear
```

Parameter order:

```text
pti_analyze [objA], [objB], [cutoff], [hbonds], [salt], [hydrophobic],
            [label], [export], [outdir], [width], [height], [dpi],
            [pi], [plip], [plip_pdb]
```

Booleans use `1/0`; when `objA/objB` are left empty the two current molecular
objects are taken automatically. `pi=1` enables native π–π; `plip=1` requires a
local PLIP installation, and `plip_pdb` should point at the original complex PDB.

---

## 5. Key functions and parameters

### 5.1 `core.AnalysisOptions`

| Parameter | Default | Meaning |
|---|---|---|
| `cutoff` | `5.0` | Hydrogen-bond heavy-atom distance limit (Å); only 5.0/3.0/2.5 allowed |
| `interface_cutoff` | `None` | Interface-residue contact threshold; `None` means `max(4.0, cutoff)` |
| `salt_cutoff` | `4.0` | Distance limit between charged groups forming a salt bridge |
| `hydrophobic_cutoff` | `4.0` | Hydrophobic carbon–carbon distance limit |
| `find_hbonds` | `True` | Whether to look for hydrogen bonds |
| `find_salt` | `False` | Whether to look for salt bridges |
| `find_hydrophobic` | `False` | Whether to look for hydrophobic contacts |
| `hbond_min_angle` | `110.0` | Minimum D-H…A angle when hydrogens are present |
| `hbond_heavy_min_angle` | `90.0` | Minimum X-D…A angle when hydrogens are absent |
| `label_interface` | `True` | Whether to draw residue labels |
| `find_pi` | `False` (kernel) / `True` (GUI/CLI) | Whether to look for π–π stacking |
| `pi_cutoff` | `5.5` | Centroid distance limit between aromatic rings |
| `pi_parallel_angle` | `30.0` | Maximum normal angle for parallel stacking |
| `pi_t_angle` | `60.0` | Minimum normal angle for T-shaped stacking |
| `pi_max_offset` | `2.0` | Maximum lateral offset for parallel stacking |
| `pi_planarity` | `0.35` | Maximum RMS coplanarity of ring atoms |
| `use_plip` | `False` | Whether to supplement π–π with external PLIP |
| `plip_pdb` | `None` | PDB input for PLIP; empty means a temporary export |

### 5.2 `core.analyze(atoms_a, atoms_b, options=None, obj_a="A", obj_b="B")`

```python
result.iface_a / result.iface_b        # set[ResidueKey]
result.hbonds                          # list[Interaction]
result.salt_bridges                    # list[Interaction]
result.hydrophobic_contacts            # list[HydrophobicContact]
result.pi_stacks                       # list[PiStack]
result.stats                           # atom counts, contact counts, elapsed time, per-type counts, PLIP count
result.warnings                        # list[str]
result.total_interactions
result.obj_a / result.obj_b / result.options
```

`PiStack`: `ring_a`/`ring_b` (`Ring`), `distance`, `angle`, `offset`, `geometry`
(`parallel`/`t-shaped`/`parallel (PLIP)`/`t-shaped (PLIP)`), `source`.

### 5.3 `controller.analyze(...)`

```python
controller.analyze(obj_a=None, obj_b=None, options=None,
                   export=False, outdir=None, basename=None,
                   width=1600, height=1200, dpi=150, save_session=True)
```

- Calls `resolve_pair()` first to enforce "exactly two molecular objects", then reads atoms, runs `core`, optionally runs PLIP, draws, and optionally exports.
- Problems the user can fix raise `core.AnalysisError`; the GUI catches it and shows a dialog.
- Failed exports degrade to a warning and never block the analysis result.
- Auto-analysis forces PLIP off (PLIP can take seconds, which does not fit a 0.8 s poll).

### 5.4 `render.export_bundle(...)`

```python
render.export_bundle(result, outdir, basename=None,
                     width=1600, height=1200, dpi=150,
                     save_session=True, transparent=True)
```

Returns `{"png": ..., "csv": ..., "pse": ..., "warnings": [...]}`. The PNG is
produced with `ray_opaque_background=0` plus a white `bg_rgb`; the CSV is
written as UTF-8 with BOM.

### 5.5 PyMOL object names

| Object | Content |
|---|---|
| `PTI_complex` | Merged copy of both objects (framing/rendering) |
| `PTI_iface_A` / `PTI_iface_B` | Interface-residue selections |
| `PTI_Hbonds` / `PTI_hbond_0001...` | Hydrogen-bond summary / individual bonds |
| `PTI_salt_*` / `PTI_salt_bridges` | Individual / summary salt bridges |
| `PTI_hydrophobic_*` / `PTI_hydrophobic` | Individual / summary hydrophobic contacts |
| `PTI_PiStacks` | π–π centroid CGO summary (magenta dashed lines + small spheres) |

---

## 6. Decision rules (auditable)

### 6.1 Interface residues

- Reads **all heavy atoms** of both objects; protein, nucleic acid, ligand, water and ions can each serve as one side.
- Uses `max(4.0, cutoff)` as the contact threshold, builds a grid over side B and queries the neighbourhood for every atom of side A.
- Any heavy-atom pair within the threshold puts both residues into the interface.
- Residues are de-duplicated by `(resn, resi, ins_code, chain, segi)`; each residue gets one label (`CA` preferred, otherwise the first heavy atom) in the form `RES`+`resi`.

### 6.2 Hydrogen bonds

- Protein: backbone N (except Pro) and side-chain donors, O/S acceptors; `CYS/SG` counts as a weak donor/acceptor.
- Nucleic acid: base N6/N1/N2/N3/N4 donors, N1/N3/N7/O2/O4/O6 acceptors; phosphate/sugar O as acceptors; sugar hydroxyl O only as a donor when explicit H is present.
- Water: O as acceptor; a donor only when explicit H is present.
- Ligand: N as a generic donor, N/O/S as acceptors; O/S only as donors when explicit H is present.
- Ions never participate in hydrogen bonds; the log says so.
- Distance ≤ `cutoff`; with hydrogens D-H…A ≥ 110°, without hydrogens X-D…A ≥ 90°; if no heavy-atom neighbour exists the contact is recorded distance-only and flagged.
- Strength: ≤3.2 Å strong, ≤4.0 Å moderate, otherwise weak.

### 6.3 Salt bridges (optional)

- Protein: `ASP OD1/OD2`, `GLU OE1/OE2` and C-terminal `O/OXT` are negative; `LYS NZ`, `ARG NE/NH1/NH2`, `HIS ND1/NE2` and the N-terminal `N` are positive.
- Nucleic acid: `OP1/OP2/O1P/O2P/O3P` count as −1.
- Metal ions: formal charges from `ION_CHARGES`.
- Ligand: oxygens listed in `LIGAND_NEGATIVE_OXYGENS` count as −1; this is a name heuristic, not a formal-charge lookup.
- Distance ≤ `salt_cutoff` and opposite charges; only the closest pair per residue pair is kept.

### 6.4 Hydrophobic interface (optional)

- Protein side-chain carbons, nucleic-acid carbons and ligand carbons all participate; water and ions are excluded.
- Carbon–carbon distance ≤ `hydrophobic_cutoff`; de-duplicated per residue pair, closest kept.
- Orange dashed lines, for locating hydrophobic patches quickly — not a molecular surface.

### 6.5 π–π stacking

**Native geometry** (default):

- Protein Phe/Tyr/Trp/His versus purine/pyrimidine rings; coordinates are taken by ring-template atom names, then centroid, SVD plane and normal are computed.
- Centroid distance ≤ `pi_cutoff=5.5 Å`; ring-atom coplanarity RMS ≤ `0.35 Å`.
- Parallel: normal angle ≤ 30° and lateral offset ≤ 2.0 Å; T-shaped: normal angle ≥ 60°.
- Ligand aromatic rings are not guessed from atom names (PDB files often lack bond orders), so the native analysis never invents ligand π–π contacts.

**External PLIP supplement** (optional):

- Requires a local PLIP environment; the plugin looks it up in the order `PTI_PLIP_PYTHON` → `~/plip-env/python.exe` → the `plip` command.
- In the GUI tick "supplement π–π with external PLIP" and **prefer the original complex PDB**. A temporary PyMOL export may lose ligand CONECT/aromaticity, which makes PLIP misread aromatic rings as saturated ones.
- PLIP runs as `plip.plipcmd -f complex.pdb -x -s --nohydro` and the plugin reads `pi_stack` from `report.xml`; `type=P` becomes parallel, `type=T` becomes T-shaped.
- Results are merged with the native π–π contacts and de-duplicated; a PLIP failure only adds a warning and never blocks the native analysis.

---

## 7. Output

```text
PTI_<A>_<B>.png    1600×1200 RGBA, transparent background
PTI_<A>_<B>.csv    interaction table (UTF-8 BOM)
PTI_<A>_<B>.pse    PyMOL session after analysis
```

Measured PNG properties: RGBA; all four corners `(255,255,255,0)`; molecular
region alpha=255; framing `buffer=1.2`.

> **Licence note**: an unlicensed/evaluation copy of PyMOL may overlay a Schrödinger evaluation watermark on ray-rendered images. That is PyMOL licence behaviour, not something the plugin draws, and the alpha channel itself is unaffected. Use a licensed PyMOL when you need clean figures.

---

## 8. Edge cases and messages

| Situation | Behaviour |
|---|---|
| 0 molecular objects | Reports "no molecular objects detected" and does not analyse |
| 1 molecular object | Reports that only one was found; exactly two are required |
| ≥3 molecular objects | Reports N detected and stops; asks you to delete the extras |
| Object name with spaces/special characters | Listed in the warnings; `rename` and retry |
| No interaction within the thresholds | Dialog "no interactions found", noting that interface residues are still labelled using the interface threshold |
| Structure missing `resn/resi` | `AnalysisError` naming the missing fields; that run stops |
| No hydrogens | Analysis proceeds, using heavy-atom distances and X-D…A angles |
| Protein interface residue without `CA` | Labelled at the first heavy atom instead of being skipped |
| Unknown ligand charge | Salt bridges use the name heuristic; the log asks you to verify formal charges |
| Ligand ring not natively recognisable | Natively skipped with a notice; enable PLIP and pass the original PDB |
| PLIP not installed | Suggests the install command/path; native π–π continues |
| PLIP input without aromaticity | Suggests the original PDB; no exception is raised |
| Output directory not writable | Analysis results are kept; the export warning shows in the log |

---

## 9. Tests and acceptance

Measured on this machine (PyMOL 2.4.0 / Python 3.7.7 / Windows):

```text
tests/test_headless.py     ALL 86 CHECKS PASSED
tests/gui_default.py       PASS (defaults 5.0 / salt off / hydro off / labels on; auto analysis result=True, hbonds=8)
tests/test_plip_bridge.py  1EVE: 2 parallel (PLIP) contacts, 3.88/4.12 Å
install.py --dry-run       detects pmg_tk/startup
install.py --dir <temp>    copies 8 files, no __pycache__
```

Key measurements (1YCR, chain A = MDM2 (85 aa), chain B = p53 peptide (13 aa)):

| Item | 5.0 Å | 3.0 Å | 2.5 Å |
|---|---:|---:|---:|
| Interface residues A / B | 24 / 11 | 17 / 11 | 17 / 11 |
| Hydrogen bonds | 8 | 0 | 0 |
| Salt bridges (when enabled) | 1 | — | — |
| Hydrophobic contacts (when enabled) | 10 pairs / 23 atoms | — | — |

Coverage: ligand/nucleic-acid/water/ion interfaces, native π–π parallel/T-shaped,
nucleic-acid rings, PLIP XML parsing and A/B mapping.

Re-run:

```powershell
$env:PYTHONIOENCODING = 'utf-8'
& "<PyMOL install dir>\python.exe" -u -m pymol -cq .\tests\test_headless.py
```

---

## 10. Known limitations

- Requires **two independent molecular objects**; protein + ligand/water/ions inside one object must be split with `create` first.
- Ligand formal charges are not read; salt bridges use atom-name heuristics. Strict charge states need external preprocessing.
- No hydrogens are generated and no protonation/tautomer handling is done; without hydrogens, hydrogen bonds are geometric approximations.
- Water acts as a donor only with explicit H; crystal waters usually have none, so they act mainly as acceptors.
- Metal coordination bonds are neither salt bridges nor hydrogen bonds here; currently only charge–distance hints are reported.
- Native π–π recognises template rings of protein/nucleic acid only; ligand rings need the PLIP supplement.
- PLIP is an optional external dependency and is not distributed with the plugin; you must provide its environment.
- The watermark of an evaluation PyMOL cannot be removed by the plugin.

## 11. Version history

- `1.2.0` — native π–π stacking plus optional PLIP supplement; 86 headless acceptance checks; documentation update.
- `1.1.0` — protein–protein/ligand/nucleic-acid/water–ion support; 68 headless acceptance checks.
- `1.0.0` — first installable release (protein–protein).

## 12. Licence and deliverables

The code is released under the **BSD 3-Clause License**, see `LICENSE`; it is
compatible with the PyQt stack PyMOL itself uses.

| File | Purpose |
|---|---|
| `pymol_pti/` | Plugin package (8 `.py` modules including `__init__.py`) |
| `install.py` | Install/uninstall script |
| `dist/pymol_pti-1.2.0.zip` | PyMOL Plugin Manager package |
| `tests/test_headless.py` | 86 headless acceptance checks |
| `testdata/1YCR.pdb` | Protein–peptide acceptance data |
| `test_output/` | Test/export artefacts (generated at runtime, not tracked) |
