# -*- coding: utf-8 -*-
"""Headless acceptance tests for the PTI plugin.

Run with:
    "<PyMOL install dir>\\python.exe" -u -m pymol -cq tests\\test_headless.py

The script exits with an AssertionError (non-zero) on the first failure and
prints a compact PASS line for every check.
"""

import math
import os
import shutil
import sys
import tempfile

ROOT = os.environ.get("PTI_ROOT", "")
if not ROOT:
    candidates = [
        os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
        # PyMOL executes -cq scripts with __file__ pointing at pymol/__init__.py;
        # the real script path is the last sys.argv entry.
        os.path.dirname(os.path.dirname(os.path.abspath(sys.argv[-1]))),
        os.path.dirname(os.path.dirname(os.path.abspath(sys.argv[0]))),
        os.getcwd(),
    ]
    for candidate in candidates:
        if os.path.isdir(os.path.join(candidate, "pymol_pti")):
            ROOT = candidate
            break
if not ROOT or not os.path.isdir(os.path.join(ROOT, "pymol_pti")):
    raise RuntimeError("Cannot locate pymol_pti; set PTI_ROOT to the project directory")
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from pymol import cmd  # noqa: E402

from pymol_pti import controller, core, plip_bridge, pymol_io, render  # noqa: E402

PDB = os.path.join(ROOT, "testdata", "1YCR.pdb")
OUT = os.path.join(ROOT, "test_output", "headless")
PASSED = []


def check(label, condition, detail=""):
    if not condition:
        raise AssertionError("%s failed %s" % (label, detail))
    PASSED.append(label)
    print("PASS  " + label)


def reset_two():
    cmd.reinitialize()
    cmd.load(PDB, "raw")
    cmd.create("protA", "raw and chain A")
    cmd.create("protB", "raw and chain B")
    cmd.delete("raw")
    controller.clear()
    controller.STATE.last_result = None


def options(**kwargs):
    base = dict(cutoff=5.0, find_hbonds=True, find_salt=False,
                find_hydrophobic=False, label_interface=True)
    base.update(kwargs)
    return core.AnalysisOptions(**base)


def _coord(selection):
    model = cmd.get_model(selection)
    if not model.atom:
        raise AssertionError("no atom for " + selection)
    return tuple(model.atom[0].coord)


def _pdb_text(records):
    lines = []
    for index, (record, resn, resi, chain, name, element, coord) in enumerate(
            records, 1):
        x, y, z = coord
        lines.append(
            "%-6s%5d %-4s %3s %1s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f"
            "          %2s"
            % (record, index, name, resn, chain, resi, x, y, z, 1.0, 0.0,
               element))
    lines.append("END")
    return "\n".join(lines) + "\n"


def _load_synthetic(name, records):
    cmd.read_pdbstr(_pdb_text(records), name)


def _offset(selection, dx, dy=0.0, dz=0.0):
    x, y, z = _coord(selection)
    return (x + dx, y + dy, z + dz)


def test_mixed_interfaces():
    # --- protein / ligand ------------------------------------------------
    reset_two()
    _load_synthetic("lig", [
        ("HETATM", "LIG", 1, "L", "N1", "N", _offset("protA and resi 61 and name O", 2.8)),
        ("HETATM", "LIG", 1, "L", "C1", "C", _offset("protA and resi 61 and name O", 4.2)),
        ("HETATM", "LIG", 1, "L", "O1", "O", _offset("protA and resi 70 and name NZ", 3.2)),
        ("HETATM", "LIG", 1, "L", "C2", "C", _offset("protA and resi 61 and name CB", 3.6)),
    ])
    objects = {o["name"]: o for o in pymol_io.list_molecular_objects()}
    check("ligand object discovered", "lig" in objects, str(objects.keys()))
    check("ligand classified", objects["lig"]["kind"] == "ligand",
          str(objects["lig"]))
    cmd.delete("protB")  # the acceptance case is exactly two molecular objects
    result = controller.analyze(
        "protA", "lig",
        options=options(cutoff=5.0, find_salt=True, find_hydrophobic=True))
    check("ligand interface residue", len(result.iface_b) == 1,
          str((len(result.iface_a), len(result.iface_b))))
    check("ligand hbond found", len(result.hbonds) >= 1,
          str(len(result.hbonds)))
    check("ligand salt found", len(result.salt_bridges) >= 1,
          str(len(result.salt_bridges)))
    check("ligand hydrophobic found", len(result.hydrophobic_contacts) >= 1,
          str(len(result.hydrophobic_contacts)))
    text = controller.format_summary(result)
    check("summary names ligand", "配体" in text, text)

    # --- protein / nucleic acid -----------------------------------------
    reset_two()
    _load_synthetic("nuc", [
        ("ATOM", "DA", 1, "N", "N6", "N", _offset("protA and resi 61 and name O", 2.9)),
        ("ATOM", "DA", 1, "N", "C6", "C", _offset("protA and resi 61 and name O", 4.3)),
        ("ATOM", "DA", 1, "N", "OP1", "O", _offset("protA and resi 70 and name NZ", 3.8)),
        ("ATOM", "DA", 1, "N", "P", "P", _offset("protA and resi 70 and name NZ", 5.2)),
        ("ATOM", "DA", 1, "N", "C5'", "C", _offset("protA and resi 61 and name CB", 3.6)),
    ])
    cmd.delete("protB")
    result = controller.analyze(
        "protA", "nuc",
        options=options(cutoff=5.0, find_salt=True, find_hydrophobic=True))
    check("nucleic interface residue", len(result.iface_b) == 1,
          str(len(result.iface_b)))
    check("nucleic hbond found", len(result.hbonds) >= 1,
          str(len(result.hbonds)))
    check("nucleic phosphate salt found", len(result.salt_bridges) >= 1,
          str(len(result.salt_bridges)))
    check("nucleic carbon hydrophobic found",
          len(result.hydrophobic_contacts) >= 1,
          str(len(result.hydrophobic_contacts)))
    check("summary names nucleic", "核酸" in controller.format_summary(result))

    # --- protein / water -------------------------------------------------
    reset_two()
    _load_synthetic("wat", [
        ("HETATM", "HOH", 1, "W", "O", "O",
         _offset("protA and resi 61 and name N", -2.8)),
    ])
    cmd.delete("protB")
    result = controller.analyze("protA", "wat", options=options(cutoff=5.0))
    check("water interface residue", len(result.iface_b) == 1,
          str(len(result.iface_b)))
    check("water hbond found", len(result.hbonds) >= 1,
          str(len(result.hbonds)))
    check("summary names water", "水" in controller.format_summary(result))

    # --- protein / ion ---------------------------------------------------
    reset_two()
    try:
        anchor = _coord("protA and resn ASP and name OD1")
    except AssertionError:
        anchor = _coord("protA and resn GLU and name OE1")
    _load_synthetic("ion", [
        ("HETATM", "ZN", 1, "Z", "ZN", "ZN",
         (anchor[0] + 3.0, anchor[1], anchor[2])),
    ])
    cmd.delete("protB")
    result = controller.analyze(
        "protA", "ion",
        options=options(cutoff=5.0, find_salt=True))
    check("ion salt found", len(result.salt_bridges) >= 1,
          str(len(result.salt_bridges)))
    check("ion excluded from hbonds",
          all(not (i.atom_a.resclass == "ion" or i.atom_b.resclass == "ion")
              for i in result.hbonds), str(result.hbonds))
    check("summary names ion", "离子" in controller.format_summary(result))


def test_basic():
    reset_two()
    result = controller.analyze(options=options())
    check("two objects resolved", (result.obj_a, result.obj_b) ==
          ("protA", "protB"), str((result.obj_a, result.obj_b)))
    check("interface residues 24/11",
          (len(result.iface_a), len(result.iface_b)) == (24, 11),
          str((len(result.iface_a), len(result.iface_b))))
    check("H-bonds default 5A = 8", len(result.hbonds) == 8,
          str(len(result.hbonds)))
    check("no salt by default", len(result.salt_bridges) == 0)
    check("no hydrophobic by default", len(result.hydrophobic_contacts) == 0)
    check("total interactions 8", result.total_interactions == 8,
          str(result.total_interactions))
    check("interface selection A atoms 213",
          cmd.count_atoms("PTI_iface_A") == 213,
          str(cmd.count_atoms("PTI_iface_A")))
    check("interface selection B atoms 96",
          cmd.count_atoms("PTI_iface_B") == 96,
          str(cmd.count_atoms("PTI_iface_B")))
    hb_names = [name for name in cmd.get_names("objects", enabled_only=0)
                if name.startswith("PTI_hbond_")]
    check("H-bond distance objects 8", len(hb_names) == 8, str(hb_names))
    labels = []
    cmd.iterate("PTI_iface_A", "labels.append(label)", space={"labels": labels})
    check("A labels drawn", sum(1 for text in labels if text.strip()) == 24,
          str(sum(1 for text in labels if text.strip())))
    check("complex context object present",
          cmd.count_atoms("PTI_complex") == 818,
          str(cmd.count_atoms("PTI_complex")))


def test_thresholds():
    reset_two()
    for cutoff, expected_iface, expected_hb in (
            (5.0, (24, 11), 8), (3.0, (17, 11), 0), (2.5, (17, 11), 0)):
        result = controller.analyze(options=options(cutoff=cutoff))
        check("threshold %.1f interface" % cutoff,
              (len(result.iface_a), len(result.iface_b)) == expected_iface,
              str((len(result.iface_a), len(result.iface_b))))
        check("threshold %.1f H-bonds" % cutoff,
              len(result.hbonds) == expected_hb, str(len(result.hbonds)))
        check("threshold %.1f labels A" % cutoff,
              sum(1 for atom in result.atoms_a
                  if atom.residue in result.iface_a) > 0)


def test_optional_layers():
    reset_two()
    result = controller.analyze(options=options(
        cutoff=3.0, find_salt=True, find_hydrophobic=True))
    check("salt bridges at 3A = 1", len(result.salt_bridges) == 1,
          str(len(result.salt_bridges)))
    check("hydrophobic residue pairs at 3A = 10",
          len(result.hydrophobic_contacts) == 10,
          str(len(result.hydrophobic_contacts)))
    salt_names = [name for name in cmd.get_names("objects", enabled_only=0)
                  if name.startswith("PTI_salt_")]
    hydro_names = [name for name in cmd.get_names("objects", enabled_only=0)
                   if name.startswith("PTI_hydrophobic_")]
    check("salt object", len(salt_names) == 1, str(salt_names))
    check("hydrophobic object", len(hydro_names) == 10, str(hydro_names))
    check("hydrogen bonds at 3A = 0", len(result.hbonds) == 0)
    check("summary says no H-bonds",
          "氢键（<= 3.0 A）: 0 条" in controller.format_summary(result))


def test_export():
    reset_two()
    temp = tempfile.mkdtemp(prefix="pti_export_")
    try:
        result = controller.analyze(
            options=options(), export=True, outdir=temp,
            basename="demo", width=1200, height=900, dpi=120)
        png = result.export_paths.get("png", "")
        csv = result.export_paths.get("csv", "")
        pse = result.export_paths.get("pse", "")
        check("PNG exported", os.path.isfile(png), png)
        check("CSV exported", os.path.isfile(csv), csv)
        check("PSE exported", os.path.isfile(pse), pse)
        from PIL import Image
        image = Image.open(png)
        check("PNG size 1200x900", image.size == (1200, 900), str(image.size))
        check("PNG mode RGBA", image.mode == "RGBA", image.mode)
        check("PNG transparent corner", image.getpixel((0, 0))[3] == 0,
              str(image.getpixel((0, 0))))
        check("PNG opaque center", image.getpixel((600, 450))[3] > 0,
              str(image.getpixel((600, 450))))
        with open(csv, "r", encoding="utf-8-sig") as handle:
            rows = [line for line in handle if line.strip()]
        check("CSV header + interface + 8 H-bonds", len(rows) == 44,
              str(len(rows)))
    finally:
        shutil.rmtree(temp, ignore_errors=True)


def test_no_interaction():
    reset_two()
    cmd.create("farA", "protA")
    cmd.create("farB", "protB")
    cmd.translate([80, 0, 0], "farB")
    cmd.delete("protA")
    cmd.delete("protB")
    result = controller.analyze(options=options())
    check("far pair has no interface", not result.iface_a and not result.iface_b)
    check("far pair has no interactions", result.total_interactions == 0)
    text = controller.format_summary(result)
    check("no-interaction message", "未找到任何互作" in text, text)
    check("no CA warning when no interface",
          not any("没有 CA 原子靠近" in warning for warning in result.warnings),
          str(result.warnings))


def test_edge_errors():
    cmd.reinitialize()
    controller.clear()
    try:
        controller.analyze(options=options())
        raise AssertionError("zero objects should fail")
    except core.AnalysisError as exc:
        check("zero objects message", "未检测到分子对象" in str(exc), str(exc))

    cmd.load(PDB, "raw")
    cmd.create("one", "raw and chain A")
    cmd.delete("raw")
    try:
        controller.analyze(options=options())
        raise AssertionError("one object should fail")
    except core.AnalysisError as exc:
        check("one object message", "只检测到 1 个" in str(exc), str(exc))

    cmd.create("two", "one")
    cmd.create("three", "one")
    try:
        controller.analyze(options=options())
        raise AssertionError("three objects should fail")
    except core.AnalysisError as exc:
        check("three objects message", "只支持恰好两个" in str(exc), str(exc))

    try:
        core.AnalysisOptions(cutoff=4.0)
        raise AssertionError("invalid cutoff should fail")
    except core.AnalysisError as exc:
        check("invalid cutoff message", "5.0" in str(exc), str(exc))

    bad = core.AtomRecord("x", 1, "CA", "", "", "", "", "", "C", 0, 0, 0)
    try:
        core.analyze([bad], [bad], options=options())
        raise AssertionError("missing residue should fail")
    except core.AnalysisError as exc:
        check("missing residue message", "缺少残基名" in str(exc), str(exc))


def test_pi_stacks():
    # A phenyl ring in the xy plane and a parallel copy 3.8 A above it.
    ring_a = _ring_atoms("piA", "PHE", 1, "A", (0.0, 0.0, 0.0), "xy")
    ring_b = _ring_atoms("piB", "PHE", 2, "B", (0.0, 0.0, 3.8), "xy")
    result = core.analyze(
        ring_a, ring_b, obj_a="piA", obj_b="piB",
        options=options(find_pi=True, find_hbonds=False))
    check("pi parallel stack found", len(result.pi_stacks) == 1,
          str(result.pi_stacks))
    if result.pi_stacks:
        stack = result.pi_stacks[0]
        check("pi parallel geometry", stack.geometry == "parallel",
              stack.geometry)
        check("pi centroid distance 3.8", abs(stack.distance - 3.8) < 0.05,
              str(stack.distance))
        check("pi summary count", "π–π 堆积" in controller.format_summary(result),
              controller.format_summary(result))

    # Same ring rotated 90 degrees around x: edge-to-face.
    t_ring = _ring_atoms("piC", "PHE", 3, "C", (0.0, 0.0, 4.5), "xz")
    result_t = core.analyze(
        ring_a, t_ring, obj_a="piA", obj_b="piC",
        options=options(find_pi=True, find_hbonds=False))
    check("pi t-shaped found", len(result_t.pi_stacks) == 1,
          str(result_t.pi_stacks))
    if result_t.pi_stacks:
        stack = result_t.pi_stacks[0]
        check("pi t-shaped geometry", stack.geometry == "t-shaped",
              stack.geometry)
        check("pi normal angle 90", abs(stack.angle - 90.0) < 1.0,
              str(stack.angle))

    # A pyrimidine ring is also recognised.
    pyrimidine = _ring_atoms(
        "piD", "DC", 4, "D", (0.0, 0.0, 3.7), "xy",
        names=("N1", "C2", "N3", "C4", "C5", "C6"))
    result_n = core.analyze(
        ring_a, pyrimidine, obj_a="piA", obj_b="piD",
        options=options(find_pi=True, find_hbonds=False))
    check("nucleic pi stack found", len(result_n.pi_stacks) == 1,
          str(result_n.pi_stacks))

    result_off = core.analyze(
        ring_a, ring_b, obj_a="piA", obj_b="piB",
        options=options(find_pi=False, find_hbonds=False))
    check("pi disabled by default option", len(result_off.pi_stacks) == 0)


def test_pi_drawing():
    cmd.reinitialize()
    _load_synthetic("piA", [
        ("ATOM", "PHE", 1, "A", name, element, coord)
        for name, element, coord in _ring_pdb_atoms("xy")
    ])
    _load_synthetic("piB", [
        ("ATOM", "PHE", 2, "B", name, element, coord)
        for name, element, coord in _ring_pdb_atoms("xy", z=3.8)
    ])
    result = controller.analyze(
        "piA", "piB",
        options=options(find_pi=True, find_hbonds=False,
                        find_salt=False, find_hydrophobic=False))
    names = cmd.get_names("objects", enabled_only=0)
    check("pi drawing object", "PTI_PiStacks" in names, str(names))
    check("pi result has one stack", len(result.pi_stacks) == 1,
          str(result.pi_stacks))

    temp = tempfile.mkdtemp(prefix="pti_pi_")
    try:
        csv = render.export_csv(result, os.path.join(temp, "pi.csv"))
        with open(csv, "r", encoding="utf-8-sig") as handle:
            text = handle.read()
        check("pi CSV row", "pi_stack" in text, text[:500])
    finally:
        shutil.rmtree(temp, ignore_errors=True)


def _ring_pdb_atoms(plane, z=0.0):
    names = ("CG", "CD1", "CE1", "CZ", "CE2", "CD2")
    out = []
    for index, name in enumerate(names):
        angle = index * math.pi / 3.0
        if plane == "xy":
            coord = (1.4 * math.cos(angle), 1.4 * math.sin(angle), z)
        else:
            coord = (1.4 * math.cos(angle), z, 1.4 * math.sin(angle))
        out.append((name, "C", coord))
    return out


def _ring_atoms(obj, resn, resi, chain, center, plane, names=None,
                start_id=1):
    if names is None:
        names = ("CG", "CD1", "CE1", "CZ", "CE2", "CD2")
    atoms = []
    for index, name in enumerate(names):
        angle = index * 2.0 * math.pi / float(len(names))
        if plane == "xy":
            x = center[0] + 1.4 * math.cos(angle)
            y = center[1] + 1.4 * math.sin(angle)
            z = center[2]
        else:
            x = center[0] + 1.4 * math.cos(angle)
            y = center[1]
            z = center[2] + 1.4 * math.sin(angle)
        element = "N" if name.startswith("N") else "C"
        atoms.append(core.AtomRecord(
            obj, start_id + index, name, resn, resi, "", chain, "",
            element, x, y, z))
    return atoms


def test_auto_trigger():
    reset_two()
    controller.STATE.last_result = None
    controller.STATE.last_sig = None
    controller.set_auto(True)
    controller.auto_tick()
    result = controller.STATE.last_result
    check("auto_tick analyzes two objects", result is not None)
    check("auto_tick default 5A H-bonds", len(result.hbonds) == 8,
          str(len(result.hbonds)))
    controller.set_auto(False)


def test_command_surface():
    reset_two()
    from pymol_pti import pti_analyze, pti_auto, pti_clear, pti_summary
    result = pti_analyze("protA", "protB", 2.5, 1, 0, 0, 1, 0)
    check("command pti_analyze returns result", result is not None)
    check("command threshold 2.5", result.options.cutoff == 2.5)
    pti_auto(0)
    check("auto disabled", controller.is_auto() is False)
    pti_auto(1)
    check("auto enabled", controller.is_auto() is True)
    pti_summary()
    pti_clear()
    check("clear removes selections",
          "PTI_iface_A" not in cmd.get_names("selections"),
          str(cmd.get_names("selections")))


def test_plip_parser_and_mapping():
    xml = """<?xml version="1.0" encoding="UTF-8"?>
<report><bindingsite id="1"><interactions><pi_stacks>
  <pi_stack id="1">
    <resnr>84</resnr><restype>TRP</restype><reschain>A</reschain>
    <resnr_lig>2001</resnr_lig><restype_lig>E20</restype_lig>
    <reschain_lig>B</reschain_lig>
    <centdist>3.88</centdist><angle>8.0</angle><offset>1.1</offset>
    <type>P</type>
    <ligcoo><x>1.0</x><y>2.0</y><z>3.0</z></ligcoo>
    <protcoo><x>4.0</x><y>5.0</y><z>6.0</z></protcoo>
  </pi_stack>
  <pi_stack id="2">
    <resnr>84</resnr><restype>TRP</restype><reschain>A</reschain>
    <resnr_lig>2001</resnr_lig><restype_lig>E20</restype_lig>
    <reschain_lig>B</reschain_lig>
    <centdist>4.12</centdist><angle>18.0</angle><offset>1.4</offset>
    <type>P</type>
    <ligcoo><x>1.0</x><y>2.0</y><z>3.0</z></ligcoo>
    <protcoo><x>4.0</x><y>5.0</y><z>6.0</z></protcoo>
  </pi_stack>
</pi_stacks></interactions></bindingsite></report>"""
    temp = tempfile.mkdtemp(prefix="pti_plip_xml_")
    try:
        path = os.path.join(temp, "report.xml")
        with open(path, "w", encoding="utf-8") as handle:
            handle.write(xml)
        records = plip_bridge.parse_pi_stacks(path)
        check("plip parser two records", len(records) == 2, str(records))
        check("plip parser distance", abs(records[0]["distance"] - 3.88) < 1e-6,
              str(records[0]))
        check("plip parser ligand coords", records[0]["lig_point"] == (1.0, 2.0, 3.0),
              str(records[0]["lig_point"]))
        atoms_p = _ring_atoms("P", "TRP", 84, "A", (10.0, 10.0, 10.0), "xy")
        atoms_l = _ring_atoms("L", "E20", 2001, "B", (10.0, 10.0, 13.8), "xy")
        stacks = plip_bridge._as_pi_stacks(records, atoms_p, atoms_l)
        check("plip mapping two stacks", len(stacks) == 2, str(stacks))
        check("plip mapping geometry", stacks[0].geometry == "parallel (PLIP)",
              stacks[0].geometry)
        swapped = plip_bridge._as_pi_stacks(records, atoms_l, atoms_p)
        check("plip mapping swapped order", len(swapped) == 2, str(swapped))
    finally:
        shutil.rmtree(temp, ignore_errors=True)


def main():
    os.makedirs(OUT, exist_ok=True)
    test_basic()
    test_mixed_interfaces()
    test_thresholds()
    test_optional_layers()
    test_pi_stacks()
    test_pi_drawing()
    test_plip_parser_and_mapping()
    test_export()
    test_no_interaction()
    test_edge_errors()
    test_auto_trigger()
    test_command_surface()
    print("\nALL %d CHECKS PASSED" % len(PASSED))


if __name__ == "__main__" or __name__ == "pymol":
    main()
