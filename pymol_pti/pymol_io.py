# -*- coding: utf-8 -*-
"""PyMOL adapter: object discovery, atom conversion and scene drawing.

This is the only scientific module that talks to ``pymol.cmd``.  It converts
PyMOL atoms to :class:`pymol_pti.core.AtomRecord` objects, and converts an
:class:`pymol_pti.core.AnalysisResult` back into selections, labels, distance
objects, CGO spheres and a framed camera view.
"""

import re

from pymol import cgo, cmd

from . import core
from .constants import (
    AMINO_ACID_RESIDUES,
    COLOR_CHAIN_A,
    COLOR_CHAIN_B,
    COLOR_HBOND,
    COLOR_HYDROPHOBIC,
    COLOR_ION,
    COLOR_LIGAND,
    COLOR_PI,
    COLOR_SALT,
    COLOR_WATER,
    GROUP_HBONDS,
    GROUP_HYDROPHOBIC,
    GROUP_PI,
    GROUP_SALT,
    ION_RESIDUES,
    MAX_DISTANCE_OBJECTS,
    NUCLEIC_RESIDUES,
    PREFIX,
    SEL_A,
    SEL_B,
    SEL_COMPLEX,
    SEL_HYDROPHOBIC_A,
    SEL_HYDROPHOBIC_B,
    WATER_RESIDUES,
)

_SAFE_OBJECT = re.compile(r"^[A-Za-z0-9_]+$")


# ---------------------------------------------------------------------------
# Object discovery
# ---------------------------------------------------------------------------
def validate_object_name(name):
    if not name:
        raise core.AnalysisError("对象名称为空。")
    if not _SAFE_OBJECT.match(name):
        raise core.AnalysisError(
            "对象名 “%s” 含有空格或特殊字符，PyMOL 2.4 无法可靠地按名称选择。"
            "请先执行 rename %s, safe_name（只使用字母、数字、下划线）。"
            % (name, name))
    return name


def _count(selection):
    try:
        return int(cmd.count_atoms(selection))
    except Exception:
        return 0


def _resn_selection(name, residues):
    if not residues:
        return ""
    return "%s and resn %s" % (name, "+".join(residues))


def list_molecular_objects():
    """Return every molecular object, including ligand/water/ion objects.

    PyMOL distance objects, CGO objects and groups are deliberately skipped.
    Each entry carries class counts so the controller can keep the
    "exactly two molecules" rule while accepting non-polymer partners.
    """
    result = []
    try:
        names = cmd.get_names("objects", enabled_only=0)
    except Exception:
        names = cmd.get_names("objects")
    for name in names or []:
        if name.startswith(PREFIX):
            continue
        try:
            obj_type = cmd.get_type(name)
        except Exception:
            continue
        if not obj_type or not obj_type.startswith("object:molecule"):
            continue
        if not _SAFE_OBJECT.match(name):
            result.append({"name": name, "atoms": 0, "polymer": 0,
                           "protein": 0, "nucleic": 0, "ligand": 0,
                           "water": 0, "ion": 0, "kind": "other",
                           "valid": False})
            continue
        total = _count(name)
        if total <= 0:
            continue
        polymer = _count("%s and polymer" % name)
        protein = _count(_resn_selection(name, AMINO_ACID_RESIDUES))
        nucleic = _count(_resn_selection(name, NUCLEIC_RESIDUES))
        water = _count(_resn_selection(name, WATER_RESIDUES))
        ion = _count(_resn_selection(name, ION_RESIDUES))
        ligand = max(0, total - protein - nucleic - water - ion)
        counts = {
            "protein": protein, "nucleic": nucleic, "water": water,
            "ion": ion, "ligand": ligand,
        }
        present = [key for key in ("protein", "nucleic", "water", "ion",
                                   "ligand") if counts[key]]
        kind = present[0] if len(present) == 1 else (
            "mixed" if present else "other")
        result.append({
            "name": name, "atoms": total, "polymer": polymer,
            "protein": protein, "nucleic": nucleic, "ligand": ligand,
            "water": water, "ion": ion, "kind": kind, "valid": True,
        })
    result.sort(key=lambda item: item["name"].lower())
    return result


def list_polymer_objects():
    """Backward-compatible alias; now returns every molecular object."""
    return list_molecular_objects()


def read_object_atoms(name):
    """Read state 1 of one molecular object (no polymer-only filter).

    Ligands, water and monatomic ions are valid partners, so the old
    ``and polymer`` restriction is deliberately removed.
    """
    validate_object_name(name)
    try:
        obj_type = cmd.get_type(name)
    except Exception as exc:
        raise core.AnalysisError("读取对象 %s 失败：%s" % (name, exc))
    if not obj_type or not obj_type.startswith("object:molecule"):
        raise core.AnalysisError("对象 %s 不是分子对象（类型：%s）。" % (name, obj_type))
    try:
        model = cmd.get_model(name, 1)
    except Exception as exc:
        raise core.AnalysisError("读取对象 %s 的原子失败：%s" % (name, exc))
    if model is None or not model.atom:
        raise core.AnalysisError(
            "对象 %s 中没有可读取的原子。请确认导入的是分子对象。" % name)

    atoms = []
    for index, atom in enumerate(model.atom):
        symbol = getattr(atom, "elem", None) or getattr(atom, "symbol", "") or ""
        atom_id = getattr(atom, "id", 0) or 0
        atom_index = getattr(atom, "index", index)
        try:
            atom_index = int(atom_index)
        except (TypeError, ValueError):
            atom_index = index
        if not atom_id:
            atom_id = 0
        resv = getattr(atom, "resi_number", 0)
        if resv is None:
            resv = 0
        atoms.append(core.AtomRecord(
            obj=name,
            atom_id=int(atom_id),
            name=getattr(atom, "name", ""),
            resn=getattr(atom, "resn", ""),
            resi=getattr(atom, "resi", ""),
            ins_code=getattr(atom, "ins_code", "") or "",
            chain=getattr(atom, "chain", "") or "",
            segi=getattr(atom, "segi", "") or "",
            element=symbol,
            x=getattr(atom, "coord", (0, 0, 0))[0],
            y=getattr(atom, "coord", (0, 0, 0))[1],
            z=getattr(atom, "coord", (0, 0, 0))[2],
            alt=getattr(atom, "alt", "") or "",
            hetatm=getattr(atom, "hetatm", 0),
            resv=resv,
            order=atom_index,
            index=atom_index,
        ))
    return atoms, obj_type


# ---------------------------------------------------------------------------
# Drawing
# ---------------------------------------------------------------------------
def clear_analysis():
    """Remove all objects/selections created by previous PTI runs."""
    for kind in ("objects", "selections"):
        try:
            names = cmd.get_names(kind, enabled_only=0)
        except Exception:
            names = cmd.get_names(kind)
        for name in list(names or []):
            if not name.startswith(PREFIX):
                continue
            try:
                cmd.delete(name)
            except Exception:
                # A group may already have removed its members.
                pass


def apply_result(result):
    """Draw an analysis result and frame the complex.

    Returns a list of non-fatal display warnings (e.g. too many H-bonds to
    draw).  Scientific counts in ``result`` are never changed by this layer.
    """
    clear_analysis()
    warnings = []

    sel_a = _residue_selection(result.obj_a, result.atoms_a, result.iface_a)
    sel_b = _residue_selection(result.obj_b, result.atoms_b, result.iface_b)

    if sel_a:
        cmd.select(SEL_A, sel_a)
    if sel_b:
        cmd.select(SEL_B, sel_b)
    # Full objects are kept as the framing/context selection; interface
    # selections alone would crop the cartoon to a few residues.
    cmd.select(SEL_COMPLEX, "(%s) or (%s)" % (result.obj_a, result.obj_b))

    try:
        cmd.hide("everything", "all")
        _show_base(result.obj_a, result.atoms_a, COLOR_CHAIN_A)
        _show_base(result.obj_b, result.atoms_b, COLOR_CHAIN_B)
        # Two-chain colour scheme and a paper-friendly white canvas.
        cmd.bg_color("white")
        cmd.set("cartoon_side_chain_helper", 1)
        if _polymer_kind(result.atoms_b):
            cmd.set("cartoon_transparency", 0.10, result.obj_b)
        cmd.set("stick_radius", 0.16)
        cmd.set("label_size", 16)
        cmd.set("label_color", "black")
        cmd.set("label_outline_color", "black")
        cmd.set("dash_gap", 0.25)
        cmd.set("dash_length", 0.15)
        cmd.set("dash_radius", 0.080)
    except Exception as exc:
        warnings.append("基础显示设置失败：%s" % exc)

    for selection, atoms, residues in (
            (SEL_A, result.atoms_a, result.iface_a),
            (SEL_B, result.atoms_b, result.iface_b)):
        if not _selection_exists(selection):
            continue
        try:
            kind = _display_kind(atoms)
            if kind in ("water", "ion"):
                cmd.show("spheres", selection)
                cmd.set("sphere_scale", 0.35, selection)
            else:
                cmd.show("sticks", selection)
            if result.options.label_interface:
                # One label per residue: CA if available, otherwise first atom.
                label_atoms = _one_atom_per_residue(atoms, residues)
                label_sel = _atom_selection(
                    atoms[0].obj if atoms else "", label_atoms)
                if label_sel:
                    cmd.label(label_sel, '"%s%s" % (resn, resi)')
        except Exception as exc:
            warnings.append("界面残基标注失败（%s）：%s" % (selection, exc))

    hbond_names = _draw_distances(
        result.hbonds, "hbond", COLOR_HBOND, GROUP_HBONDS, warnings)
    salt_names = _draw_distances(
        result.salt_bridges, "salt", COLOR_SALT, GROUP_SALT, warnings)
    if result.hbonds and not hbond_names and result.hbonds:
        warnings.append("未能创建氢键距离对象，请检查 PyMOL 的 distance 命令。")
    if result.options.find_salt and result.salt_bridges and not salt_names:
        warnings.append("未能创建盐桥距离对象，请检查 PyMOL 的 distance 命令。")

    if result.options.find_hydrophobic:
        _draw_hydrophobic(result, warnings)
    if result.options.find_pi:
        _draw_pi_stacks(result, warnings)

    try:
        if _selection_exists(SEL_COMPLEX):
            cmd.orient(SEL_COMPLEX)
            cmd.zoom(SEL_COMPLEX, buffer=1.2)
        else:
            cmd.zoom("visible", buffer=2.0)
    except Exception as exc:
        warnings.append("视角调整失败：%s" % exc)

    return warnings


def _selection_exists(name):
    try:
        return int(cmd.count_atoms(name)) > 0
    except Exception:
        return False


def _display_kind(atoms):
    """Dominant molecule kind for display decisions."""
    return core.classify_atoms(atoms)["kind"]


def _polymer_kind(atoms):
    return _display_kind(atoms) in ("protein", "nucleic", "mixed")


def _show_base(obj, atoms, default_color):
    """Draw the partner with a style appropriate to its molecule class."""
    kind = _display_kind(atoms)
    if kind in ("protein", "nucleic", "mixed"):
        cmd.show("cartoon", obj)
        cmd.color(default_color, obj)
    elif kind == "water":
        cmd.show("spheres", obj)
        cmd.color(COLOR_WATER, obj)
        cmd.set("sphere_scale", 0.30, obj)
    elif kind == "ion":
        cmd.show("spheres", obj)
        cmd.color(COLOR_ION, obj)
        cmd.set("sphere_scale", 0.45, obj)
    elif kind == "ligand":
        cmd.show("sticks", obj)
        cmd.color(COLOR_LIGAND, obj)
    else:
        cmd.show("sticks", obj)
        cmd.color(default_color, obj)


def _residue_selection(obj, atoms, residues):
    if not residues:
        return ""
    residue_set = set(residues)
    return _atom_selection(
        obj, [atom for atom in atoms if atom.residue in residue_set])


def _one_atom_per_residue(atoms, residues):
    """Pick CA (preferred) or the first atom of each interface residue."""
    wanted = set(residues)
    chosen = {}
    for atom in atoms:
        if atom.residue not in wanted:
            continue
        old = chosen.get(atom.residue)
        if old is None or (atom.name == "CA" and old.name != "CA"):
            chosen[atom.residue] = atom
    return list(chosen.values())


def _atom_selection(obj, atoms):
    """Build a compact ``obj and id ...`` selection from AtomRecord objects."""
    if not atoms:
        return ""
    has_ids = all(atom.atom_id > 0 for atom in atoms)
    if has_ids:
        values = sorted(set(atom.atom_id for atom in atoms))
        keyword = "id"
    else:
        values = sorted(set(atom.index for atom in atoms))
        keyword = "index"
    ranges = []
    start = prev = values[0]
    for value in values[1:]:
        if value == prev + 1:
            prev = value
            continue
        ranges.append((start, prev))
        start = prev = value
    ranges.append((start, prev))
    tokens = [str(a) if a == b else "%d-%d" % (a, b) for a, b in ranges]
    return "%s and %s %s" % (obj, keyword, "+".join(tokens))


def _atom_sel(atom):
    if atom.atom_id > 0:
        return "%s and id %d" % (atom.obj, atom.atom_id)
    return "%s and index %d" % (atom.obj, atom.index)


def _draw_distances(interactions, tag, color, group, warnings):
    names = []
    if not interactions:
        return names
    selected = interactions
    if len(selected) > MAX_DISTANCE_OBJECTS:
        selected = selected[:MAX_DISTANCE_OBJECTS]
        warnings.append(
            "%s 共 %d 条，只绘制前 %d 条距离对象；CSV 中保留全部结果。"
            % (tag, len(interactions), MAX_DISTANCE_OBJECTS))
    for index, interaction in enumerate(selected, 1):
        name = "%s%s_%04d" % (PREFIX, tag, index)
        try:
            cmd.distance(name, _atom_sel(interaction.a),
                         _atom_sel(interaction.b))
        except Exception as exc:
            warnings.append("%s 距离对象创建失败：%s" % (tag, exc))
            continue
        for setting, value in (
                ("dash_color", color),
                ("dash_gap", 0.30),
                ("dash_length", 0.18),
                ("dash_radius", 0.055),
                ("dash_round_ends", 1),
        ):
            try:
                cmd.set(setting, value, name)
            except Exception:
                pass
        try:
            cmd.hide("labels", name)
        except Exception:
            pass
        names.append(name)
    if names:
        try:
            cmd.group(group, " ".join(names))
        except Exception as exc:
            warnings.append("%s 分组失败：%s" % (group, exc))
    return names


def _draw_hydrophobic(result, warnings):
    """Show hydrophobic side chains and one orange line per residue pair."""
    contacts = result.hydrophobic_contacts
    names = []
    if contacts:
        selected = contacts
        if len(selected) > MAX_DISTANCE_OBJECTS:
            selected = selected[:MAX_DISTANCE_OBJECTS]
            warnings.append(
                "疏水接触共 %d 对，只绘制前 %d 条线；CSV 中保留全部结果。"
                % (len(contacts), MAX_DISTANCE_OBJECTS))
        for index, contact in enumerate(selected, 1):
            if contact.atom_a is None or contact.atom_b is None:
                continue
            name = "%shydrophobic_%04d" % (PREFIX, index)
            try:
                cmd.distance(name, _atom_sel(contact.atom_a),
                             _atom_sel(contact.atom_b))
                for setting, value in (
                        ("dash_color", COLOR_HYDROPHOBIC),
                        ("dash_gap", 0.30),
                        ("dash_length", 0.18),
                        ("dash_radius", 0.060),
                        ("dash_round_ends", 1),
                ):
                    cmd.set(setting, value, name)
                cmd.hide("labels", name)
                names.append(name)
            except Exception as exc:
                warnings.append("疏水接触线创建失败：%s" % exc)

    for selection_name, atoms, atom_keys in (
            (SEL_HYDROPHOBIC_A, result.atoms_a, result.hydrophobic_atoms_a),
            (SEL_HYDROPHOBIC_B, result.atoms_b, result.hydrophobic_atoms_b)):
        involved = [atom for atom in atoms if atom.key in atom_keys]
        selection = _atom_selection(atoms[0].obj if atoms else "", involved)
        if not selection:
            continue
        try:
            cmd.select(selection_name, selection)
            cmd.show("sticks", selection_name)
            cmd.color(COLOR_HYDROPHOBIC, selection_name)
        except Exception as exc:
            warnings.append("疏水残基显示失败：%s" % exc)

    try:
        members = list(names)
        if _selection_exists(SEL_HYDROPHOBIC_A):
            members.append(SEL_HYDROPHOBIC_A)
        if _selection_exists(SEL_HYDROPHOBIC_B):
            members.append(SEL_HYDROPHOBIC_B)
        if members:
            cmd.group(GROUP_HYDROPHOBIC, " ".join(members))
    except Exception as exc:
        warnings.append("疏水界面分组失败：%s" % exc)


def _draw_pi_stacks(result, warnings):
    """Draw dashed purple centroid–centroid lines for π–π stacks.

    A CGO object is used instead of ``cmd.distance`` because ring centroids are
    not atoms.  CGO objects are temporary and use the common ``PTI_`` prefix,
    so ``clear_analysis`` removes them with everything else.
    """
    stacks = result.pi_stacks
    if not stacks:
        return
    selected = stacks
    if len(selected) > MAX_DISTANCE_OBJECTS:
        selected = selected[:MAX_DISTANCE_OBJECTS]
        warnings.append(
            "π–π 堆积共 %d 条，只绘制前 %d 条质心连线；CSV 中保留全部结果。"
            % (len(stacks), MAX_DISTANCE_OBJECTS))

    rgb = _color_rgb(COLOR_PI)
    cgo_lines = []
    for stack in selected:
        cgo_lines.extend(_dashed_cylinder(
            stack.ring_a.centroid, stack.ring_b.centroid, rgb,
            segments=9, radius=0.045, fill=0.55))
        # Small endpoint markers make it obvious that the line joins ring
        # centroids rather than a particular pair of atoms.
        for point in (stack.ring_a.centroid, stack.ring_b.centroid):
            cgo_lines.extend([
                cgo.SPHERE,
                point[0], point[1], point[2], 0.13,
                rgb[0], rgb[1], rgb[2],
            ])

    try:
        cmd.load_cgo(cgo_lines, GROUP_PI)
    except Exception as exc:
        warnings.append("π–π 质心连线创建失败：%s" % exc)
        return
    try:
        cmd.hide("labels", GROUP_PI)
    except Exception:
        pass


def _dashed_cylinder(point_a, point_b, rgb, segments=8, radius=0.05,
                     fill=0.55):
    """Return CGO cylinders that approximate a dashed line in 3D."""
    result = []
    ax, ay, az = point_a
    bx, by, bz = point_b
    steps = max(1, int(segments))
    for index in range(steps):
        t0 = index / float(steps)
        t1 = (index + fill) / float(steps)
        x0 = ax + (bx - ax) * t0
        y0 = ay + (by - ay) * t0
        z0 = az + (bz - az) * t0
        x1 = ax + (bx - ax) * t1
        y1 = ay + (by - ay) * t1
        z1 = az + (bz - az) * t1
        result.extend([
            cgo.CYLINDER,
            x0, y0, z0, x1, y1, z1, radius,
            rgb[0], rgb[1], rgb[2],
            rgb[0], rgb[1], rgb[2],
        ])
    return result


def _color_rgb(name):
    """Resolve a PyMOL colour name to an RGB tuple used by CGO."""
    try:
        value = cmd.get_color_tuple(name)
        if value and len(value) == 3:
            return tuple(float(v) for v in value)
    except Exception:
        pass
    return (0.55, 0.25, 0.75)
