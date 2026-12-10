# -*- coding: utf-8 -*-
"""Export helpers: transparent ray-traced PNG, CSV and PyMOL session.

The PNG path is deliberately forced through ``ray=1`` and
``ray_opaque_background=0`` so every exported figure is an RGBA image with a
transparent background, independent of the current viewport background.
"""

import csv
import os
import re

from pymol import cmd

from .constants import (
    DEFAULT_DPI,
    DEFAULT_HEIGHT,
    DEFAULT_WIDTH,
    RAY_DPI_RANGE,
    RAY_HEIGHT_RANGE,
    RAY_WIDTH_RANGE,
    SEL_COMPLEX,
)


def ensure_dir(path):
    path = os.path.abspath(os.path.expanduser(path))
    if not os.path.isdir(path):
        os.makedirs(path)
    return path


def safe_basename(name, fallback="PTI_result"):
    name = (name or "").strip()
    name = re.sub(r'[<>:"/\\|?*\x00-\x1f]', "_", name)
    name = name.strip(" .")
    return name or fallback


def default_basename(result):
    return safe_basename("PTI_%s_%s" % (result.obj_a, result.obj_b))


def export_png(path, width=DEFAULT_WIDTH, height=DEFAULT_HEIGHT,
               dpi=DEFAULT_DPI, transparent=True, focus=None):
    """Render the current scene to a PNG and verify that a file was written."""
    width = _clamp_int(width, RAY_WIDTH_RANGE, DEFAULT_WIDTH)
    height = _clamp_int(height, RAY_HEIGHT_RANGE, DEFAULT_HEIGHT)
    dpi = _clamp_int(dpi, RAY_DPI_RANGE, DEFAULT_DPI)
    path = os.path.abspath(os.path.expanduser(path))
    ensure_dir(os.path.dirname(path))

    # White RGB under fully transparent alpha avoids dark fringes when the PNG
    # is placed on a dark slide; alpha itself stays 0 outside the molecule.
    cmd.set("bg_rgb", "white")
    cmd.set("opaque_background", 0 if transparent else 1)
    cmd.set("ray_opaque_background", 0 if transparent else 1)
    cmd.set("antialias", 2)
    cmd.set("ray_shadows", 0)
    cmd.set("ray_trace_mode", 0)
    cmd.set("depth_cue", 0)
    try:
        cmd.viewport(width, height)
        target = focus or SEL_COMPLEX
        try:
            has_target = int(cmd.count_atoms(target)) > 0
        except Exception:
            has_target = False
        cmd.zoom(target if has_target else "visible", buffer=1.2)
    except Exception:
        pass

    cmd.png(path, width=width, height=height, dpi=dpi, ray=1, quiet=1)
    if not os.path.isfile(path):
        raise RuntimeError("PyMOL 未生成 PNG 文件：%s" % path)
    size = os.path.getsize(path)
    if size < 100:
        raise RuntimeError("PNG 文件异常（%d 字节）：%s" % (size, path))
    return path


def export_csv(result, path):
    """Write every computed interaction to one UTF-8 (BOM) CSV file."""
    path = os.path.abspath(os.path.expanduser(path))
    ensure_dir(os.path.dirname(path))
    header = [
        "record_type", "obj_a", "chain_a", "resn_a", "resi_a", "atom_a",
        "obj_b", "chain_b", "resn_b", "resi_b", "atom_b",
        "distance_A", "angle_deg", "geometry", "strength",
        "contact_count", "midpoint_x", "midpoint_y", "midpoint_z",
    ]
    rows = []
    for residue in result.iface_a:
        rows.append(["interface", result.obj_a, residue.chain, residue.resn,
                     residue.resi, "", result.obj_b, "", "", "", "",
                     "", "", "", "", "", "", "", ""])
    for residue in result.iface_b:
        rows.append(["interface", result.obj_b, residue.chain, residue.resn,
                     residue.resi, "", result.obj_a, "", "", "", "",
                     "", "", "", "", "", "", "", ""])
    for interaction in result.hbonds + result.salt_bridges:
        rows.append([
            interaction.kind,
            interaction.a.obj, interaction.a.chain, interaction.a.resn,
            interaction.a.resi, interaction.a.name,
            interaction.b.obj, interaction.b.chain, interaction.b.resn,
            interaction.b.resi, interaction.b.name,
            "%.3f" % interaction.distance,
            "" if interaction.angle is None else "%.1f" % interaction.angle,
            interaction.geometry, interaction.strength,
            "", "", "", "",
        ])
    for contact in result.hydrophobic_contacts:
        rows.append([
            "hydrophobic",
            result.obj_a, contact.res_a.chain, contact.res_a.resn,
            contact.res_a.resi, "",
            result.obj_b, contact.res_b.chain, contact.res_b.resn,
            contact.res_b.resi, "",
            "%.3f" % contact.min_distance, "", "sidechain-C", "",
            contact.count,
            "%.3f" % contact.midpoint[0],
            "%.3f" % contact.midpoint[1],
            "%.3f" % contact.midpoint[2],
        ])
    for stack in result.pi_stacks:
        rows.append([
            "pi_stack",
            result.obj_a, stack.res_a.chain, stack.res_a.resn,
            stack.res_a.resi, "ring:" + stack.ring_a.label,
            result.obj_b, stack.res_b.chain, stack.res_b.resn,
            stack.res_b.resi, "ring:" + stack.ring_b.label,
            "%.3f" % stack.distance,
            "%.1f" % stack.angle,
            stack.geometry, stack.strength,
            "",
            "%.3f" % stack.midpoint[0],
            "%.3f" % stack.midpoint[1],
            "%.3f" % stack.midpoint[2],
        ])
    with open(path, "w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.writer(handle)
        writer.writerow(header)
        writer.writerows(rows)
    return path


def export_session(path):
    path = os.path.abspath(os.path.expanduser(path))
    ensure_dir(os.path.dirname(path))
    cmd.save(path)
    if not os.path.isfile(path):
        raise RuntimeError("PyMOL 未生成会话文件：%s" % path)
    return path


def export_bundle(result, outdir, basename=None, width=DEFAULT_WIDTH,
                  height=DEFAULT_HEIGHT, dpi=DEFAULT_DPI,
                  save_session=True):
    """Export PNG + CSV (+ PSE) for one result.

    Returns a dict ``{"png": ..., "csv": ..., "pse": ...}``.  PNG failure is
    fatal (the figure is the primary deliverable); CSV/PSE failures are placed
    in ``paths["warnings"]`` so a figure is still produced.
    """
    outdir = ensure_dir(outdir)
    base = safe_basename(basename or default_basename(result))
    paths = {"warnings": []}
    paths["png"] = export_png(
        os.path.join(outdir, base + ".png"),
        width=width, height=height, dpi=dpi, transparent=True)
    try:
        paths["csv"] = export_csv(result, os.path.join(outdir, base + ".csv"))
    except Exception as exc:
        paths["warnings"].append("CSV 导出失败：%s" % exc)
    if save_session:
        try:
            paths["pse"] = export_session(os.path.join(outdir, base + ".pse"))
        except Exception as exc:
            paths["warnings"].append("PSE 会话导出失败：%s" % exc)
    return paths


def export_current_view(outdir, basename="PTI_view", width=DEFAULT_WIDTH,
                        height=DEFAULT_HEIGHT, dpi=DEFAULT_DPI):
    """Export whatever is currently visible (useful after manual styling)."""
    outdir = ensure_dir(outdir)
    base = safe_basename(basename, "PTI_view")
    path = export_png(os.path.join(outdir, base + ".png"),
                      width=width, height=height, dpi=dpi, transparent=True)
    return {"png": path}


def _clamp_int(value, bounds, default):
    try:
        value = int(value)
    except (TypeError, ValueError):
        return default
    return max(bounds[0], min(bounds[1], value))
