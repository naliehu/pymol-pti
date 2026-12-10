# Plugin Name: Protein Interface Analysis (PTI)
# Version: 1.2.0
# Date: 2026-12-10
# Author: PTI plugin
# Description: Automatic protein-protein / protein-ligand / protein-nucleic-acid / protein-water-ion interfaces, hydrogen bonds, salt bridges, hydrophobic contacts and transparent PNG export for PyMOL >= 2.4.0.
# PyMOL Version: 2.4.0
# -*- coding: utf-8 -*-
"""Protein Interface Analysis (PTI) — PyMOL plugin entry point.

The package is designed for the PyMOL plugin manager (ZIP containing this
single package directory).  It registers a Qt menu item, a dialog panel, five
PyMOL commands and a QTimer that detects a newly loaded two-object complex.
"""

from __future__ import print_function

import traceback

from pymol import cmd

from . import controller, core, pymol_io, render
from .constants import (
    DEFAULT_DPI,
    DEFAULT_HEIGHT,
    DEFAULT_WIDTH,
    PLUGIN_MENU,
    PLUGIN_NAME,
    PLUGIN_VERSION,
)

__version__ = PLUGIN_VERSION

_PANEL = None


# ---------------------------------------------------------------------------
# GUI
# ---------------------------------------------------------------------------
def show_panel():
    """Open (or re-show) the singleton analysis panel."""
    global _PANEL
    try:
        if _PANEL is not None:
            try:
                _PANEL.show()
                _PANEL.raise_()
                _PANEL.activateWindow()
                return _PANEL
            except RuntimeError:
                _PANEL = None

        parent = None
        try:
            import pymol.gui
            parent = pymol.gui.get_qtwindow()
        except Exception:
            parent = None
        from .gui import PTIPanel
        _PANEL = PTIPanel(parent)
        _PANEL.show()
        _PANEL.raise_()
        _PANEL.activateWindow()
        return _PANEL
    except Exception:
        print("PTI: 无法打开 GUI 面板：\n" + traceback.format_exc())
        return None


def __init_plugin__(app=None):
    """Called by PyMOL's plugin engine after the Qt GUI is initialised."""
    registered = False
    try:
        from pymol import plugins
        plugins.addmenuitemqt(PLUGIN_MENU, show_panel, menuName="PluginQt")
        registered = True
    except Exception as exc:
        print("PTI: addmenuitemqt 注册失败：%s" % exc)
        # Fallback for older/legacy menu objects.
        try:
            if app is not None and hasattr(app, "menuBar"):
                app.menuBar.addmenuitem(
                    "PluginQt", "command", label=PLUGIN_MENU,
                    command=show_panel)
                registered = True
        except Exception as exc2:
            print("PTI: 传统菜单注册也失败：%s" % exc2)

    controller.start_auto_timer()
    print("PTI: %s v%s 已加载（菜单：PluginQt > %s）。"
          % (PLUGIN_NAME, PLUGIN_VERSION, PLUGIN_MENU))
    if not registered:
        print("PTI: 菜单不可用时可执行 pti_panel 命令打开面板。")
    return True


# ---------------------------------------------------------------------------
# PyMOL commands
# ---------------------------------------------------------------------------
def _as_bool(value):
    if isinstance(value, str):
        return value.strip().lower() not in ("", "0", "false", "no", "off")
    return bool(value)


def _as_float(value, default):
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def _as_int(value, default):
    try:
        return int(value)
    except (TypeError, ValueError):
        return default


def pti_panel():
    """Open the PTI GUI panel."""
    show_panel()


def pti_analyze(objA="", objB="", cutoff=5.0, hbonds=1, salt=0,
                hydrophobic=0, label=1, export=0, outdir="",
                width=DEFAULT_WIDTH, height=DEFAULT_HEIGHT, dpi=DEFAULT_DPI,
                pi=1, plip=0, plip_pdb=""):
    """Analyse exactly two loaded molecular objects.

    The two objects may be any combination of protein, nucleic acid, ligand,
    water or ion.  ``pi`` defaults to 1 (display π–π stacks); pass 0 to
    disable.  Examples
    --------
    pti_analyze
    pti_analyze 1YCR_A, 1YCR_B, 3.0, 1, 1, 1
    pti_analyze receptor, ligand, 2.5, 1, 1, 1, 1, 1, C:/figures
    """
    try:
        options = core.AnalysisOptions(
            cutoff=_as_float(cutoff, 5.0),
            find_hbonds=_as_bool(hbonds),
            find_salt=_as_bool(salt),
            find_hydrophobic=_as_bool(hydrophobic),
            find_pi=_as_bool(pi),
            label_interface=_as_bool(label),
            use_plip=_as_bool(plip),
            plip_pdb=(plip_pdb.strip() if isinstance(plip_pdb, str) else None)
            or None,
        )
        outdir = outdir.strip() if isinstance(outdir, str) else outdir
        result = controller.analyze(
            objA or None, objB or None,
            options=options,
            export=_as_bool(export),
            outdir=outdir or None,
            width=_as_int(width, DEFAULT_WIDTH),
            height=_as_int(height, DEFAULT_HEIGHT),
            dpi=_as_int(dpi, DEFAULT_DPI),
        )
        return result
    except core.AnalysisError as exc:
        print("PTI 错误: %s" % exc)
        return None
    except Exception:
        print("PTI 内部错误:\n" + traceback.format_exc())
        return None


def pti_auto(enable=1):
    """Enable/disable automatic analysis: pti_auto 1 or pti_auto 0."""
    controller.set_auto(_as_bool(enable))


def pti_clear():
    """Remove all PTI selections, labels, distances and groups."""
    controller.clear()


def pti_summary():
    """Print the summary of the most recent analysis."""
    result = controller.STATE.last_result
    if result is None:
        print("PTI: 尚无分析结果，请先执行 pti_analyze。")
        return
    print(controller.format_summary(result))


def pti_export(path="", width=DEFAULT_WIDTH, height=DEFAULT_HEIGHT,
               dpi=DEFAULT_DPI):
    """Export the current analysis to PNG (and CSV/PSE when available).

    ``path`` may be an output directory, a ``.png`` filename, or empty (uses
    ``~/PTI_output``).  If no analysis exists, one is run automatically first.
    """
    try:
        width = _as_int(width, DEFAULT_WIDTH)
        height = _as_int(height, DEFAULT_HEIGHT)
        dpi = _as_int(dpi, DEFAULT_DPI)
        path = path.strip() if isinstance(path, str) else path
        if path.lower().endswith(".png"):
            png = render.export_png(path, width=width, height=height, dpi=dpi,
                                    transparent=True)
            print("PTI: 已导出 PNG: %s" % png)
            return {"png": png}

        outdir = path or controller.default_output_dir()
        result = controller.STATE.last_result
        scene_ok = False
        if result is not None:
            try:
                scene_ok = int(cmd.count_atoms("PTI_complex")) > 0
            except Exception:
                scene_ok = False
        if result is None or not scene_ok:
            result = controller.analyze(
                export=True, outdir=outdir,
                width=width, height=height, dpi=dpi)
            return result.export_paths

        bundle = render.export_bundle(
            result, outdir, width=width, height=height, dpi=dpi,
            save_session=True)
        for warning in bundle.get("warnings", []):
            print("PTI 警告: %s" % warning)
        for key in ("png", "csv", "pse"):
            if bundle.get(key):
                print("PTI: 已导出 %s: %s" % (key.upper(), bundle[key]))
        return bundle
    except core.AnalysisError as exc:
        print("PTI 错误: %s" % exc)
        return None
    except Exception:
        print("PTI 内部错误:\n" + traceback.format_exc())
        return None


# Command names are deliberately short and prefixed to avoid collisions.
cmd.extend("pti_panel", pti_panel)
cmd.extend("pti_analyze", pti_analyze)
cmd.extend("pti_auto", pti_auto)
cmd.extend("pti_clear", pti_clear)
cmd.extend("pti_summary", pti_summary)
cmd.extend("pti_export", pti_export)
