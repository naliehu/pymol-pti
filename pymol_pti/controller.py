# -*- coding: utf-8 -*-
"""Orchestration layer shared by the GUI, PyMOL commands and tests.

Responsibilities
----------------
* resolve exactly two molecular objects (protein, nucleic acid, ligand,
  water or ion), as required by the spec;
* read atoms, call the pure analysis, draw the result;
* optionally export the transparent PNG/CSV/PSE bundle;
* poll PyMOL for "two objects loaded" and trigger the analysis automatically.
"""

import os
import shutil
import tempfile
import traceback

from pymol import cmd

from . import core, plip_bridge, pymol_io, render
from .constants import (
    DEFAULT_CUTOFF,
    DEFAULT_DPI,
    DEFAULT_HEIGHT,
    DEFAULT_WIDTH,
    PLUGIN_VERSION,
)


class _State(object):
    def __init__(self):
        self.auto = True
        self.busy = False
        self.last_sig = None
        self.last_result = None
        self.timer = None
        self.options_provider = None
        self.result_listener = None
        self.message_listener = None


STATE = _State()


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------
def default_options():
    return core.AnalysisOptions(
        cutoff=DEFAULT_CUTOFF,
        find_hbonds=True,
        find_salt=False,
        find_hydrophobic=False,
        find_pi=True,
        label_interface=True,
    )


def set_auto(enabled):
    STATE.auto = bool(enabled)
    if STATE.auto:
        # Force the next tick to evaluate the currently loaded pair once.
        STATE.last_sig = None
    print("PTI: 自动分析已%s。" % ("开启" if STATE.auto else "关闭"))


def is_auto():
    return bool(STATE.auto)


def set_options_provider(provider):
    """GUI callback returning AnalysisOptions for automatic runs."""
    STATE.options_provider = provider


def set_result_listener(listener):
    STATE.result_listener = listener


def set_message_listener(listener):
    STATE.message_listener = listener


def start_auto_timer(interval_ms=800):
    """Start the QTimer that watches for a two-object complex.

    Called from ``__init_plugin__`` after the Qt GUI exists.  Returns True when
    the timer is running; headless PyMOL simply returns False.
    """
    try:
        from pymol.Qt import QtCore
        from pymol.Qt import QtWidgets
    except Exception as exc:
        print("PTI: 自动分析定时器不可用（无 Qt）：%s" % exc)
        return False
    app = QtWidgets.QApplication.instance()
    if app is None:
        print("PTI: 自动分析定时器等待 GUI（当前无 QApplication）。")
        return False
    if STATE.timer is not None:
        try:
            STATE.timer.stop()
        except Exception:
            pass
    timer = QtCore.QTimer()
    timer.setInterval(int(interval_ms))
    timer.timeout.connect(auto_tick)
    timer.start()
    STATE.timer = timer
    print("PTI: 自动分析定时器已启动（每 %d ms 检查一次）。" % interval_ms)
    return True


def stop_auto_timer():
    if STATE.timer is not None:
        try:
            STATE.timer.stop()
        except Exception:
            pass
        STATE.timer = None


def list_objects():
    return pymol_io.list_molecular_objects()


def current_signature():
    objects = [obj for obj in list_objects() if obj.get("valid")]
    return tuple(sorted((obj["name"], obj.get("kind", "other"),
                         obj["atoms"])
                        for obj in objects))


def resolve_pair(obj_a=None, obj_b=None):
    """Return the ordered pair of object names or raise a clear error."""
    objects = list_objects()
    invalid = [obj for obj in objects if not obj.get("valid")]
    valid = [obj for obj in objects if obj.get("valid")]
    names = [obj["name"] for obj in valid]

    if invalid:
        # PyMOL 2.4 cannot reliably address object names containing spaces via
        # the selection language, so ask the user to rename before analysis.
        raise core.AnalysisError(
            "检测到对象名 “%s” 含空格或特殊字符，PyMOL 2.4 无法按名称可靠选择。"
            "请先执行 rename “%s”, safe_name（只使用字母、数字、下划线）。"
            % (invalid[0]["name"], invalid[0]["name"]))

    if len(valid) == 0:
        raise core.AnalysisError(
            "未检测到分子对象。请先导入两个分子"
            "（蛋白、核酸、配体、水或离子；File > Open 或 fetch）。")
    if len(valid) == 1:
        raise core.AnalysisError(
            "只检测到 1 个分子对象（%s）。界面分析需要恰好两个对象。"
            % names[0])
    if len(valid) > 2:
        raise core.AnalysisError(
            "检测到 %d 个分子对象（%s）。界面分析只支持恰好两个对象，"
            "已停止分析。请删除多余对象（delete %s）后重试。"
            % (len(valid), ", ".join(names), names[2]))

    pair = names
    if obj_a or obj_b:
        if not (obj_a and obj_b):
            raise core.AnalysisError("请同时指定对象 A 和对象 B，或都不指定。")
        pymol_io.validate_object_name(obj_a)
        pymol_io.validate_object_name(obj_b)
        if obj_a == obj_b:
            raise core.AnalysisError("对象 A 与对象 B 不能是同一个对象。")
        if obj_a not in pair or obj_b not in pair:
            raise core.AnalysisError(
                "指定的对象（%s / %s）不是当前的两个分子对象（%s）。"
                % (obj_a, obj_b, " / ".join(pair)))
        pair = [obj_a, obj_b]
    return pair


def analyze(obj_a=None, obj_b=None, options=None, export=False, outdir=None,
            basename=None, width=DEFAULT_WIDTH, height=DEFAULT_HEIGHT,
            dpi=DEFAULT_DPI, save_session=True):
    """Run analysis + drawing (+ optional export) for the loaded complex.

    Raises :class:`core.AnalysisError` for user-actionable problems and lets
    unexpected exceptions propagate so the GUI can show a traceback.
    """
    if STATE.busy:
        raise core.AnalysisError("已有一次分析正在进行，请稍候。")
    STATE.busy = True
    try:
        options = options or default_options()
        pair = resolve_pair(obj_a, obj_b)
        atoms_a, _ = pymol_io.read_object_atoms(pair[0])
        atoms_b, _ = pymol_io.read_object_atoms(pair[1])
        result = core.analyze(
            atoms_a, atoms_b, options=options,
            obj_a=pair[0], obj_b=pair[1])

        if getattr(options, "use_plip", False) and options.find_pi:
            _supplement_with_plip(result, options, pair)

        display_warnings = pymol_io.apply_result(result)
        for warning in display_warnings:
            if warning not in result.warnings:
                result.warnings.append(warning)

        STATE.last_result = result
        STATE.last_sig = current_signature()

        if export:
            outdir = outdir or default_output_dir()
            bundle = render.export_bundle(
                result, outdir, basename=basename,
                width=width, height=height, dpi=dpi,
                save_session=save_session)
            export_warnings = bundle.pop("warnings", [])
            result.export_paths = dict(bundle)
            for warning in export_warnings:
                if warning not in result.warnings:
                    result.warnings.append(warning)

        _log(format_summary(result))
        if export:
            for key in ("png", "csv", "pse"):
                if result.export_paths.get(key):
                    _log("已导出 %s: %s"
                         % (key.upper(), result.export_paths[key]))

        if STATE.result_listener is not None:
            try:
                STATE.result_listener(result)
            except Exception:
                _log("结果回调失败：\n" + traceback.format_exc())
        return result
    finally:
        STATE.busy = False


def _supplement_with_plip(result, options, pair):
    """Run the optional external PLIP bridge before drawing the result."""
    configured = getattr(options, "plip_pdb", None)
    work_dir = None
    pdb_path = configured
    if not pdb_path:
        work_dir = tempfile.mkdtemp(prefix="pti_plip_input_")
        pdb_path = os.path.join(work_dir, "complex.pdb")
        old_setting = None
        try:
            old_setting = cmd.get("pdb_conect_all")
            cmd.set("pdb_conect_all", 1)
            cmd.save(pdb_path, "(%s) or (%s)" % (pair[0], pair[1]))
        except Exception as exc:
            result.warnings.append(
                "PLIP 临时导出复合物失败，已跳过 PLIP：%s" % exc)
            shutil.rmtree(work_dir, ignore_errors=True)
            return
        finally:
            if old_setting is not None:
                try:
                    cmd.set("pdb_conect_all", old_setting)
                except Exception:
                    pass
    try:
        plip_stacks = plip_bridge.supplement(result, pdb_path)
        if result.stats.get("plip_stacks"):
            # The native ligand-ring warning is misleading when PLIP supplied
            # the ligand π–π stacks successfully.
            result.warnings = [
                warning for warning in result.warnings
                if "未识别到可用芳香环" not in warning]
        if work_dir and not plip_stacks:
            result.warnings.append(
                "PLIP 使用的是临时导出 PDB；PyMOL 导出可能丢失配体 CONECT/"
                "芳香性。若需可靠的 PLIP π–π，请在 GUI 中指定原始复合物 PDB。")
    finally:
        if work_dir:
            shutil.rmtree(work_dir, ignore_errors=True)


def clear():
    pymol_io.clear_analysis()
    STATE.last_result = None
    STATE.last_sig = current_signature()
    _log("已清除 PTI 分析对象、选择、标签与距离线。")
    _message("已清除 PTI 分析结果。")


def auto_tick():
    """QTimer callback: detect a newly loaded two-object complex."""
    if not STATE.auto or STATE.busy:
        return
    try:
        objects = list_objects()
    except Exception:
        return
    valid = [obj for obj in objects if obj.get("valid")]
    signature = tuple(sorted((obj["name"], obj.get("kind", "other"),
                              obj["atoms"]) for obj in valid))

    if len(valid) == 2:
        if signature == STATE.last_sig:
            return
        STATE.last_sig = signature
        options = default_options()
        if STATE.options_provider is not None:
            try:
                options = STATE.options_provider() or options
            except Exception:
                options = default_options()
        # PLIP can take seconds and is not suitable for an 800 ms poll.  The
        # GUI label says it is a manual-analysis option; keep auto native-only.
        if getattr(options, "use_plip", False):
            options.use_plip = False
        try:
            analyze(options=options)
        except core.AnalysisError as exc:
            _message("自动分析未执行：%s" % exc, level="warning")
        except Exception:
            _message("自动分析失败（内部错误）：\n%s" % traceback.format_exc(),
                     level="error")
    elif len(valid) > 2:
        if signature != STATE.last_sig:
            STATE.last_sig = signature
            names = ", ".join(obj["name"] for obj in valid)
            _message(
                "检测到 %d 个分子对象（%s）。界面分析仅支持恰好两个，"
                "已停止自动分析。请删除多余对象后重试。"
                % (len(valid), names), level="warning")
    else:
        # Keep the signature current so re-loading the second molecule triggers.
        STATE.last_sig = signature


def export_current(outdir=None, basename="PTI_view", width=DEFAULT_WIDTH,
                   height=DEFAULT_HEIGHT, dpi=DEFAULT_DPI):
    outdir = outdir or default_output_dir()
    paths = render.export_current_view(
        outdir, basename=basename, width=width, height=height, dpi=dpi)
    _log("已导出当前视图: %s" % paths["png"])
    return paths


def default_output_dir():
    return os.path.join(os.path.expanduser("~"), "PTI_output")


def format_summary(result):
    """Human-readable Chinese summary used by GUI, console and tests."""
    lines = []
    lines.append("PTI v%s 分析结果" % PLUGIN_VERSION)
    kind_a = core.classify_atoms(result.atoms_a)
    kind_b = core.classify_atoms(result.atoms_b)
    lines.append(
        "对象: A = %s [%s] | B = %s [%s]"
        % (result.obj_a, core.kind_label(kind_a["kind"]),
           result.obj_b, core.kind_label(kind_b["kind"])))
    lines.append("配对: %s–%s" % (
        core.kind_label(kind_a["kind"]), core.kind_label(kind_b["kind"])))
    lines.append(
        "界面残基: A %d 个 / B %d 个（接触原子对 %d，阈值 %.2f A）"
        % (len(result.iface_a), len(result.iface_b),
           result.stats["atom_pairs_within"], result.options.interface_cutoff))
    lines.append(
        "界面原子: A %d 个 / B %d 个"
        % (result.stats["iface_atoms_a"], result.stats["iface_atoms_b"]))

    if result.options.find_hbonds:
        counts = {"strong": 0, "moderate": 0, "weak": 0}
        modes = {}
        for interaction in result.hbonds:
            counts[interaction.strength] = counts.get(
                interaction.strength, 0) + 1
            modes[interaction.geometry] = modes.get(
                interaction.geometry, 0) + 1
        lines.append(
            "氢键（<= %.1f A）: %d 条 [强 %d / 中 %d / 弱 %d]"
            % (result.options.cutoff, len(result.hbonds),
               counts["strong"], counts["moderate"], counts["weak"]))
        if result.hbonds:
            mode_text = " / ".join(
                "%s %d" % (key, value)
                for key, value in sorted(modes.items()))
            lines.append("氢键几何: %s" % mode_text)
    else:
        lines.append("氢键: 未启用")

    if result.options.find_salt:
        lines.append("盐桥（<= %.1f A）: %d 条"
                     % (result.options.salt_cutoff, len(result.salt_bridges)))
    else:
        lines.append("盐桥: 未启用")

    if result.options.find_hydrophobic:
        atom_contacts = (result.stats["hydrophobic_atoms_a"] +
                         result.stats["hydrophobic_atoms_b"])
        lines.append(
            "疏水界面（<= %.1f A）: %d 个残基对 / %d 个参与原子"
            % (result.options.hydrophobic_cutoff,
               len(result.hydrophobic_contacts), atom_contacts))
    else:
        lines.append("疏水界面: 未启用")

    if result.options.find_pi:
        geometries = {}
        for stack in result.pi_stacks:
            geometries[stack.geometry] = geometries.get(
                stack.geometry, 0) + 1
        line = "π–π 堆积（质心 <= %.1f A）: %d 条" % (
            result.options.pi_cutoff, len(result.pi_stacks))
        if result.stats.get("plip_stacks"):
            line += "（PLIP 补充 %d 条）" % result.stats["plip_stacks"]
        if geometries:
            line += " [" + " / ".join(
                "%s %d" % (key, value)
                for key, value in sorted(geometries.items())) + "]"
        lines.append(line)
    else:
        lines.append("π–π 堆积: 未启用")

    if result.total_interactions == 0:
        lines.append(
            "结果: 在所选阈值内未找到任何互作（无氢键/盐桥/疏水接触/π–π）。"
            "界面残基仍按 %.2f A 标注。" % result.options.interface_cutoff)

    for warning in result.warnings:
        lines.append("提示: %s" % warning)
    return "\n".join(lines)


def _log(text):
    print("PTI: " + text.replace("\n", "\nPTI: "))


def _message(text, level="info"):
    _log(text)
    if STATE.message_listener is not None:
        try:
            STATE.message_listener(text, level)
        except Exception:
            pass
