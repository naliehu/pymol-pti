# -*- coding: utf-8 -*-
"""Qt GUI panel for the PTI plugin (PyMOL >= 2.4, PyQt5)."""

import os
import time
import traceback

from pymol.Qt import QtCore, QtWidgets

from . import controller, core
from .constants import (
    ALLOWED_CUTOFFS,
    DEFAULT_DPI,
    DEFAULT_HEIGHT,
    DEFAULT_WIDTH,
    PLUGIN_NAME,
    PLUGIN_VERSION,
    RAY_DPI_RANGE,
    RAY_HEIGHT_RANGE,
    RAY_WIDTH_RANGE,
)


class PTIPanel(QtWidgets.QDialog):
    def __init__(self, parent=None):
        super(PTIPanel, self).__init__(parent)
        self.setWindowTitle("%s v%s" % (PLUGIN_NAME, PLUGIN_VERSION))
        self.setMinimumWidth(620)
        self.resize(660, 880)
        self.setAttribute(QtCore.Qt.WA_DeleteOnClose, False)
        self._build_ui()
        controller.set_options_provider(self.get_options)
        controller.set_result_listener(self.on_result)
        controller.set_message_listener(self.on_message)
        self.refresh_objects()
        self.log("插件已就绪。导入两个分子后会自动查找并标注界面残基；"
                 "默认显示 5 A 内氢键。")

    # ------------------------------------------------------------------
    # UI construction
    # ------------------------------------------------------------------
    def _build_ui(self):
        main = QtWidgets.QVBoxLayout(self)
        main.setSpacing(8)

        title = QtWidgets.QLabel("蛋白互作分析（PTI）")
        title.setStyleSheet("font-size: 18px; font-weight: bold;")
        subtitle = QtWidgets.QLabel(
            "蛋白–蛋白 / 蛋白–配体 / 蛋白–核酸 / 蛋白–水·离子界面 · "
            "默认 5 Å 氢键 · 可切换 3 Å / 2.5 Å · 透明背景 PNG 一键出图")
        subtitle.setWordWrap(True)
        subtitle.setStyleSheet("color: #555;")
        main.addWidget(title)
        main.addWidget(subtitle)

        # --- objects -------------------------------------------------
        object_group = QtWidgets.QGroupBox(
            "1. 分子对象（恰好两个：蛋白/核酸/配体/水/离子）")
        object_layout = QtWidgets.QGridLayout(object_group)
        object_layout.addWidget(QtWidgets.QLabel("对象 A："), 0, 0)
        self.combo_a = QtWidgets.QComboBox()
        self.combo_a.setMinimumWidth(180)
        object_layout.addWidget(self.combo_a, 0, 1)
        self.btn_refresh = QtWidgets.QPushButton("刷新对象")
        self.btn_refresh.clicked.connect(self.refresh_objects)
        object_layout.addWidget(self.btn_refresh, 0, 2)
        object_layout.addWidget(QtWidgets.QLabel("对象 B："), 1, 0)
        self.combo_b = QtWidgets.QComboBox()
        self.combo_b.setMinimumWidth(180)
        object_layout.addWidget(self.combo_b, 1, 1)
        self.object_status = QtWidgets.QLabel("正在检测对象...")
        self.object_status.setWordWrap(True)
        self.object_status.setStyleSheet("color: #444;")
        object_layout.addWidget(self.object_status, 2, 0, 1, 3)
        main.addWidget(object_group)

        # --- options -------------------------------------------------
        option_group = QtWidgets.QGroupBox("2. 分析选项")
        option_layout = QtWidgets.QGridLayout(option_group)

        option_layout.addWidget(QtWidgets.QLabel("氢键距离阈值："), 0, 0)
        self.combo_threshold = QtWidgets.QComboBox()
        labels = {
            5.0: "5.0 Å（默认，宽松）",
            3.0: "3.0 Å（常用）",
            2.5: "2.5 Å（严格）",
        }
        for value in ALLOWED_CUTOFFS:
            self.combo_threshold.addItem(labels.get(value, "%.1f Å" % value),
                                         value)
        self.combo_threshold.setCurrentIndex(0)
        option_layout.addWidget(self.combo_threshold, 0, 1, 1, 2)

        self.check_salt = QtWidgets.QCheckBox(
            "显示盐桥（Lys/Arg/His ↔ Asp/Glu/核酸磷酸/离子）")
        self.check_salt.setChecked(False)
        option_layout.addWidget(self.check_salt, 1, 0, 1, 3)

        self.check_hydrophobic = QtWidgets.QCheckBox(
            "显示疏水界面（碳-碳接触，含配体/核酸碳）")
        self.check_hydrophobic.setChecked(False)
        option_layout.addWidget(self.check_hydrophobic, 2, 0, 1, 3)

        self.check_pi = QtWidgets.QCheckBox(
            "显示 π–π 堆积（Phe/Tyr/Trp/His 与核酸碱基）")
        self.check_pi.setChecked(True)
        option_layout.addWidget(self.check_pi, 3, 0, 1, 3)

        self.check_labels = QtWidgets.QCheckBox("标注界面残基（每个残基一个标签）")
        self.check_labels.setChecked(True)
        option_layout.addWidget(self.check_labels, 4, 0, 1, 3)

        self.check_auto = QtWidgets.QCheckBox(
            "加载两个分子后自动分析（每 0.8 秒检查一次）")
        self.check_auto.setChecked(controller.is_auto())
        self.check_auto.toggled.connect(self._toggle_auto)
        option_layout.addWidget(self.check_auto, 5, 0, 1, 3)

        option_layout.addWidget(QtWidgets.QLabel("盐桥阈值："), 6, 0)
        self.spin_salt = QtWidgets.QDoubleSpinBox()
        self.spin_salt.setRange(2.0, 6.0)
        self.spin_salt.setSingleStep(0.5)
        self.spin_salt.setDecimals(1)
        self.spin_salt.setSuffix(" Å")
        self.spin_salt.setValue(4.0)
        option_layout.addWidget(self.spin_salt, 6, 1)
        option_layout.addWidget(QtWidgets.QLabel("疏水阈值："), 6, 2)
        self.spin_hydrophobic = QtWidgets.QDoubleSpinBox()
        self.spin_hydrophobic.setRange(2.0, 6.0)
        self.spin_hydrophobic.setSingleStep(0.5)
        self.spin_hydrophobic.setDecimals(1)
        self.spin_hydrophobic.setSuffix(" Å")
        self.spin_hydrophobic.setValue(4.0)
        option_layout.addWidget(self.spin_hydrophobic, 6, 3)

        self.check_plip = QtWidgets.QCheckBox(
            "使用外部 PLIP 补充 π–π（仅手动分析；需原始复合物 PDB）")
        self.check_plip.setChecked(False)
        self.check_plip.setToolTip(
            "PLIP 在独立 Python 环境中运行。PyMOL 临时导出的 PDB 可能丢失"
            "配体芳香性，建议在下方指定原始复合物 PDB。")
        option_layout.addWidget(self.check_plip, 7, 0, 1, 4)

        option_layout.addWidget(QtWidgets.QLabel("PLIP PDB："), 8, 0)
        self.edit_plip_pdb = QtWidgets.QLineEdit()
        self.edit_plip_pdb.setPlaceholderText(
            "留空 = 临时导出（可能丢失配体键级）；建议选原始 PDB")
        option_layout.addWidget(self.edit_plip_pdb, 8, 1, 1, 2)
        self.btn_plip_pdb = QtWidgets.QPushButton("浏览...")
        self.btn_plip_pdb.clicked.connect(self._browse_plip_pdb)
        option_layout.addWidget(self.btn_plip_pdb, 8, 3)
        main.addWidget(option_group)

        # --- output --------------------------------------------------
        output_group = QtWidgets.QGroupBox("3. 出图与导出")
        output_layout = QtWidgets.QGridLayout(output_group)
        output_layout.addWidget(QtWidgets.QLabel("输出目录："), 0, 0)
        self.edit_outdir = QtWidgets.QLineEdit(controller.default_output_dir())
        output_layout.addWidget(self.edit_outdir, 0, 1, 1, 3)
        self.btn_browse = QtWidgets.QPushButton("浏览...")
        self.btn_browse.clicked.connect(self._browse_outdir)
        output_layout.addWidget(self.btn_browse, 0, 4)

        output_layout.addWidget(QtWidgets.QLabel("文件名前缀："), 1, 0)
        self.edit_basename = QtWidgets.QLineEdit()
        self.edit_basename.setPlaceholderText("留空 = PTI_对象A_对象B")
        output_layout.addWidget(self.edit_basename, 1, 1, 1, 4)

        output_layout.addWidget(QtWidgets.QLabel("宽度："), 2, 0)
        self.spin_width = QtWidgets.QSpinBox()
        self.spin_width.setRange(*RAY_WIDTH_RANGE)
        self.spin_width.setValue(DEFAULT_WIDTH)
        self.spin_width.setSuffix(" px")
        output_layout.addWidget(self.spin_width, 2, 1)
        output_layout.addWidget(QtWidgets.QLabel("高度："), 2, 2)
        self.spin_height = QtWidgets.QSpinBox()
        self.spin_height.setRange(*RAY_HEIGHT_RANGE)
        self.spin_height.setValue(DEFAULT_HEIGHT)
        self.spin_height.setSuffix(" px")
        output_layout.addWidget(self.spin_height, 2, 3)
        output_layout.addWidget(QtWidgets.QLabel("DPI："), 2, 4)
        self.spin_dpi = QtWidgets.QSpinBox()
        self.spin_dpi.setRange(*RAY_DPI_RANGE)
        self.spin_dpi.setValue(DEFAULT_DPI)
        output_layout.addWidget(self.spin_dpi, 2, 5)

        output_layout.addWidget(
            QtWidgets.QLabel("背景：透明（固定，RGBA PNG）"), 3, 0, 1, 3)
        self.check_session = QtWidgets.QCheckBox("同时保存 .pse 会话")
        self.check_session.setChecked(True)
        output_layout.addWidget(self.check_session, 3, 3, 1, 3)
        main.addWidget(output_group)

        # --- actions -------------------------------------------------
        buttons = QtWidgets.QHBoxLayout()
        self.btn_analyze = QtWidgets.QPushButton("分析并标注")
        self.btn_analyze.clicked.connect(lambda: self.run(False))
        self.btn_export = QtWidgets.QPushButton("一键分析并出图")
        self.btn_export.setDefault(True)
        self.btn_export.clicked.connect(lambda: self.run(True))
        self.btn_view = QtWidgets.QPushButton("仅导出当前视图")
        self.btn_view.clicked.connect(self.export_current_view)
        self.btn_clear = QtWidgets.QPushButton("清除 PTI 结果")
        self.btn_clear.clicked.connect(self.clear)
        buttons.addWidget(self.btn_analyze)
        buttons.addWidget(self.btn_export)
        buttons.addWidget(self.btn_view)
        buttons.addWidget(self.btn_clear)
        main.addLayout(buttons)

        log_label = QtWidgets.QLabel("运行日志")
        log_label.setStyleSheet("font-weight: bold;")
        main.addWidget(log_label)
        self.log_view = QtWidgets.QPlainTextEdit()
        self.log_view.setReadOnly(True)
        self.log_view.setMaximumBlockCount(3000)
        self.log_view.setMinimumHeight(150)
        main.addWidget(self.log_view, 1)

        self.status_label = QtWidgets.QLabel("就绪")
        self.status_label.setStyleSheet("color: #666;")
        main.addWidget(self.status_label)

    # ------------------------------------------------------------------
    # Object handling
    # ------------------------------------------------------------------
    def refresh_objects(self):
        objects = controller.list_objects()
        valid = [obj for obj in objects if obj.get("valid")]
        invalid = [obj for obj in objects if not obj.get("valid")]
        names = [obj["name"] for obj in valid]
        current_a = self.combo_a.currentText()
        current_b = self.combo_b.currentText()

        self.combo_a.blockSignals(True)
        self.combo_b.blockSignals(True)
        self.combo_a.clear()
        self.combo_b.clear()
        self.combo_a.addItems(names)
        self.combo_b.addItems(names)
        if current_a in names:
            self.combo_a.setCurrentText(current_a)
        if current_b in names:
            self.combo_b.setCurrentText(current_b)
        elif len(names) >= 2:
            self.combo_b.setCurrentIndex(1)
        self.combo_a.blockSignals(False)
        self.combo_b.blockSignals(False)

        if invalid:
            self.log("警告：对象 %s 的名称含空格或特殊字符，无法自动分析；"
                     "请执行 rename。" % ", ".join(o["name"] for o in invalid))
        if len(valid) == 0:
            text = "未检测到分子对象，请先导入两个分子（蛋白/核酸/配体/水/离子）。"
        elif len(valid) == 1:
            text = "只检测到 1 个分子对象（%s），需要恰好两个。" % names[0]
        elif len(valid) == 2:
            text = ("已检测到 2 个对象：%s [%s] / %s [%s]。自动分析开启时，"
                    "载入后会自动运行。"
                    % (names[0], core.kind_label(valid[0].get("kind")),
                       names[1], core.kind_label(valid[1].get("kind"))))
        else:
            text = ("检测到 %d 个分子对象（%s）。分析会停止；"
                    "请删除多余对象后重试。" % (len(valid), ", ".join(names)))
        self.object_status.setText(text)
        self.status_label.setText(
            "对象数：%d（需要 2 个）" % len(valid))

    # ------------------------------------------------------------------
    # Options / actions
    # ------------------------------------------------------------------
    def get_options(self):
        return core.AnalysisOptions(
            cutoff=self.combo_threshold.currentData() or 5.0,
            interface_cutoff=None,
            salt_cutoff=self.spin_salt.value(),
            hydrophobic_cutoff=self.spin_hydrophobic.value(),
            find_hbonds=True,
            find_salt=self.check_salt.isChecked(),
            find_hydrophobic=self.check_hydrophobic.isChecked(),
            find_pi=self.check_pi.isChecked(),
            label_interface=self.check_labels.isChecked(),
            use_plip=self.check_plip.isChecked(),
            plip_pdb=self.edit_plip_pdb.text().strip() or None,
        )

    def _output_settings(self):
        outdir = self.edit_outdir.text().strip() or controller.default_output_dir()
        basename = self.edit_basename.text().strip() or None
        return (outdir, basename, self.spin_width.value(),
                self.spin_height.value(), self.spin_dpi.value())

    def run(self, export):
        outdir, basename, width, height, dpi = self._output_settings()
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.WaitCursor)
        try:
            result = controller.analyze(
                self.combo_a.currentText() or None,
                self.combo_b.currentText() or None,
                options=self.get_options(),
                export=export,
                outdir=outdir,
                basename=basename,
                width=width,
                height=height,
                dpi=dpi,
                save_session=self.check_session.isChecked(),
            )
            if result.total_interactions == 0:
                text = ("在所选阈值内未找到任何互作。界面残基仍按 %.2f Å 标注；"
                        "可尝试 5 Å 阈值或开启盐桥/疏水/π–π 选项。"
                        % result.options.interface_cutoff)
                self.log("提示：" + text)
                QtWidgets.QMessageBox.information(self, "无互作结果", text)
            if result.export_paths.get("png"):
                self.status_label.setText(
                    "出图完成：" + result.export_paths["png"])
            else:
                self.status_label.setText(
                    "分析完成：界面 A %d / B %d"
                    % (len(result.iface_a), len(result.iface_b)))
        except core.AnalysisError as exc:
            self.log("错误：" + str(exc))
            QtWidgets.QMessageBox.warning(self, "无法分析", str(exc))
        except Exception:
            details = traceback.format_exc()
            self.log("内部错误：\n" + details)
            QtWidgets.QMessageBox.critical(
                self, "分析失败", "发生未预期错误，详见运行日志。\n\n" + details[-2000:])
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()

    def export_current_view(self):
        outdir, basename, width, height, dpi = self._output_settings()
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.WaitCursor)
        try:
            paths = controller.export_current(
                outdir, basename or "PTI_view", width, height, dpi)
            self.log("当前视图已导出：" + paths["png"])
            self.status_label.setText("PNG：" + paths["png"])
        except Exception as exc:
            self.log("导出失败：" + str(exc))
            QtWidgets.QMessageBox.warning(self, "导出失败", str(exc))
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()

    def clear(self):
        controller.clear()
        self.status_label.setText("已清除 PTI 结果")

    def _toggle_auto(self, checked):
        controller.set_auto(checked)
        self.log("自动分析已%s。" % ("开启" if checked else "关闭"))
        if checked:
            self.refresh_objects()

    def _browse_outdir(self):
        path = QtWidgets.QFileDialog.getExistingDirectory(
            self, "选择输出目录", self.edit_outdir.text().strip() or os.path.expanduser("~"))
        if path:
            self.edit_outdir.setText(path)

    def _browse_plip_pdb(self):
        path, _ = QtWidgets.QFileDialog.getOpenFileName(
            self, "选择原始复合物 PDB（保留配体 CONECT 的记录）",
            self.edit_plip_pdb.text().strip() or os.path.expanduser("~"),
            "PDB files (*.pdb *.ent);;All files (*)")
        if path:
            self.edit_plip_pdb.setText(path)
            self.check_plip.setChecked(True)

    # ------------------------------------------------------------------
    # Callbacks from controller
    # ------------------------------------------------------------------
    def on_result(self, result):
        # Auto-analysis can finish while this panel is already open; refresh the
        # object combos so the UI does not claim "no objects" after a successful
        # automatic run.
        self.refresh_objects()
        self.log(controller.format_summary(result))
        if result.export_paths.get("png"):
            self.status_label.setText("PNG：" + result.export_paths["png"])
        else:
            self.status_label.setText(
                "分析完成：A %d / B %d 界面残基"
                % (len(result.iface_a), len(result.iface_b)))

    def on_message(self, text, level="info"):
        prefix = ""
        if level == "warning":
            prefix = "[警告] "
        elif level == "error":
            prefix = "[错误] "
        self.log(prefix + text)
        if level == "warning":
            self.status_label.setText("警告：" + text.splitlines()[0])

    def log(self, text):
        stamp = time.strftime("[%H:%M:%S] ")
        self.log_view.appendPlainText(stamp + str(text))
        bar = self.log_view.verticalScrollBar()
        bar.setValue(bar.maximum())

    # ------------------------------------------------------------------
    # Window behaviour
    # ------------------------------------------------------------------
    def closeEvent(self, event):
        # Keep the singleton alive: closing the panel must not disconnect the
        # auto-analysis timer or lose the last result.
        event.ignore()
        self.hide()
