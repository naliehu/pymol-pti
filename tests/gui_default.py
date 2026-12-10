"""Headful default-state test: fresh panel, 5 A, H-bonds only, export."""
from __future__ import print_function

import os
import sys
import traceback

ROOT = os.environ.get("PTI_ROOT") or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "test_output", "gui_default")
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)


def main():
    if not os.path.isdir(OUT):
        os.makedirs(OUT)
    from pymol import cmd
    from pymol.Qt import QtCore

    cmd.load(os.path.join(ROOT, "testdata", "1YCR.pdb"), "protA")
    cmd.create("protB", "protA and chain B")
    cmd.remove("protA and chain B")
    cmd.remove("protB and not chain B")

    import pymol_pti
    pymol_pti.__init_plugin__(None)
    panel = pymol_pti.show_panel()
    panel.edit_outdir.setText(OUT)
    panel.edit_basename.setText("gui_default_5A")

    def export():
        try:
            print("[gui_default] before export threshold=%r salt=%r hydro=%r labels=%r pi=%r plip=%r" % (
                panel.combo_threshold.currentData(),
                panel.check_salt.isChecked(),
                panel.check_hydrophobic.isChecked(),
                panel.check_labels.isChecked(),
                panel.check_pi.isChecked(),
                panel.check_plip.isChecked()))
            assert panel.check_pi.isChecked(), "pi default should be on"
            assert not panel.check_plip.isChecked(), "plip default should be off"
            panel.btn_export.click()
            from pymol_pti import controller
            result = controller.STATE.last_result
            print("[gui_default] result threshold=%r hbonds=%r salt=%r hydro=%r" % (
                result.options.cutoff, len(result.hbonds),
                len(result.salt_bridges), len(result.hydrophobic_contacts)))
            print("[gui_default] paths=%r" % (result.export_paths,))
            print("[gui_default] status=%r" % (panel.status_label.text(),))
        except Exception:
            print("[gui_default] FAILED:\n" + traceback.format_exc())

    QtCore.QTimer.singleShot(2500, export)


try:
    main()
except Exception:
    print("[gui_default] FAILED:\n" + traceback.format_exc())
    raise
