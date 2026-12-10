# -*- coding: utf-8 -*-
import os
import sys

ROOT = os.environ.get("PTI_ROOT") or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from pymol import cmd
from pymol_pti import controller, core

cmd.load(os.path.join(ROOT, "testdata", "1EVE.pdb"), "raw")
cmd.create("prot", "polymer")
cmd.create("lig", "resn E20")
cmd.delete("raw")
options = core.AnalysisOptions(
    cutoff=5.0, find_hbonds=True, find_salt=False, find_hydrophobic=False,
    find_pi=True, label_interface=True, use_plip=True,
    plip_pdb=os.path.join(ROOT, "testdata", "1EVE.pdb"))
result = controller.analyze("prot", "lig", options=options)
print("pi total", len(result.pi_stacks))
for stack in result.pi_stacks:
    print(stack.geometry, stack.distance, stack.ring_a.label, stack.ring_b.label)
print("plip added", result.stats.get("plip_stacks"))
print("warnings", result.warnings)
path = os.path.join(ROOT, "test_output", "plip_bridge_1EVE.png")
cmd.set("ray_opaque_background", 0)
cmd.png(path, width=1200, height=900, ray=1, quiet=1)
print("wrote", path, os.path.getsize(path))
