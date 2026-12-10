# -*- coding: utf-8 -*-
"""Optional bridge to an external PLIP installation.

PLIP is **not** bundled with this plugin.  The module only calls a separate
Python interpreter that has ``plip`` installed, parses its ``report.xml`` and
converts π–π records into the plugin's native :class:`core.PiStack` objects.

Why a separate interpreter?
    PyMOL 2.4 embeds Python 3.7; PLIP 2.3 requires Python >= 3.8 and OpenBabel
    bindings.  The bridge therefore never imports PLIP in-process.

Important limitation
    PLIP relies on Open Babel bond-order perception.  A PDB exported by PyMOL
    can lose the ligand's original CONECT records, in which case Open Babel
    reads aromatic rings as saturated and PLIP reports zero π–π stacks.  For
    best results point ``plip_pdb`` at the original complex PDB (the file that
    still contains the ligand CONECT records), not at a temporary export.
"""

import os
import shutil
import subprocess
import tempfile
import xml.etree.ElementTree as ET

from . import core

PLIP_TIMEOUT = 180
DEFAULT_MODULE = "plip.plipcmd"


class PLIPError(Exception):
    """A user-facing PLIP discovery / execution / parsing problem."""


def discover_python():
    """Return ``(python_exe, reason)``.

    Search order:
    1. ``PTI_PLIP_PYTHON`` environment variable;
    2. ``~/plip-env/python.exe`` (the layout used by the project's test env);
    3. a ``plip`` executable on PATH (legacy entry point).
    """
    candidates = []
    configured = os.environ.get("PTI_PLIP_PYTHON")
    if configured:
        candidates.append(configured)
    candidates.append(os.path.expanduser("~/plip-env/python.exe"))
    for candidate in candidates:
        if candidate and os.path.isfile(candidate):
            return os.path.abspath(candidate), ""
    legacy = shutil.which("plip")
    if legacy:
        return legacy, ""
    return None, ("未找到 PLIP。请设置环境变量 PTI_PLIP_PYTHON 指向装有 "
                  "plip 的 python.exe（例如 ~/plip-env/python.exe）。")


def _plip_env(python_exe):
    """Open Babel on Windows needs its DLL and data directories on PATH."""
    env = os.environ.copy()
    prefix = os.path.dirname(os.path.abspath(python_exe))
    library_bin = os.path.join(prefix, "Library", "bin")
    if os.path.isdir(library_bin):
        env["PATH"] = library_bin + os.pathsep + env.get("PATH", "")
        env.setdefault("BABEL_LIBDIR", library_bin)
    data_dir = os.path.join(prefix, "share", "openbabel")
    if os.path.isdir(data_dir):
        env.setdefault("BABEL_DATADIR", data_dir)
    return env


def run(pdb_path, python_exe=None, timeout=PLIP_TIMEOUT):
    """Run PLIP on *pdb_path* and return ``(xml_path, work_dir)``.

    The caller owns ``work_dir`` and should remove it afterwards.
    """
    pdb_path = os.path.abspath(os.path.expanduser(str(pdb_path)))
    if not os.path.isfile(pdb_path):
        raise PLIPError("PLIP 输入 PDB 不存在：%s" % pdb_path)
    python_exe = python_exe or discover_python()[0]
    if not python_exe:
        raise PLIPError(discover_python()[1])

    work_dir = tempfile.mkdtemp(prefix="pti_plip_")
    command = [
        python_exe, "-m", DEFAULT_MODULE,
        "-f", pdb_path,
        "-o", work_dir,
        "-x", "-s", "--nohydro", "--maxthreads", "1",
    ]
    try:
        completed = subprocess.run(
            command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            timeout=timeout, env=_plip_env(python_exe),
            creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
        )
    except subprocess.TimeoutExpired:
        shutil.rmtree(work_dir, ignore_errors=True)
        raise PLIPError("PLIP 运行超过 %d 秒，已中止。请检查输入或增大超时。"
                        % timeout)
    except OSError as exc:
        shutil.rmtree(work_dir, ignore_errors=True)
        raise PLIPError("无法启动 PLIP（%s）：%s" % (python_exe, exc))

    xml_path = os.path.join(work_dir, "report.xml")
    if completed.returncode != 0 or not os.path.isfile(xml_path):
        output = (completed.stdout or b"").decode("utf-8", "replace")
        shutil.rmtree(work_dir, ignore_errors=True)
        raise PLIPError(
            "PLIP 执行失败（退出码 %s）：\n%s"
            % (completed.returncode, output[-1200:]))
    return xml_path, work_dir


def _float_text(node, name, default=0.0):
    child = node.find(name)
    if child is None or child.text is None:
        return default
    try:
        return float(child.text.strip())
    except ValueError:
        return default


def _point(node, name):
    child = node.find(name)
    if child is None:
        return None
    try:
        return (float(child.findtext("x")),
                float(child.findtext("y")),
                float(child.findtext("z")))
    except (TypeError, ValueError):
        return None


def parse_pi_stacks(xml_path):
    """Parse ``pi_stacks`` records into plain dictionaries (no PyMOL needed).

    Each item contains ``prot``/``lig`` residue identifiers (chain, resi, resn),
    ``prot_point``/``lig_point`` centroids, distance, angle, offset and type.
    """
    try:
        root = ET.parse(xml_path).getroot()
    except (ET.ParseError, OSError) as exc:
        raise PLIPError("无法解析 PLIP report.xml：%s" % exc)

    records = []
    for node in root.iter("pi_stack"):
        prot_point = _point(node, "protcoo")
        lig_point = _point(node, "ligcoo")
        if prot_point is None or lig_point is None:
            continue
        records.append({
            "prot_chain": (node.findtext("reschain") or "").strip(),
            "prot_resi": (node.findtext("resnr") or "").strip(),
            "prot_resn": (node.findtext("restype") or "").strip().upper(),
            "lig_chain": (node.findtext("reschain_lig") or "").strip(),
            "lig_resi": (node.findtext("resnr_lig") or "").strip(),
            "lig_resn": (node.findtext("restype_lig") or "").strip().upper(),
            "prot_point": prot_point,
            "lig_point": lig_point,
            "distance": _float_text(node, "centdist"),
            "angle": _float_text(node, "angle"),
            "offset": _float_text(node, "offset"),
            "type": (node.findtext("type") or "").strip().upper(),
        })
    return records


def _find_residue(atoms, chain, resi, resn):
    for atom in atoms:
        if atom.resn == resn and atom.resi == resi:
            if not chain or not atom.chain or atom.chain == chain:
                return atom
    return None


def _ring(atom, centroid, label):
    residue = atom.residue if atom is not None else core.ResidueKey(
        "", "", "", label, 0)
    return core.Ring(residue, label, [], centroid, (0.0, 0.0, 1.0), 0.0)


def _as_pi_stacks(records, atoms_a, atoms_b):
    """Map PLIP ligand/protein records to object A/B and build PiStack objects."""
    out = []
    for record in records:
        prot_a = _find_residue(
            atoms_a, record["prot_chain"], record["prot_resi"],
            record["prot_resn"])
        lig_b = _find_residue(
            atoms_b, record["lig_chain"], record["lig_resi"],
            record["lig_resn"])
        # PLIP calls one side "protein" and the other "ligand", but the user's
        # object A/B order is arbitrary.  If the ligand is object A, swap.
        a_is_ligand = lig_b is None
        if a_is_ligand:
            lig_a = _find_residue(
                atoms_a, record["lig_chain"], record["lig_resi"],
                record["lig_resn"])
            prot_b = _find_residue(
                atoms_b, record["prot_chain"], record["prot_resi"],
                record["prot_resn"])
            if lig_a is None or prot_b is None:
                continue
            atom_a, atom_b = lig_a, prot_b
            point_a, point_b = record["lig_point"], record["prot_point"]
            label_a = "%s%s" % (record["lig_resn"], record["lig_resi"])
            label_b = "%s%s" % (record["prot_resn"], record["prot_resi"])
        else:
            if prot_a is None:
                continue
            atom_a, atom_b = prot_a, lig_b
            point_a, point_b = record["prot_point"], record["lig_point"]
            label_a = "%s%s" % (record["prot_resn"], record["prot_resi"])
            label_b = "%s%s" % (record["lig_resn"], record["lig_resi"])

        geometry = ("parallel (PLIP)" if record["type"] == "P"
                    else "t-shaped (PLIP)" if record["type"] == "T"
                    else "PLIP")
        out.append(core.PiStack(
            _ring(atom_a, point_a, label_a),
            _ring(atom_b, point_b, label_b),
            record["distance"], record["angle"], geometry, record["offset"]))
    return out


def supplement(result, pdb_path, python_exe=None, timeout=PLIP_TIMEOUT):
    """Run PLIP and append its π–π stacks to *result* in place.

    Never raises for a normal PLIP problem: a warning is appended to
    ``result.warnings`` so the native π–π result remains usable.
    """
    if not result.options.find_pi:
        return []
    if not pdb_path:
        result.warnings.append(
            "PLIP 未运行：没有提供原始复合物 PDB 路径。临时导出可能丢失配体"
            "键级；请直接指定原始 PDB，或使用原生 π–π 结果。")
        return []
    try:
        xml_path, work_dir = run(pdb_path, python_exe, timeout)
    except PLIPError as exc:
        result.warnings.append("PLIP 补充失败，已保留原生 π–π：%s" % exc)
        return []
    try:
        records = parse_pi_stacks(xml_path)
        stacks = _as_pi_stacks(records, result.atoms_a, result.atoms_b)
    finally:
        shutil.rmtree(work_dir, ignore_errors=True)

    if not stacks:
        result.warnings.append(
            "PLIP 未在该结构中报告 π–π 堆积（可能是配体芳香性未识别，"
            "或该结合位点确实没有 π–π）。原生 π–π 结果不受影响。")
        return []
    existing = [(s.ring_a.centroid, s.ring_b.centroid) for s in result.pi_stacks]
    added = 0
    for stack in stacks:
        duplicate = any(
            _distance(stack.ring_a.centroid, old_a) < 0.75 and
            _distance(stack.ring_b.centroid, old_b) < 0.75
            for old_a, old_b in existing)
        if not duplicate:
            result.pi_stacks.append(stack)
            existing.append((stack.ring_a.centroid, stack.ring_b.centroid))
            added += 1
    result.pi_stacks.sort(key=lambda s: (
        s.distance, core_residue_sort_key(s.res_a),
        core_residue_sort_key(s.res_b)))
    result.stats["pi_stacks"] = len(result.pi_stacks)
    result.stats["plip_stacks"] = added
    if added == 0:
        result.warnings.append("PLIP 的 π–π 记录与原生结果重复，未重复绘制。")
    return stacks


def _distance(a, b):
    return ((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 +
            (a[2] - b[2]) ** 2) ** 0.5


def core_residue_sort_key(residue):
    """Local copy to avoid importing a private helper from core."""
    return (residue.chain or "", str(residue.resi), residue.ins_code or "")
