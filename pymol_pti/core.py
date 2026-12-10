# -*- coding: utf-8 -*-
"""Pure-Python interaction analysis.

The module deliberately has **no PyMOL dependency**.  ``pymol_io`` converts
PyMOL atoms into :class:`AtomRecord` objects, this module computes the
interface, and ``pymol_io`` turns the result back into PyMOL selections and
distance objects.  Keeping the science pure makes the algorithms testable
outside PyMOL and prevents GUI/OpenGL state from leaking into the analysis.

Geometry
--------
* interface residue: any atom of the residue within ``interface_cutoff`` of
  any atom of the partner (default 4.0 A, never smaller than the active H-bond
  threshold).  The partner may be protein, nucleic acid, ligand, water or ion.
* hydrogen bond: N/O/S donor-acceptor pair within ``cutoff``.  Protein and
  nucleic-acid donor/acceptor rules are residue-specific; ligands use a
  conservative generic N/O/S rule.  Water oxygen is an acceptor and is a donor
  only when hydrogens are present.  Monatomic ions do not form H-bonds.  If
  hydrogens are present the D-H...A angle must be >= 110 deg; otherwise the
  X-D...A angle must be >= 90 deg.  N...N pairs and proline backbone N donors
  are excluded.  The geometry mode is reported so users can judge the result.
* salt bridge: Lys/Arg/His positive group versus Asp/Glu/nucleic phosphate
  negative group within 4.0 A; terminal N/OXT charges are included.  Optional
  ion pairs and ligand carboxylate/phosphate oxygens are heuristics.
* hydrophobic contact: protein side-chain carbons, nucleic-acid carbons and
  ligand carbons within 4.0 A.
* π–π stacking: aromatic ring centroids within 5.5 A.  Parallel rings require
  a normal angle <= 30 deg and a lateral offset <= 2.0 A; edge-to-face rings
  require a normal angle >= 60 deg.  Protein Phe/Tyr/Trp/His and nucleic-acid
  purine/pyrimidine rings are recognised.  Ligand rings are not guessed from
  bonding because PDB files rarely encode bond orders; ligand π–π is therefore
  outside the current scientific scope.
"""

import math
import re
from collections import namedtuple

from .constants import (
    ALLOWED_CUTOFFS,
    AMINO_ACID_RESIDUES,
    DEFAULT_CUTOFF,
    HBOND_HEAVY_MIN_ANGLE,
    HBOND_MIN_ANGLE,
    HEAVY_NEIGHBOR_MAX,
    HYDROGEN_MAX_BOND,
    HYDROPHOBIC_ATOM_NAMES,
    HYDROPHOBIC_CUTOFF,
    HYDROPHOBIC_RESIDUES,
    INTERFACE_MIN_CUTOFF,
    ION_CHARGES,
    ION_RESIDUES,
    LIGAND_NEGATIVE_OXYGENS,
    MAX_CUTOFF,
    NEGATIVE_ATOMS,
    NUCLEIC_ACCEPTORS,
    NUCLEIC_DONORS,
    NUCLEIC_PHOSPHATE_OXYGENS,
    NUCLEIC_PURINE_RINGS,
    NUCLEIC_PURINES,
    NUCLEIC_PYRIMIDINE_RINGS,
    NUCLEIC_PYRIMIDINES,
    NUCLEIC_RESIDUES,
    NUCLEIC_SUGAR_OXYGENS,
    PI_CUTOFF,
    PI_MAX_OFFSET,
    PI_MIN_DISTANCE,
    PI_PARALLEL_ANGLE,
    PI_PLANARITY_MAX,
    PI_RING_TEMPLATES,
    PI_T_ANGLE,
    POSITIVE_ATOMS,
    PROTEIN_N_ACCEPTORS,
    PROTEIN_N_DONORS,
    PROTEIN_O_DONORS,
    PROTEIN_S_ACCEPTORS,
    PROTEIN_S_DONORS,
    SALT_BRIDGE_CUTOFF,
    WATER_RESIDUES,
)


class AnalysisError(Exception):
    """User-facing problem (no atoms, missing residues, too few objects...)."""


class ResidueKey(namedtuple("ResidueKey", "chain resi ins_code resn resv")):
    """Stable residue identity.

    ``resi`` is the author residue number string (insertion codes matter),
    ``resv`` is PyMOL's numeric ``resi_number``.  Both are kept because PDB
    files may contain insertion codes or negative numbers.
    """

    __slots__ = ()


class AtomRecord(object):
    """Minimal immutable-by-convention atom representation used by core."""

    __slots__ = (
        "obj", "atom_id", "name", "resn", "resi", "ins_code", "chain",
        "segi", "element", "x", "y", "z", "alt", "hetatm", "resv", "order",
        "index",
    )

    def __init__(self, obj, atom_id, name, resn, resi, ins_code, chain, segi,
                 element, x, y, z, alt="", hetatm=0, resv=0, order=0,
                 index=0):
        self.obj = obj
        self.atom_id = int(atom_id or 0)
        self.name = str(name or "").strip().upper()
        self.resn = str(resn or "").strip().upper()
        self.resi = str(resi).strip() if resi is not None else ""
        self.ins_code = str(ins_code or "").strip()
        self.chain = str(chain or "").strip()
        self.segi = str(segi or "").strip()
        self.element = str(element or "").strip().upper()
        self.x = float(x)
        self.y = float(y)
        self.z = float(z)
        self.alt = str(alt or "").strip()
        self.hetatm = int(hetatm or 0)
        self.resv = int(resv) if resv is not None else 0
        self.order = int(order or 0)
        self.index = int(index or 0)

    @property
    def key(self):
        """Unique key inside an object, even when PyMOL has no atom IDs."""
        if self.atom_id > 0:
            return (self.obj, "id", self.atom_id)
        return (self.obj, "index", self.index)

    @property
    def residue(self):
        return ResidueKey(self.chain, self.resi, self.ins_code,
                          self.resn, self.resv)

    @property
    def coord(self):
        return (self.x, self.y, self.z)

    @property
    def resclass(self):
        """One of protein / nucleic / water / ion / ligand / other."""
        return classify_residue(self.resn)

    def __repr__(self):
        return "AtomRecord(%s/%s %s%s %s)" % (
            self.obj, self.resn, self.resi, self.ins_code, self.name)


# ---------------------------------------------------------------------------
# Residue / object classification
# ---------------------------------------------------------------------------
def classify_residue(resn):
    """Classify a residue name without needing the parent object type.

    The classification is deliberately conservative and name-based: PDB
    residue names are the one piece of metadata that is consistently present
    for proteins, nucleic acids, ligands, water and ions.
    """
    resn = (resn or "").strip().upper()
    if resn in WATER_RESIDUES:
        return "water"
    if resn in ION_RESIDUES:
        return "ion"
    if resn in NUCLEIC_RESIDUES:
        return "nucleic"
    if resn in AMINO_ACID_RESIDUES:
        return "protein"
    return "ligand"


def classify_atoms(atoms):
    """Return counts and the dominant kind for a sequence of atom records."""
    counts = {"protein": 0, "nucleic": 0, "water": 0, "ion": 0,
              "ligand": 0, "other": 0}
    for atom in atoms:
        counts[classify_residue(atom.resn)] += 1
    total = sum(counts.values())
    present = [name for name in ("protein", "nucleic", "water", "ion",
                                 "ligand") if counts[name]]
    if not total:
        kind = "other"
    elif len(present) == 1:
        kind = present[0]
    else:
        kind = "mixed"
    counts["total"] = total
    counts["kind"] = kind
    return counts


def kind_label(kind):
    """Chinese label used in summaries and GUI status text."""
    return {
        "protein": "蛋白",
        "nucleic": "核酸",
        "ligand": "配体",
        "water": "水",
        "ion": "离子",
        "mixed": "混合",
        "other": "其他",
    }.get(kind, "其他")


class AnalysisOptions(object):
    """All thresholds and feature switches in one place.

    Parameters
    ----------
    cutoff : float
        H-bond distance threshold; the GUI offers 5.0 / 3.0 / 2.5 A.
    interface_cutoff : float or None
        Interface residue cutoff.  ``None`` -> ``max(4.0, cutoff)``.
    salt_cutoff, hydrophobic_cutoff : float
        Distance thresholds for the optional interaction types.
    find_hbonds, find_salt, find_hydrophobic : bool
        Feature switches.
    label_interface : bool
        Whether the PyMOL layer should create residue labels (GUI option).
    find_pi : bool
        Enable aromatic π–π stacking detection.  Off by default because it is
        an optional interaction layer, like salt bridges and hydrophobic
        contacts.
    pi_cutoff, pi_parallel_angle, pi_t_angle, pi_max_offset, pi_planarity :
        π–π geometry thresholds.  Defaults are documented in ``constants.py``.
    """

    def __init__(self, cutoff=DEFAULT_CUTOFF, interface_cutoff=None,
                 salt_cutoff=SALT_BRIDGE_CUTOFF,
                 hydrophobic_cutoff=HYDROPHOBIC_CUTOFF,
                 find_hbonds=True, find_salt=False,
                 find_hydrophobic=False,
                 hbond_min_angle=HBOND_MIN_ANGLE,
                 hbond_heavy_min_angle=HBOND_HEAVY_MIN_ANGLE,
                 label_interface=True, find_pi=False,
                 pi_cutoff=PI_CUTOFF,
                 pi_parallel_angle=PI_PARALLEL_ANGLE,
                 pi_t_angle=PI_T_ANGLE,
                 pi_max_offset=PI_MAX_OFFSET,
                 pi_planarity=PI_PLANARITY_MAX,
                 use_plip=False, plip_pdb=None):
        try:
            cutoff = float(cutoff)
        except (TypeError, ValueError):
            raise AnalysisError("距离阈值必须是数字，收到：%r" % (cutoff,))
        if not math.isfinite(cutoff) or cutoff <= 0 or cutoff > MAX_CUTOFF:
            raise AnalysisError(
                "距离阈值必须在 0-%g A 之间，收到 %.2f A。" % (MAX_CUTOFF, cutoff))
        if not any(abs(cutoff - value) < 1e-6 for value in ALLOWED_CUTOFFS):
            raise AnalysisError(
                "氢键距离阈值只支持 5.0 A、3.0 A、2.5 A（默认 5.0 A），"
                "收到 %.2f A。" % cutoff)
        if interface_cutoff is None:
            interface_cutoff = max(INTERFACE_MIN_CUTOFF, cutoff)
        interface_cutoff = float(interface_cutoff)
        if interface_cutoff < cutoff:
            raise AnalysisError("界面残基阈值不能小于氢键阈值。")
        if interface_cutoff > MAX_CUTOFF:
            raise AnalysisError("界面残基阈值过大（最大 %g A）。" % MAX_CUTOFF)
        for value, name in ((salt_cutoff, "盐桥阈值"),
                            (hydrophobic_cutoff, "疏水阈值"),
                            (pi_cutoff, "π–π 质心阈值")):
            try:
                value = float(value)
            except (TypeError, ValueError):
                raise AnalysisError("%s必须是数字。" % name)
            if value <= 0 or value > MAX_CUTOFF:
                raise AnalysisError("%s必须在 0-%g A 之间。" % (name, MAX_CUTOFF))
        for value, name in ((pi_parallel_angle, "π–π 平行角"),
                            (pi_t_angle, "π–π T 型角")):
            try:
                value = float(value)
            except (TypeError, ValueError):
                raise AnalysisError("%s必须是数字。" % name)
            if value < 0 or value > 90:
                raise AnalysisError("%s必须在 0-90 度之间。" % name)
        try:
            pi_max_offset = float(pi_max_offset)
            pi_planarity = float(pi_planarity)
        except (TypeError, ValueError):
            raise AnalysisError("π–π 几何参数必须是数字。")
        if pi_max_offset < 0 or pi_planarity <= 0:
            raise AnalysisError("π–π 偏移/平面性参数必须为正数。")
        self.cutoff = cutoff
        self.interface_cutoff = interface_cutoff
        self.salt_cutoff = float(salt_cutoff)
        self.hydrophobic_cutoff = float(hydrophobic_cutoff)
        self.find_hbonds = bool(find_hbonds)
        self.find_salt = bool(find_salt)
        self.find_hydrophobic = bool(find_hydrophobic)
        self.hbond_min_angle = float(hbond_min_angle)
        self.hbond_heavy_min_angle = float(hbond_heavy_min_angle)
        self.label_interface = bool(label_interface)
        self.find_pi = bool(find_pi)
        self.pi_cutoff = float(pi_cutoff)
        self.pi_parallel_angle = float(pi_parallel_angle)
        self.pi_t_angle = float(pi_t_angle)
        self.pi_max_offset = pi_max_offset
        self.pi_planarity = pi_planarity
        self.use_plip = bool(use_plip)
        self.plip_pdb = str(plip_pdb).strip() if plip_pdb else None

    def describe(self):
        parts = ["H-bond<=%.1f A" % self.cutoff]
        if self.find_salt:
            parts.append("salt<=%.1f A" % self.salt_cutoff)
        if self.find_hydrophobic:
            parts.append("hydrophobic<=%.1f A" % self.hydrophobic_cutoff)
        if self.find_pi:
            parts.append("pi-pi<=%.1f A" % self.pi_cutoff)
        return ", ".join(parts)


class Interaction(object):
    """A single hydrogen bond or salt bridge."""

    __slots__ = ("a", "b", "distance", "angle", "geometry", "kind")

    def __init__(self, a, b, distance, angle=None, geometry="", kind=""):
        self.a = a
        self.b = b
        self.distance = float(distance)
        self.angle = angle
        self.geometry = geometry
        self.kind = kind

    @property
    def strength(self):
        if self.distance <= 3.2:
            return "strong"
        if self.distance <= 4.0:
            return "moderate"
        return "weak"

    def __repr__(self):
        return "%s(%.2f A, %s)" % (self.kind, self.distance, self.geometry)


class Ring(object):
    """A fitted aromatic ring plane."""

    __slots__ = ("residue", "label", "atoms", "centroid", "normal",
                 "planarity")

    def __init__(self, residue, label, atoms, centroid, normal, planarity):
        self.residue = residue
        self.label = label
        self.atoms = tuple(atoms)
        self.centroid = tuple(centroid)
        self.normal = tuple(normal)
        self.planarity = float(planarity)

    def __repr__(self):
        return "Ring(%s, %.2f A)" % (self.label, self.planarity)


class PiStack(object):
    """One π–π stacking pair between two aromatic rings.

    ``distance`` is centroid-to-centroid, not an atom–atom distance.  ``angle``
    is the angle between the ring normals: 0° = parallel, 90° = edge-to-face.
    """

    __slots__ = ("ring_a", "ring_b", "distance", "angle", "geometry",
                 "offset")

    def __init__(self, ring_a, ring_b, distance, angle, geometry, offset):
        self.ring_a = ring_a
        self.ring_b = ring_b
        self.distance = float(distance)
        self.angle = float(angle)
        self.geometry = geometry
        self.offset = float(offset)

    @property
    def res_a(self):
        return self.ring_a.residue

    @property
    def res_b(self):
        return self.ring_b.residue

    @property
    def midpoint(self):
        return tuple((a + b) / 2.0 for a, b in zip(
            self.ring_a.centroid, self.ring_b.centroid))

    @property
    def strength(self):
        if self.distance <= 4.5:
            return "strong"
        if self.distance <= 5.0:
            return "moderate"
        return "weak"

    def __repr__(self):
        return "pi-pi(%s-%s, %.2f A, %s)" % (
            self.ring_a.label, self.ring_b.label, self.distance,
            self.geometry)


class HydrophobicContact(object):
    """One residue-pair of hydrophobic side-chain contacts."""
    __slots__ = ("res_a", "res_b", "count", "min_distance", "midpoint",
                 "atom_a", "atom_b")

    def __init__(self, res_a, res_b, count, min_distance, midpoint,
                 atom_a=None, atom_b=None):
        self.res_a = res_a
        self.res_b = res_b
        self.count = int(count)
        self.min_distance = float(min_distance)
        self.midpoint = tuple(midpoint)
        self.atom_a = atom_a
        self.atom_b = atom_b

    def __repr__(self):
        return "hydrophobic(%s-%s, %d contacts, %.2f A)" % (
            self.res_a.resi, self.res_b.resi, self.count, self.min_distance)


class AnalysisResult(object):
    """Everything the PyMOL layer needs to draw and export the analysis."""

    def __init__(self, obj_a, obj_b, options, atoms_a, atoms_b,
                 iface_a, iface_b, hbonds, salt_bridges,
                 hydrophobic_contacts, hydrophobic_atoms_a,
                 hydrophobic_atoms_b, warnings, stats, pi_stacks=None):
        self.obj_a = obj_a
        self.obj_b = obj_b
        self.options = options
        self.atoms_a = atoms_a
        self.atoms_b = atoms_b
        self.iface_a = iface_a
        self.iface_b = iface_b
        self.hbonds = hbonds
        self.salt_bridges = salt_bridges
        self.hydrophobic_contacts = hydrophobic_contacts
        self.hydrophobic_atoms_a = hydrophobic_atoms_a
        self.hydrophobic_atoms_b = hydrophobic_atoms_b
        self.pi_stacks = pi_stacks or []
        self.warnings = warnings
        self.stats = stats
        self.export_paths = {}

    @property
    def total_interactions(self):
        return (len(self.hbonds) + len(self.salt_bridges) +
                len(self.hydrophobic_contacts) + len(self.pi_stacks))

    def residue_lookup(self, which):
        atoms = self.atoms_a if which == "A" else self.atoms_b
        out = {}
        for atom in atoms:
            out.setdefault(atom.residue, atom)
        return out


# ---------------------------------------------------------------------------
# Public entry point
# ---------------------------------------------------------------------------
def analyze(atoms_a, atoms_b, options=None, obj_a="A", obj_b="B"):
    """Run the full interaction analysis on two atom lists.

    ``atoms_a`` / ``atoms_b`` are sequences of :class:`AtomRecord`.  The
    function raises :class:`AnalysisError` with an actionable Chinese message
    when the input cannot be analysed, and otherwise always returns a result
    (possibly with zero interactions).
    """
    options = options or AnalysisOptions()
    warnings = []

    a = _prepare(atoms_a, "对象 A (%s)" % obj_a, warnings)
    b = _prepare(atoms_b, "对象 B (%s)" % obj_b, warnings)

    max_cutoff = max(
        options.interface_cutoff,
        options.salt_cutoff if options.find_salt else 0.0,
        options.hydrophobic_cutoff if options.find_hydrophobic else 0.0,
        options.pi_cutoff if options.find_pi else 0.0,
        options.cutoff if options.find_hbonds else 0.0,
    )
    pairs = _contact_pairs(a, b, max_cutoff)

    iface_a = set()
    iface_b = set()
    near_a = set()
    near_b = set()
    for i, j, dist in pairs:
        near_a.add(i)
        near_b.add(j)
        if dist <= options.interface_cutoff:
            iface_a.add(a[i].residue)
            iface_b.add(b[j].residue)

    if not iface_a or not iface_b:
        warnings.append(
            "在 %.2f A 内未发现两分子之间的任何原子接触，因此没有界面残基。"
            % options.interface_cutoff)

    _warn_if_no_ca(a, b, near_a, near_b, warnings)

    hbonds = []
    if options.find_hbonds:
        hbonds = _find_hbonds(a, b, pairs, options, warnings)

    salt_bridges = []
    if options.find_salt:
        salt_bridges = _find_salt_bridges(a, b, pairs, options, warnings)

    hydrophobic_contacts = []
    hydrophobic_atoms_a = set()
    hydrophobic_atoms_b = set()
    if options.find_hydrophobic:
        (hydrophobic_contacts, hydrophobic_atoms_a,
         hydrophobic_atoms_b) = _find_hydrophobic(
            a, b, pairs, options, warnings)

    pi_stacks = []
    if options.find_pi:
        pi_stacks = _find_pi_stacks(a, b, options, warnings)

    hbonds.sort(key=_interaction_sort_key)
    salt_bridges.sort(key=_interaction_sort_key)
    hydrophobic_contacts.sort(
        key=lambda c: (_residue_sort_key(c.res_a), _residue_sort_key(c.res_b)))
    pi_stacks.sort(key=lambda s: (s.distance, _residue_sort_key(s.res_a),
                                  _residue_sort_key(s.res_b)))

    stats = {
        "atoms_a": len(a),
        "atoms_b": len(b),
        "atom_pairs_within": len(pairs),
        "max_cutoff": max_cutoff,
        "iface_atoms_a": sum(1 for at in a if at.residue in iface_a),
        "iface_atoms_b": sum(1 for at in b if at.residue in iface_b),
        "hydrophobic_atoms_a": len(hydrophobic_atoms_a),
        "hydrophobic_atoms_b": len(hydrophobic_atoms_b),
        "pi_stacks": len(pi_stacks),
    }

    return AnalysisResult(
        obj_a=obj_a,
        obj_b=obj_b,
        options=options,
        atoms_a=a,
        atoms_b=b,
        iface_a=_sorted_residues(iface_a),
        iface_b=_sorted_residues(iface_b),
        hbonds=hbonds,
        salt_bridges=salt_bridges,
        hydrophobic_contacts=hydrophobic_contacts,
        hydrophobic_atoms_a=hydrophobic_atoms_a,
        hydrophobic_atoms_b=hydrophobic_atoms_b,
        warnings=warnings,
        stats=stats,
        pi_stacks=pi_stacks,
    )


# ---------------------------------------------------------------------------
# Input cleaning
# ---------------------------------------------------------------------------
def _prepare(atoms, label, warnings):
    if not atoms:
        raise AnalysisError("%s 不包含任何原子。" % label)

    clean = []
    missing_residue = 0
    unknown_element = 0
    bad_coord = 0
    for atom in atoms:
        if not all(math.isfinite(v) for v in (atom.x, atom.y, atom.z)):
            bad_coord += 1
            continue
        if not atom.resn or not atom.resi:
            missing_residue += 1
            continue
        if not atom.element:
            inferred = _infer_element(atom.name)
            if inferred:
                atom.element = inferred
            else:
                unknown_element += 1
        clean.append(atom)

    if not clean:
        reasons = []
        if missing_residue:
            reasons.append("%d 个原子缺少残基名或残基编号" % missing_residue)
        if bad_coord:
            reasons.append("%d 个原子坐标无效" % bad_coord)
        detail = "；".join(reasons) if reasons else "没有有效原子"
        raise AnalysisError(
            "%s 无法分析：%s。请确认输入是包含残基/原子信息的分子对象。"
            % (label, detail))

    if missing_residue:
        warnings.append(
            "%s 中有 %d 个原子缺少残基标识（resn/resi），已跳过这些原子。"
            % (label, missing_residue))
    if bad_coord:
        warnings.append(
            "%s 中有 %d 个原子坐标无效，已跳过。" % (label, bad_coord))
    if unknown_element:
        warnings.append(
            "%s 中有 %d 个原子无法推断元素，界面与疏水判定可能偏少。"
            % (label, unknown_element))
    return clean


def _infer_element(atom_name):
    # PDB atom names are right-justified; strip digits and take the first
    # alphabetic character.  Two-letter elements/ions are handled explicitly
    # because their first letter alone would be misleading (ZN -> Z).
    name = re.sub(r"[^A-Za-z]", "", atom_name or "").upper()
    if not name:
        return ""
    two_letter = {
        "ZN": "ZN", "MG": "MG", "NA": "NA", "CL": "CL", "FE": "FE",
        "MN": "MN", "CU": "CU", "CO": "CO", "NI": "NI", "CD": "CD",
        "BR": "BR", "SE": "SE", "LI": "LI", "CS": "CS", "SR": "SR",
        "BA": "BA", "CA": "CA", "HG": "HG", "AL": "AL",
    }
    if name in two_letter and name not in ("CA", "CD", "CO", "CS"):
        return two_letter[name]
    if name[0] in ("C", "N", "O", "S", "H", "P", "F", "I", "B", "K"):
        return name[0]
    return ""


def _warn_if_no_ca(a, b, near_a, near_b, warnings):
    """Warn only for protein-like sides that lack a near CA atom."""
    if not near_a and not near_b:
        # No interface at all: the "no interaction" message already explains it.
        return
    for atoms, near, label in ((a, near_a, "对象 A"), (b, near_b, "对象 B")):
        protein_atoms = [at for at in atoms if at.resclass == "protein"]
        if not protein_atoms:
            # Nucleic acids, ligands, water and ions legitimately have no CA.
            continue
        ca_indices = [i for i, at in enumerate(atoms) if at.name == "CA"]
        if not ca_indices:
            warnings.append(
                "%s 含蛋白残基但没有 CA 原子；界面与互作计算仍会执行，"
                "但结果显示可能不完整。" % label)
            continue
        if not any(i in near for i in ca_indices):
            warnings.append(
                "%s 的蛋白部分在界面范围内没有 CA 原子靠近另一分子，"
                "可能存在链 ID 冲突或输入对象并非蛋白。" % label)


# ---------------------------------------------------------------------------
# Neighbour search
# ---------------------------------------------------------------------------
def _contact_pairs(a, b, cutoff):
    """Return ``[(i, j, distance), ...]`` for all atom pairs within cutoff.

    A uniform grid keeps this O(N) for large complexes.  Cell size equals the
    cutoff, so checking the 27 neighbouring cells is sufficient.
    """
    if not a or not b or cutoff <= 0:
        return []
    cell = float(cutoff)
    grid = {}
    for j, atom in enumerate(b):
        key = (int(math.floor(atom.x / cell)),
               int(math.floor(atom.y / cell)),
               int(math.floor(atom.z / cell)))
        grid.setdefault(key, []).append(j)

    cutoff2 = cell * cell
    pairs = []
    for i, atom in enumerate(a):
        ix = int(math.floor(atom.x / cell))
        iy = int(math.floor(atom.y / cell))
        iz = int(math.floor(atom.z / cell))
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    bucket = grid.get((ix + dx, iy + dy, iz + dz))
                    if not bucket:
                        continue
                    for j in bucket:
                        other = b[j]
                        ddx = atom.x - other.x
                        ddy = atom.y - other.y
                        ddz = atom.z - other.z
                        d2 = ddx * ddx + ddy * ddy + ddz * ddz
                        if d2 <= cutoff2:
                            pairs.append((i, j, math.sqrt(d2)))
    return pairs


# ---------------------------------------------------------------------------
# Hydrogen bonds
# ---------------------------------------------------------------------------
def _find_hbonds(a, b, pairs, options, warnings):
    hydrogens_a = _hydrogen_map(a)
    hydrogens_b = _hydrogen_map(b)
    heavy_a = _heavy_neighbors(a)
    heavy_b = _heavy_neighbors(b)

    has_h_a = any(at.element == "H" for at in a)
    has_h_b = any(at.element == "H" for at in b)
    if not has_h_a or not has_h_b:
        warnings.append(
            "输入结构缺少氢原子，氢键按重原子距离与 X-D...A 角度判定"
            "（未做质子化/氢原子优化）。")
    if any(at.resclass == "ion" for at in a + b):
        warnings.append(
            "单原子离子不参与氢键判定；离子界面残基仍会标注，"
            "离子电荷对仅在开启盐桥时参与判定。")

    result = []
    for i, j, dist in pairs:
        if dist > options.cutoff:
            continue
        atom_a = a[i]
        atom_b = b[j]
        if atom_a.resclass == "ion" or atom_b.resclass == "ion":
            continue
        if not (_is_polar(atom_a) and _is_polar(atom_b)):
            continue
        geometry = _hbond_geometry(
            atom_a, atom_b,
            hydrogens_a, heavy_a, hydrogens_b, heavy_b, options)
        if geometry is None:
            continue
        mode, angle = geometry
        result.append(Interaction(
            atom_a, atom_b, dist, angle, mode, kind="hbond"))
    return result


def _hbond_geometry(x, y, hx, nx, hy, ny, options):
    """Try both donor/acceptor directions and return the best geometry."""
    candidates = []
    for donor, acceptor, hydrogens, heavy in (
            (x, y, hx, nx), (y, x, hy, ny)):
        has_h = bool(hydrogens.get(donor.key))
        if not (_is_donor(donor, has_h) and _is_acceptor(acceptor)):
            continue
        # N...N contacts are usually low-barrier / ambiguous; exclude them so
        # a 5 A cutoff does not flood the scene with dubious N-N contacts.
        if donor.element == "N" and acceptor.element == "N":
            continue
        geom = _geometry_for(donor, acceptor, hydrogens, heavy, options)
        if geom is not None:
            candidates.append(geom)
    if not candidates:
        return None
    # Prefer explicit D-H...A geometry, then the largest angle.
    candidates.sort(key=lambda item: (item[0] != "H-angle",
                                      -(item[1] if item[1] is not None else 0)))
    return candidates[0]


def _geometry_for(donor, acceptor, hydrogens, heavy_neighbors, options):
    key = donor.key
    attached_h = hydrogens.get(key, [])
    if attached_h:
        best = None
        for hydrogen in attached_h:
            angle = _angle_deg(hydrogen.coord, donor.coord, acceptor.coord)
            if best is None or angle > best:
                best = angle
        if best is not None and best >= options.hbond_min_angle:
            return ("H-angle", best)
        return None

    neighbors = heavy_neighbors.get(key, [])
    if neighbors:
        best = None
        for neighbor in neighbors:
            angle = _angle_deg(neighbor.coord, donor.coord, acceptor.coord)
            if best is None or angle > best:
                best = angle
        if best is not None and best >= options.hbond_heavy_min_angle:
            return ("heavy-angle", best)
        return None

    # Single-atom ions / unusual residues: distance-only, flagged.
    return ("distance-only", None)


def _hydrogen_map(atoms):
    """Map heavy atom (obj, id) -> attached hydrogens (within 1.35 A)."""
    by_residue = {}
    for atom in atoms:
        if atom.element != "H":
            by_residue.setdefault(atom.residue, []).append(atom)
    out = {}
    for hydrogen in atoms:
        if hydrogen.element != "H":
            continue
        best = None
        for heavy in by_residue.get(hydrogen.residue, ()):
            d2 = _dist2(hydrogen, heavy)
            if d2 <= HYDROGEN_MAX_BOND * HYDROGEN_MAX_BOND:
                if best is None or d2 < best[0]:
                    best = (d2, heavy)
        if best is not None:
            out.setdefault(best[1].key, []).append(hydrogen)
    return out


def _heavy_neighbors(atoms):
    """Map heavy atom (obj, id) -> heavy atoms within 2.2 A in same residue."""
    by_residue = {}
    for atom in atoms:
        if atom.element != "H":
            by_residue.setdefault(atom.residue, []).append(atom)
    out = {}
    for atom in atoms:
        if atom.element == "H":
            continue
        for other in by_residue.get(atom.residue, ()):
            if other is atom or other.element == "H":
                continue
            if _dist2(atom, other) <= HEAVY_NEIGHBOR_MAX * HEAVY_NEIGHBOR_MAX:
                out.setdefault(atom.key, []).append(other)
    return out


def _is_donor(atom, has_hydrogen=False):
    element = atom.element
    resclass = atom.resclass
    if resclass == "ion":
        return False
    if resclass == "water":
        # A water oxygen can donate only when its hydrogens are explicit.
        return bool(has_hydrogen and element == "O")
    if resclass == "protein":
        if element == "N":
            if atom.name == "N":
                return atom.resn != "PRO"
            return atom.name in PROTEIN_N_DONORS.get(atom.resn, ())
        if element == "O":
            return atom.name in PROTEIN_O_DONORS.get(atom.resn, ())
        if element == "S":
            return atom.name in PROTEIN_S_DONORS.get(atom.resn, ())
        return False
    if resclass == "nucleic":
        if element == "N":
            return atom.name in NUCLEIC_DONORS.get(atom.resn, ())
        if element == "O":
            # Sugar hydroxyls (notably RNA O2') and terminal O3' can donate.
            return bool(has_hydrogen and atom.name in NUCLEIC_SUGAR_OXYGENS)
        return False
    # Ligand / other: generic chemistry.  N is treated as a donor; O/S only
    # when an explicit hydrogen is attached, which avoids charging every
    # carbonyl or ether oxygen as a donor.
    if element == "N":
        return True
    if element in ("O", "S"):
        return bool(has_hydrogen)
    return False


def _is_acceptor(atom):
    element = atom.element
    resclass = atom.resclass
    if resclass == "ion":
        return False
    if resclass == "water":
        return element == "O"
    if resclass == "protein":
        if element == "O":
            return True
        if element == "N":
            return atom.name in PROTEIN_N_ACCEPTORS.get(atom.resn, ())
        if element == "S":
            return atom.name in PROTEIN_S_ACCEPTORS.get(atom.resn, ())
        return False
    if resclass == "nucleic":
        if element == "O":
            # Phosphate, sugar and base oxygens are all acceptors.
            return True
        if element == "N":
            return atom.name in NUCLEIC_ACCEPTORS.get(atom.resn, ())
        return False
    # Ligand / other.
    return element in ("N", "O", "S")


def _is_polar(atom):
    return atom.element in ("N", "O", "S")


# ---------------------------------------------------------------------------
# π–π stacking
# ---------------------------------------------------------------------------
def _find_pi_stacks(a, b, options, warnings):
    """Return one centroid/angle-filtered π–π stack per aromatic residue pair.

    Ring centroids are used instead of atom–atom distances because a stacked
    pair can be far apart atom-wise while the ring planes are still parallel.
    The function is deliberately conservative: only named, planar rings from
    Phe/Tyr/Trp/His and nucleic-acid bases are considered.  Ligand aromatic
    rings are not guessed from PDB connectivity (bond orders are usually
    absent), which is stated in the warning when no rings are found.
    """
    rings_a = _build_aromatic_rings(a, options, "对象 A", warnings)
    rings_b = _build_aromatic_rings(b, options, "对象 B", warnings)
    if not rings_a or not rings_b:
        warnings.append(
            "π–π 分析已开启，但%s 未识别到可用芳香环；支持 Phe/Tyr/Trp/His "
            "与核酸碱基，配体芳香环不做几何猜测。"
            % ("两侧" if not rings_a and not rings_b else
               ("对象 A" if not rings_a else "对象 B")))
        return []

    best = {}
    for ring_a in rings_a:
        for ring_b in rings_b:
            distance = _distance_points(
                ring_a.centroid, ring_b.centroid)
            if distance < PI_MIN_DISTANCE or distance > options.pi_cutoff:
                continue
            angle = _normal_angle(ring_a.normal, ring_b.normal)
            offset = _lateral_offset(ring_a, ring_b)
            if angle <= options.pi_parallel_angle:
                if offset > options.pi_max_offset:
                    continue
                geometry = "parallel"
            elif angle >= options.pi_t_angle:
                geometry = "t-shaped"
            else:
                # 30–60° is neither a clean parallel nor a clean T-shaped
                # arrangement; reporting it would overstate the geometry.
                continue

            key = (ring_a.residue, ring_b.residue)
            candidate = PiStack(
                ring_a, ring_b, distance, angle, geometry, offset)
            old = best.get(key)
            if old is None or candidate.distance < old.distance:
                best[key] = candidate

    return sorted(best.values(),
                  key=lambda s: (s.distance, _residue_sort_key(s.res_a),
                                 _residue_sort_key(s.res_b)))


def _build_aromatic_rings(atoms, options, label, warnings):
    by_residue = {}
    for atom in atoms:
        if atom.resclass not in ("protein", "nucleic"):
            continue
        by_residue.setdefault(atom.residue, {})[atom.name] = atom

    rings = []
    skipped = 0
    for residue, named in by_residue.items():
        templates = _ring_templates(residue)
        for index, names in enumerate(templates, 1):
            picked = []
            for name in names:
                atom = named.get(name)
                if atom is None:
                    picked = []
                    skipped += 1
                    break
                picked.append(atom)
            if not picked:
                continue
            fit = _fit_ring(picked)
            if fit is None:
                skipped += 1
                continue
            centroid, normal, planarity = fit
            if planarity > options.pi_planarity:
                skipped += 1
                continue
            suffix = "" if len(templates) == 1 else ":%d" % index
            label_text = "%s%s%s%s" % (
                residue.resn, residue.resi, residue.ins_code, suffix)
            rings.append(Ring(residue, label_text, picked, centroid,
                              normal, planarity))
    if skipped:
        warnings.append(
            "%s 中有 %d 个芳香环因缺少原子或明显非平面被跳过。"
            % (label, skipped))
    return rings


def _ring_templates(residue):
    if residue.resn in PI_RING_TEMPLATES:
        return PI_RING_TEMPLATES[residue.resn]
    if residue.resn in NUCLEIC_PURINES:
        return NUCLEIC_PURINE_RINGS
    if residue.resn in NUCLEIC_PYRIMIDINES:
        return NUCLEIC_PYRIMIDINE_RINGS
    return ()


def _fit_ring(atoms):
    """Return (centroid, unit normal, max plane deviation) for a ring."""
    coords = [atom.coord for atom in atoms]
    count = float(len(coords))
    cx = sum(c[0] for c in coords) / count
    cy = sum(c[1] for c in coords) / count
    cz = sum(c[2] for c in coords) / count
    # Newell's method is robust for a planar polygon whose atom order follows
    # the ring connectivity.
    nx = ny = nz = 0.0
    for index, (x1, y1, z1) in enumerate(coords):
        x2, y2, z2 = coords[(index + 1) % len(coords)]
        nx += (y1 - y2) * (z1 + z2)
        ny += (z1 - z2) * (x1 + x2)
        nz += (x1 - x2) * (y1 + y2)
    length = math.sqrt(nx * nx + ny * ny + nz * nz)
    if length < 1e-8:
        return None
    normal = (nx / length, ny / length, nz / length)
    deviations = [
        abs((x - cx) * normal[0] + (y - cy) * normal[1] +
            (z - cz) * normal[2])
        for x, y, z in coords
    ]
    return (cx, cy, cz), normal, max(deviations)


def _normal_angle(normal_a, normal_b):
    dot = abs(sum(a * b for a, b in zip(normal_a, normal_b)))
    dot = max(-1.0, min(1.0, dot))
    return math.degrees(math.acos(dot))


def _lateral_offset(ring_a, ring_b):
    """Projected centroid offset in the plane of ring A."""
    if ring_a.normal is None:
        return 0.0
    vx = ring_b.centroid[0] - ring_a.centroid[0]
    vy = ring_b.centroid[1] - ring_a.centroid[1]
    vz = ring_b.centroid[2] - ring_a.centroid[2]
    along = vx * ring_a.normal[0] + vy * ring_a.normal[1] + vz * ring_a.normal[2]
    lx = vx - along * ring_a.normal[0]
    ly = vy - along * ring_a.normal[1]
    lz = vz - along * ring_a.normal[2]
    return math.sqrt(lx * lx + ly * ly + lz * lz)


def _distance_points(point_a, point_b):
    return math.sqrt(sum((a - b) ** 2 for a, b in zip(point_a, point_b)))


# ---------------------------------------------------------------------------
# Salt bridges
# ---------------------------------------------------------------------------
def _find_salt_bridges(a, b, pairs, options, warnings):
    term_n_a, term_o_a = _terminal_ids(a)
    term_n_b, term_o_b = _terminal_ids(b)
    # One line per residue pair: a Lys/Arg pair can otherwise create 4 atom
    # pairs against an Asp/Glu, producing repeated, visually identical lines.
    best = {}
    used_ligand_heuristic = False
    for i, j, dist in pairs:
        if dist > options.salt_cutoff:
            continue
        atom_a = a[i]
        atom_b = b[j]
        charge_a = _charge(atom_a, term_n_a, term_o_a)
        charge_b = _charge(atom_b, term_n_b, term_o_b)
        if charge_a and charge_b and charge_a * charge_b < 0:
            key = (atom_a.residue, atom_b.residue)
            old = best.get(key)
            if old is None or dist < old[0]:
                best[key] = (dist, atom_a, atom_b)
            if (atom_a.resclass == "ligand" or atom_b.resclass == "ligand"):
                used_ligand_heuristic = True
    result = [Interaction(atom_a, atom_b, dist, None, "charged-groups",
                          kind="salt")
              for dist, atom_a, atom_b in best.values()]
    if result and not any(at.element == "H" for at in a + b):
        warnings.append(
            "未提供氢原子，盐桥按带电基团距离判定，未区分质子化状态。")
    if result and used_ligand_heuristic:
        warnings.append(
            "配体盐桥按常见羧酸/磷酸氧原子名推断电荷，未读取形式电荷；"
            "请结合配体化学环境核对。")
    return result


def _charge(atom, terminal_n, terminal_o):
    key = atom.key
    resclass = atom.resclass
    if resclass == "ion":
        return ION_CHARGES.get(atom.resn, 0)
    if resclass == "nucleic":
        # Phosphate oxygens carry the negative charge; the P atom itself does
        # not represent a separate charge centre for this distance test.
        return -1 if atom.name in NUCLEIC_PHOSPHATE_OXYGENS else 0
    if resclass == "ligand":
        if atom.element == "O" and atom.name in LIGAND_NEGATIVE_OXYGENS:
            return -1
        return 0
    if atom.name in POSITIVE_ATOMS.get(atom.resn, ()):
        return 1
    if atom.name in NEGATIVE_ATOMS.get(atom.resn, ()):
        return -1
    if key in terminal_n:
        return 1
    if key in terminal_o:
        return -1
    return 0


def _terminal_ids(atoms):
    """Return (N-terminal N ids, C-terminal OXT ids) per protein chain."""
    by_chain = {}
    for atom in atoms:
        if atom.resclass != "protein":
            continue
        by_chain.setdefault(atom.chain, []).append(atom)
    terminal_n = set()
    terminal_o = set()
    for chain_atoms in by_chain.values():
        residue_order = {}
        for atom in chain_atoms:
            old = residue_order.get(atom.residue)
            if old is None or atom.order < old:
                residue_order[atom.residue] = atom.order
        if not residue_order:
            continue
        first = min(residue_order.items(), key=lambda item: item[1])[0]
        for atom in chain_atoms:
            if atom.residue == first and atom.name == "N":
                terminal_n.add(atom.key)
            if atom.name == "OXT":
                terminal_o.add(atom.key)
    return terminal_n, terminal_o


# ---------------------------------------------------------------------------
# Hydrophobic contacts
# ---------------------------------------------------------------------------
def _find_hydrophobic(a, b, pairs, options, warnings):
    groups = {}
    atoms_a = set()
    atoms_b = set()
    for i, j, dist in pairs:
        if dist > options.hydrophobic_cutoff:
            continue
        atom_a = a[i]
        atom_b = b[j]
        if not (_is_hydrophobic_atom(atom_a) and _is_hydrophobic_atom(atom_b)):
            continue
        key = (atom_a.residue, atom_b.residue)
        mid = ((atom_a.x + atom_b.x) / 2.0,
               (atom_a.y + atom_b.y) / 2.0,
               (atom_a.z + atom_b.z) / 2.0)
        entry = groups.get(key)
        if entry is None:
            groups[key] = [1, dist, mid, atom_a, atom_b]
        else:
            entry[0] += 1
            if dist < entry[1]:
                entry[1] = dist
                entry[2] = mid
                entry[3] = atom_a
                entry[4] = atom_b
        atoms_a.add(atom_a.key)
        atoms_b.add(atom_b.key)
    contacts = [HydrophobicContact(key[0], key[1], value[0], value[1],
                                  value[2], value[3], value[4])
                for key, value in groups.items()]
    return contacts, atoms_a, atoms_b


def _is_hydrophobic_atom(atom):
    if atom.element != "C":
        return False
    resclass = atom.resclass
    if resclass in ("water", "ion"):
        return False
    if resclass == "protein":
        return (atom.resn in HYDROPHOBIC_RESIDUES
                and atom.name in HYDROPHOBIC_ATOM_NAMES)
    # Nucleic-acid and ligand carbons: the optional hydrophobic layer counts
    # carbon-carbon contacts.  This is intentionally permissive because the
    # plugin has no bond/charge perception.
    return True


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def _dist2(a, b):
    dx = a.x - b.x
    dy = a.y - b.y
    dz = a.z - b.z
    return dx * dx + dy * dy + dz * dz


def _angle_deg(vertex, point1, point2):
    v1 = (point1[0] - vertex[0], point1[1] - vertex[1],
          point1[2] - vertex[2])
    v2 = (point2[0] - vertex[0], point2[1] - vertex[1],
          point2[2] - vertex[2])
    n1 = math.sqrt(sum(v * v for v in v1))
    n2 = math.sqrt(sum(v * v for v in v2))
    if n1 == 0 or n2 == 0:
        return 0.0
    cosine = sum(x * y for x, y in zip(v1, v2)) / (n1 * n2)
    cosine = max(-1.0, min(1.0, cosine))
    return math.degrees(math.acos(cosine))


def _residue_sort_key(residue):
    return (residue.chain or "", residue.resv, residue.resi, residue.ins_code)


def _sorted_residues(residues):
    return sorted(residues, key=_residue_sort_key)


def _interaction_sort_key(interaction):
    return (_residue_sort_key(interaction.a.residue),
            _residue_sort_key(interaction.b.residue),
            interaction.distance)
