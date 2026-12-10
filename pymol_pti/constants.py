# -*- coding: utf-8 -*-
"""Shared constants for the Protein Interaction (PTI) plugin.

All distances are in Angstrom (A).  The defaults are deliberately exposed here
so the GUI, the PyMOL commands and the headless tests always agree.
"""

PLUGIN_NAME = "Protein Interface Analysis (PTI)"
PLUGIN_VERSION = "1.2.0"
PLUGIN_MENU = "Protein Interface Analysis (PTI)"

# ---------------------------------------------------------------------------
# Distances
# ---------------------------------------------------------------------------
DEFAULT_CUTOFF = 5.0                 # H-bond cutoff requested by default
ALLOWED_CUTOFFS = (5.0, 3.0, 2.5)    # values offered by the GUI
INTERFACE_MIN_CUTOFF = 4.0           # interface residues are always at least 4 A
SALT_BRIDGE_CUTOFF = 4.0             # charged-group distance
HYDROPHOBIC_CUTOFF = 4.0             # side-chain carbon-carbon distance
MAX_CUTOFF = 12.0                    # hard safety limit for custom callers

# Geometry filters (degrees)
HBOND_MIN_ANGLE = 110.0              # D-H...A angle when hydrogens are present
HBOND_HEAVY_MIN_ANGLE = 90.0         # X-D...A angle when hydrogens are absent
HYDROGEN_MAX_BOND = 1.35             # D-H covalent bond upper bound
HEAVY_NEIGHBOR_MAX = 2.2             # X-D covalent bond upper bound

# ---------------------------------------------------------------------------
# Rendering
# ---------------------------------------------------------------------------
DEFAULT_WIDTH = 1600
DEFAULT_HEIGHT = 1200
DEFAULT_DPI = 150
RAY_WIDTH_RANGE = (400, 6000)
RAY_HEIGHT_RANGE = (400, 6000)
RAY_DPI_RANGE = (72, 600)

# Colours (PyMOL colour names)
COLOR_HBOND = "black"
COLOR_SALT = "red"
COLOR_HYDROPHOBIC = "orange"
COLOR_PI = "purple"
COLOR_INTERFACE = "salmon"
COLOR_CHAIN_A = "grey70"
COLOR_CHAIN_B = "deepteal"
COLOR_LIGAND = "brightorange"
COLOR_WATER = "marine"
COLOR_ION = "purple"
COLOR_NUCLEIC = "deepteal"

# ---------------------------------------------------------------------------
# Object / selection naming.  Every temporary object uses this prefix so a
# single pass can safely remove the previous analysis (including selections).
# ---------------------------------------------------------------------------
PREFIX = "PTI_"
SEL_A = PREFIX + "iface_A"
SEL_B = PREFIX + "iface_B"
SEL_COMPLEX = PREFIX + "complex"
SEL_HYDROPHOBIC_A = PREFIX + "hydrophobic_A"
SEL_HYDROPHOBIC_B = PREFIX + "hydrophobic_B"
GROUP_HBONDS = PREFIX + "Hbonds"
GROUP_SALT = PREFIX + "SaltBridges"
GROUP_HYDROPHOBIC = PREFIX + "Hydrophobic"
GROUP_PI = PREFIX + "PiStacks"
OBJ_HYDROPHOBIC = PREFIX + "hydrophobic_surface"

# ---------------------------------------------------------------------------
# π–π stacking
# ---------------------------------------------------------------------------
# Centroid distance, not atom–atom distance.  5.5 Å covers both parallel
# (face-to-face) and T-shaped/edge-to-face geometries; the minimum avoids
# counting two rings that are geometrically interpenetrating.
PI_CUTOFF = 5.5
PI_MIN_DISTANCE = 3.0
PI_PARALLEL_ANGLE = 30.0      # angle between ring normals
PI_T_ANGLE = 60.0             # 60–90° = edge-to-face
PI_MAX_OFFSET = 2.0           # lateral centroid offset for parallel rings
PI_PLANARITY_MAX = 0.35       # max atom deviation from the fitted plane (Å)

# Ordered ring atom names.  Order matters: it defines the polygon used for
# the Newell normal and therefore the plane orientation.
PI_RING_TEMPLATES = {
    "PHE": (("CG", "CD1", "CE1", "CZ", "CE2", "CD2"),),
    "TYR": (("CG", "CD1", "CE1", "CZ", "CE2", "CD2"),),
    "TRP": (
        ("CG", "CD1", "NE1", "CE2", "CD2"),          # pyrrole ring
        ("CD2", "CE2", "CZ2", "CH2", "CZ3", "CE3"),  # benzene ring
    ),
    "HIS": (("CG", "ND1", "CE1", "NE2", "CD2"),),
}

# Nucleic-acid base rings.  Purines have a fused 6+5 system; pyrimidines only
# the 6-membered ring.  Atom names are the standard PDB names.
NUCLEIC_PURINE_RINGS = (
    ("N1", "C2", "N3", "C4", "C5", "C6"),
    ("C4", "C5", "N7", "C8", "N9"),
)
NUCLEIC_PYRIMIDINE_RINGS = (
    ("N1", "C2", "N3", "C4", "C5", "C6"),
)
NUCLEIC_PURINES = ("A", "G", "DA", "DG", "RA", "RG", "ADE", "GUA")
NUCLEIC_PYRIMIDINES = (
    "C", "U", "T", "DC", "DT", "DU", "RC", "RU", "CYT", "THY", "URA",
)

# Guard against absurd selections for very large complexes.
MAX_DISTANCE_OBJECTS = 800

# Names of residues / atoms used by the scientific filters
POSITIVE_ATOMS = {
    "LYS": ("NZ",),
    "ARG": ("NE", "NH1", "NH2"),
    "HIS": ("ND1", "NE2"),
}
NEGATIVE_ATOMS = {
    "ASP": ("OD1", "OD2"),
    "GLU": ("OE1", "OE2"),
}
HYDROPHOBIC_RESIDUES = ("ALA", "VAL", "LEU", "ILE", "MET", "PHE", "TRP", "PRO", "TYR")
HYDROPHOBIC_ATOM_NAMES = (
    "CB", "CG", "CG1", "CG2", "CD", "CD1", "CD2",
    "CE", "CE1", "CE2", "CE3", "CZ", "CZ2", "CZ3", "CH2",
)

# ---------------------------------------------------------------------------
# Residue classes for the broadened interface types
# ---------------------------------------------------------------------------
AMINO_ACID_RESIDUES = (
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    # common modified amino acids that still behave as protein residues
    "MSE", "SEC", "PYL", "HYP", "CSO", "SEP", "TPO", "PTR",
)

NUCLEIC_RESIDUES = (
    "A", "C", "G", "U", "T",
    "DA", "DC", "DG", "DT", "DU",
    "RA", "RC", "RG", "RU",
    "ADE", "CYT", "GUA", "THY", "URA",
    "PSU", "5MC", "5MU", "1MA", "M2G", "7MG", "OMG", "OMC",
)

WATER_RESIDUES = ("HOH", "WAT", "DOD", "H2O", "TIP", "TIP3", "SOL", "OH2")

# Monatomic ions; names are residue names as written by the PDB.
ION_RESIDUES = (
    "NA", "K", "LI", "MG", "CA", "ZN", "FE", "FE2", "FE3", "MN", "CU",
    "CU1", "CO", "NI", "CD", "CS", "SR", "BA", "AL", "CL", "BR", "IOD",
    "F", "HG",
)

# Formal/typical charge used only for the optional salt-bridge layer.  Water
# and protein residues are deliberately absent.
ION_CHARGES = {
    "NA": 1, "K": 1, "LI": 1, "CS": 1, "SR": 2, "BA": 2,
    "MG": 2, "CA": 2, "ZN": 2, "FE": 2, "FE2": 2, "FE3": 3,
    "MN": 2, "CU": 2, "CU1": 2, "CO": 2, "NI": 2, "CD": 2, "HG": 2,
    "AL": 3, "CL": -1, "BR": -1, "IOD": -1, "F": -1,
}

# Protein donor/acceptor side chains beyond the backbone.  Backbone N is a
# donor for every residue except proline; backbone O is an acceptor.
PROTEIN_N_DONORS = {
    "ARG": ("NE", "NH1", "NH2"),
    "ASN": ("ND2",),
    "GLN": ("NE2",),
    "HIS": ("ND1", "NE2"),
    "LYS": ("NZ",),
    "TRP": ("NE1",),
}
PROTEIN_O_DONORS = {"SER": ("OG",), "THR": ("OG1",), "TYR": ("OH",)}
PROTEIN_N_ACCEPTORS = {"HIS": ("ND1", "NE2")}
PROTEIN_S_DONORS = {"CYS": ("SG",)}
PROTEIN_S_ACCEPTORS = {"CYS": ("SG",), "MET": ("SD",)}

# Nucleic-acid base donor/acceptor atoms.  Phosphate and sugar oxygens are
# handled separately because every nucleotide carries them.
NUCLEIC_DONORS = {
    "A": ("N6",), "DA": ("N6",), "RA": ("N6",), "ADE": ("N6",),
    "G": ("N1", "N2"), "DG": ("N1", "N2"), "RG": ("N1", "N2"),
    "GUA": ("N1", "N2"), "PSU": ("N3",),
    "C": ("N4",), "DC": ("N4",), "RC": ("N4",), "CYT": ("N4",),
    "U": ("N3",), "T": ("N3",), "DU": ("N3",), "DT": ("N3",),
    "THY": ("N3",), "URA": ("N3",), "5MU": ("N3",),
}
NUCLEIC_ACCEPTORS = {
    "A": ("N1", "N3", "N7"), "DA": ("N1", "N3", "N7"),
    "RA": ("N1", "N3", "N7"), "ADE": ("N1", "N3", "N7"),
    "G": ("O6", "N3", "N7"), "DG": ("O6", "N3", "N7"),
    "RG": ("O6", "N3", "N7"), "GUA": ("O6", "N3", "N7"),
    "C": ("O2", "N3"), "DC": ("O2", "N3"), "RC": ("O2", "N3"),
    "CYT": ("O2", "N3"),
    "U": ("O2", "O4"), "T": ("O2", "O4"), "DU": ("O2", "O4"),
    "DT": ("O2", "O4"), "THY": ("O2", "O4"), "URA": ("O2", "O4"),
}
NUCLEIC_PHOSPHATE_OXYGENS = (
    "OP1", "OP2", "O1P", "O2P", "O3P",
)
NUCLEIC_SUGAR_OXYGENS = (
    "O2'", "O2*", "O3'", "O3*", "O4'", "O4*", "O5'", "O5*",
)

# Generic ligand O atoms that are commonly carboxylate/phosphate oxygens.  A
# heuristic is unavoidable without formal charges; it only powers the optional
# salt-bridge layer and is documented as such.
LIGAND_NEGATIVE_OXYGENS = (
    "O", "O1", "O2", "O3", "OD1", "OD2", "OE1", "OE2",
    "OP1", "OP2", "O1P", "O2P", "O3P", "O1A", "O2A", "O3A",
    "O1B", "O2B", "O3B",
)

