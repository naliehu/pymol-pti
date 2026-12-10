# -*- coding: utf-8 -*-
"""Thin loader for users who do not want to install through the plugin manager.

Usage from the PyMOL command line::

    run C:/path/to/pymol-pti/pti_plugin.py

The intended installation is the ZIP package (see README); this file simply
registers the package when it sits next to ``pymol_pti``.
"""

import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

from pymol_pti import __init_plugin__  # noqa: E402

__init_plugin__()
