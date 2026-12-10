#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Install the PTI package into PyMOL's startup plugin directory.

Recommended: run with the Python bundled with PyMOL, so the installer can
discover the exact startup directory of that PyMOL installation:

    "C:\\Users\\<you>\\PyMOL\\python.exe" install.py

Otherwise pass the startup directory explicitly:

    python install.py --dir "C:\\...\\pmg_tk\\startup"

PyMOL >= 2.4 imports every sub-directory containing ``__init__.py`` that is on
the plugin startup path at launch.  The official GUI route is equally valid:
Plugin > Plugin Manager > Install New Plugin > choose the ZIP archive.
When run with PyMOL's bundled Python, this script auto-detects that
installation's writable ``pmg_tk/startup`` directory.
"""

import argparse
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PACKAGE = os.path.join(HERE, "pymol_pti")


def pymol_startup_dir():
    """Return the startup package directory of the running PyMOL, if found."""
    try:
        import pmg_tk
    except ImportError:
        return None
    candidate = os.path.join(os.path.dirname(os.path.abspath(pmg_tk.__file__)),
                             "startup")
    return candidate if os.path.isdir(candidate) else None


def default_plugin_dir():
    detected = pymol_startup_dir()
    if detected:
        return detected

    if os.name == "nt":
        appdata = os.environ.get("APPDATA")
        if not appdata:
            raise RuntimeError("APPDATA is not defined; pass --dir explicitly")
        return os.path.join(appdata, "pymol", "startup")
    return os.path.expanduser("~/.pymol/startup")


def main():
    parser = argparse.ArgumentParser(
        description="Install Protein Interface Analysis (PTI) into PyMOL")
    parser.add_argument(
        "--dir", default=None,
        help="PyMOL startup/plugin directory (default: auto-detect)")
    parser.add_argument(
        "--force", action="store_true",
        help="replace an existing pymol_pti installation")
    parser.add_argument(
        "--dry-run", action="store_true",
        help="print the destination but do not copy files")
    parser.add_argument(
        "--uninstall", action="store_true",
        help="remove an existing pymol_pti installation")
    args = parser.parse_args()

    target_dir = os.path.abspath(args.dir or default_plugin_dir())
    destination = os.path.join(target_dir, "pymol_pti")
    auto_detected = pymol_startup_dir() is not None and args.dir is None

    print("PTI source : %s" % PACKAGE)
    print("PTI target : %s" % destination)
    if not auto_detected:
        print("NOTE: if PyMOL does not show the plugin after restart, add this")
        print("      directory in Plugin > Plugin Manager > Startup path.")
    print("")

    if args.uninstall:
        if not os.path.exists(destination):
            print("Nothing to uninstall at %s" % destination)
            return 0
        if os.path.isdir(destination):
            shutil.rmtree(destination)
        else:
            os.remove(destination)
        print("Uninstalled pymol_pti. Restart PyMOL to finish.")
        return 0

    if not os.path.isfile(os.path.join(PACKAGE, "__init__.py")):
        print("ERROR: pymol_pti package not found next to install.py")
        return 2

    print("Alternative (recommended for non-technical users):")
    print("  Plugin > Plugin Manager > Install New Plugin > select the ZIP.")
    print("")
    if args.dry_run:
        print("Dry run: no files were changed.")
        return 0

    if os.path.exists(destination):
        if not args.force:
            print("ERROR: target already exists. Re-run with --force to replace it.")
            return 1
        if os.path.isdir(destination):
            shutil.rmtree(destination)
        else:
            os.remove(destination)

    os.makedirs(target_dir, exist_ok=True)
    shutil.copytree(PACKAGE, destination,
                    ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
    print("Installed %d files." % sum(
        len(files) for _, _, files in os.walk(destination)))
    print("Next: restart PyMOL, then open "
          "Plugin > Protein Interface Analysis (PTI).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
