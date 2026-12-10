# Tests

Run these from the repository root. The headless suite uses PyMOL's Python and
needs no display:

```bat
"C:\Program Files\PyMOL\python.exe" -u -m pymol -cq tests\test_headless.py
```

Set `PTI_ROOT` when the working directory is not the repository root:

```bat
set PTI_ROOT=C:\path\to\pymol-pti
```

`gui_default.py` requires a graphical PyMOL; launch it from the PyMOL console:

```pymol
run tests/gui_default.py
```

It checks the default panel state, runs analysis and exports a PNG/CSV/PSE into
`test_output/gui_default/`.

`test_plip_bridge.py` is optional and requires a PLIP environment:

```bat
set PTI_PLIP_PYTHON=%USERPROFILE%\plip-env\python.exe
```

It analyzes `testdata/1EVE.pdb` and checks the PLIP XML bridge. Without the
environment it reports that PLIP is skipped; it does not fail the native tests.
