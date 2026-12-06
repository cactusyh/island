"""Load native engines from the pinned J155 environment after base RDKit."""

import runpy
import site
import sys

import rdkit

assert rdkit.__version__ == "2026.03.6"
site.addsitedir("/tmp/island-j155/clean-env/lib/python3.11/site-packages")
sys.argv = sys.argv[1:]
runpy.run_path(sys.argv[0], run_name="__main__")
