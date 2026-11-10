"""Compatibility entry point; case schema is documented in docs/cases.md."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plasmasim.meshing.terrain_mesh import *
