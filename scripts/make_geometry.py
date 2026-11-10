"""Compatibility entry point; case schema is documented in docs/cases.md."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plasmasim.meshing.make_geometry import *
from plasmasim.meshing.make_geometry import main
if __name__ == "__main__":
    main()
