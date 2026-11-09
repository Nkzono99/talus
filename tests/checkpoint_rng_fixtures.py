"""Prepare malformed/versioned checkpoint fixtures on a compute node."""
import argparse
import shutil
from pathlib import Path

import h5py


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("source", type=Path)
parser.add_argument("directory", type=Path)
args = parser.parse_args()
args.directory.mkdir(parents=True, exist_ok=False)
for name in ("legacy", "bad_algorithm", "bad_shape"):
    path = args.directory / f"{name}.h5"
    shutil.copyfile(args.source, path)
    with h5py.File(path, "r+") as f:
        assert f["run/schema_step_flags"][0] == 2
        if name == "legacy":
            # Synthetic v1 shape, only to test explicit rejection / mesh reuse.
            # These words are deliberately never interpreted as SplitMix state.
            f["run/schema_step_flags"][0] = 1
            del f["configuration/random_algorithm"]
        elif name == "bad_algorithm":
            f["configuration/random_algorithm"][0] = ord("?")
        if name != "bad_algorithm":
            words = f["particles/random_state"][:, 0]
            del f["particles/random_state"]
            f.create_dataset("particles/random_state", data=words, dtype="<u8")
