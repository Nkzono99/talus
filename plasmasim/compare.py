"""ID-ordered physical state comparison, with exact discrete/RNG comparisons."""
from __future__ import annotations

import math
import numpy as np

from .facade import Run, State, open


def _state(value):
    obj = value if isinstance(value, (Run, State)) else open(value)
    if isinstance(obj, Run):
        if not obj.states:
            raise ValueError(f"No HDF5 states in {obj.paths}")
        return obj.states[-1]
    return obj


def compare(reference, candidate, *, atol=1e-9, rtol=1e-8, particles=True):
    """Compare latest states for Runs, or the supplied States.

    Integer IDs, RNG, counters, flags and byte strings are exact. Floats satisfy
    abs(candidate-reference) <= atol + rtol*abs(reference), and must be finite.
    Partition ownership, synthetic visualization connectivity and MPI migration
    counts are excluded. Reads one dataset at a time; ID sort arrays are retained.
    Full particle comparison is intentional and is not a subsampled comparison.
    """
    if not all(math.isfinite(x) and x >= 0 for x in (atol, rtol)):
        raise ValueError("atol and rtol must be finite and nonnegative")
    a, b = _state(reference), _state(candidate)
    result = dict(reference=str(a.path), candidate=str(b.path), atol=atol, rtol=rtol,
                  passed=True, compared=0, maximum_errors={}, differences=[],
                  particles=particles,
                  exact="integer IDs, RNG, counters, flags and configuration bytes",
                  excluded=["partition", "visualization connectivity", "MPI migration count"])
    ia, ib = a._reader.comparison_items(particles), b._reader.comparison_items(particles)
    xa, xb = next(ia, None), next(ib, None)
    try:
        while xa is not None or xb is not None:
            if xb is None or (xa is not None and xa[0] < xb[0]):
                result["differences"].append({"dataset": xa[0], "reason": "missing in candidate"})
                xa = next(ia, None)
                continue
            if xa is None or xb[0] < xa[0]:
                result["differences"].append({"dataset": xb[0], "reason": "missing in reference"})
                xb = next(ib, None)
                continue
            name, x = xa
            y = xb[1]
            result["compared"] += 1
            reason = None
            if x.shape != y.shape:
                reason = f"shape {x.shape} != {y.shape}"
            elif x.dtype.kind != y.dtype.kind:
                reason = f"dtype kind {x.dtype} != {y.dtype}"
            elif x.dtype.kind in "biuSU":
                if not np.array_equal(x, y):
                    reason = "exact discrete state differs"
            else:
                if not np.all(np.isfinite(x)) or not np.all(np.isfinite(y)):
                    reason = "nonfinite floating state"
                else:
                    error = np.abs(y - x)
                    maximum = float(error.max(initial=0))
                    result["maximum_errors"][name] = maximum
                    if np.any(error > atol + rtol * np.abs(x)):
                        reason = f"maximum absolute error {maximum:.17g} exceeds tolerance"
            if reason:
                result["differences"].append({"dataset": name, "reason": reason})
            xa, xb = next(ia, None), next(ib, None)
    finally:
        ia.close()
        ib.close()
    result["passed"] = not result["differences"]
    return result
