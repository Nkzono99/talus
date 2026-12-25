"""The run of cases/leaky_ground.toml against V = -j d/sigma, evaluated in SI units from the case file."""
import csv
from pathlib import Path
import sys

import h5py
import numpy as np
try:
    import tomllib
except ImportError:
    import tomli as tomllib

case, run = tomllib.loads(Path(sys.argv[1]).read_text()), Path(sys.argv[2])
beam = case["particles"]["species"][0]["distribution"]
current = 1.602176634e-19 * beam["number_density_cm3"] * 1e6 * beam["drift_velocity_m_s"][2]  # A/m2, downward electrons
expected = current * -case["domain"]["box_min_m"][2] / case["mesh"]["parts"][0]["conductivity_s_m"]

with h5py.File(sorted(run.glob("state_*.h5"))[-1]) as state:
    height = state["nodes/position"][()][:, 2]
    potential = state["nodes/potential"][()] * case["normalization"]["temperature_ev"]
    conducted = state["nodes/conducted_charge"][()].sum()
ground = potential[np.abs(height) < 1e-9]
assert len(ground) > 10 and np.ptp(ground) < .02 * abs(expected), np.ptp(ground)
assert abs(ground.mean() / expected - 1) < .01, (ground.mean(), expected)

with (run / "load_balance.csv").open() as file:
    assert sum(int(row["changed"]) for row in csv.DictReader(file)) > 10, "the conducted charge has to survive repartitions"
with (run / "diagnostics.csv").open() as file:
    rows = list(csv.DictReader(file))
time, surface, electrode, external = (np.array([float(row[key]) for row in rows])
                                      for key in ("time", "q_surface", "q_electrode", "q_external"))
# In the steady state the lower electrode takes all that arrives, and the ground keeps its charge.
late = time > .7 * time[-1]
leaking, arriving = (np.polyfit(time[late], charge[late], 1)[0] for charge in (electrode, external))
assert abs(leaking / arriving - 1) < .02, (leaking, arriving)
assert surface[late].std() < .01 * abs(surface[-1])
assert abs(conducted + electrode[-1]) < 1e-9 * abs(electrode[-1])
print(f"surface potential {ground.mean():.4f} V, expected {expected:.4f} V")
