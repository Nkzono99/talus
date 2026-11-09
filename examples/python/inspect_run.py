"""Run on a compute node: python inspect_run.py RUN_DIR FIGURE_DIR."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import plasmasim


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run")
    parser.add_argument("figures", type=Path)
    args = parser.parse_args()
    args.figures.mkdir(parents=True, exist_ok=True)
    run = plasmasim.open(args.run)
    state = run.states[-1]
    print(run.config)
    run.plot(columns=["q_plasma", "q_surface", "field_energy"])[0].savefig(args.figures / "history.png")
    state.slice(axis="y").plot()[0].savefig(args.figures / "slice.png")
    if state.surface.available and 30 in state.surface.tag:
        state.surface.select(30).plot(quantity="sigma", top=True)[0].savefig(args.figures / "surface.png")
    print("Explicit particle sample:", state.particles(max_particles=1000, fields=("id", "species")))


if __name__ == "__main__":
    main()
