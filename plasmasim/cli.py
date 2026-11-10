"""Headless plasmasimx command line interface."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

import numpy as np

from . import __version__, Run, State, Units, open
from .compare import compare
from .sampling import Profile, axis_index


def vector(text):
    try:
        values = np.asarray([float(x) for x in text.split(",")])
    except ValueError as exc:
        raise argparse.ArgumentTypeError("use three comma-separated numbers") from exc
    if values.shape != (3,) or not np.all(np.isfinite(values)):
        raise argparse.ArgumentTypeError("use three finite comma-separated numbers")
    return values


def build_parser():
    parser = argparse.ArgumentParser(prog="plasmasimx", description="Inspect and plot plasmasim outputs without loading particles implicitly.")
    parser.add_argument("--version", action="version", version=__version__)
    commands = parser.add_subparsers(dest="command", required=True)
    for name, help_text in (("info", "show schema, configuration and saved steps"),
                            ("timeseries", "plot diagnostic, surface, floating or reservoir histories"),
                            ("slice", "exact P1 tetrahedron plane cut"),
                            ("profile", "line profile or exact horizontal average"),
                            ("surface", "3D/top-view surface map or charge/current history"),
                            ("particles", "explicit particle velocity, density or phase-space plot"),
                            ("animate", "slice/surface GIF (MP4 requires ffmpeg)")):
        p = commands.add_parser(name, help=help_text)
        p.add_argument("paths", nargs="+", help="run directory/directories in restart order, or one state HDF5/XDMF")
        p.add_argument("-o", "--output", type=Path, required=name != "info", help="output image, or .gif/.mp4 for animate")
        p.add_argument("--density-m3", type=float)
        p.add_argument("--temperature-ev", type=float)
        p.add_argument("--lambda-D-m", type=float, dest="lambda_D_m")
        p.add_argument("--si", action="store_true", help="convert plotted quantities with the supplied reference scales")
        if name in ("slice", "profile", "surface", "particles"):
            index = p.add_mutually_exclusive_group()
            index.add_argument("--step", type=int, help="saved simulation step")
            index.add_argument("--index", type=int, help="saved-state position (default -1)")
        if name in ("slice", "profile", "particles", "animate"):
            p.add_argument("--axis", choices=("x", "y", "z"), default="z")
        if name in ("slice", "animate"):
            p.add_argument("--value", type=float, help="plane coordinate; default domain midpoint")
        if name in ("slice", "profile", "surface", "animate"):
            p.add_argument("--field", default=None, help="phi/E/Ex/Ey/Ez/E_magnitude, or a surface dataset name")
        if name in ("slice", "profile"):
            p.add_argument("--component", choices=("x", "y", "z", "magnitude"))
        if name in ("slice", "profile", "surface"):
            p.add_argument("--average", action="store_true", help="use bias-corrected exponential averages")
        if name in ("slice", "surface", "animate"):
            p.add_argument("--images", type=int, default=0, help="periodic image count in each supported direction")
        if name in ("timeseries", "surface", "animate"):
            p.add_argument("--tag", type=int)
        if name in ("timeseries", "surface", "particles", "slice", "profile"):
            p.add_argument("--species", help="species index (or name for particles)")
        if name in ("surface", "animate"):
            p.add_argument("--top", action="store_true", help="terrain top view")
        if name == "timeseries":
            p.add_argument("--table", choices=("diagnostics", "floating", "surface", "reservoir", "load_balance"), default="diagnostics")
            p.add_argument("--columns", help="comma-separated column names")
        if name == "surface":
            p.add_argument("--history", action="store_true", help="net deposited charge/current from surface.csv; requires --tag")
        if name == "profile":
            p.add_argument("--start", type=vector)
            p.add_argument("--end", type=vector)
            p.add_argument("--mean", action="store_true", help="exact area average of cuts along --axis, plasma material only")
            p.add_argument("--samples", type=int, default=101)
        if name == "particles":
            p.add_argument("--kind", choices=("velocity", "density", "phase"), default="velocity")
            p.add_argument("--velocity-axis", choices=("x", "y", "z"))
            p.add_argument("--bins", type=int, default=40)
            p.add_argument("--stride", type=int, default=1)
            p.add_argument("--max-particles", type=int, default=100000, help="bounded deterministic sample, default 100000")
        if name == "animate":
            p.add_argument("--kind", choices=("slice", "surface"), default="slice")
            p.add_argument("--fps", type=float, default=5)
            p.add_argument("--every", type=int, default=1)
    p = commands.add_parser("compare", help="compare latest states or two HDF5 files; exact IDs/RNG, tolerant floats")
    p.add_argument("reference")
    p.add_argument("candidate")
    p.add_argument("--atol", type=float, default=1e-9)
    p.add_argument("--rtol", type=float, default=1e-8)
    p.add_argument("--no-particles", action="store_true", help="explicitly exclude particle state")
    p.add_argument("--json", type=Path)
    p.add_argument("-o", "--output", type=Path, help="optional comparison figure")
    return parser


def _state(obj, args):
    if isinstance(obj, State):
        if getattr(args, "step", None) is not None and obj.step != args.step:
            raise ValueError(f"state has step {obj.step}, not requested step {args.step}")
        if getattr(args, "index", None) not in (None, 0, -1):
            raise ValueError("a standalone state only has index 0 (or -1)")
        return obj
    if not obj.states:
        raise ValueError("run has no state_*.h5 files; use HDF5 output/checkpoints")
    if getattr(args, "step", None) is not None:
        return obj.states.at_step(args.step)
    index = getattr(args, "index", None)
    return obj.states[-1 if index is None else index]


def _save(fig, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=130)
    from matplotlib import pyplot as plt
    plt.close(fig)


def _run(args):
    import matplotlib
    matplotlib.use("Agg")
    from . import plot
    if args.command == "compare":
        report = compare(args.reference, args.candidate, atol=args.atol, rtol=args.rtol, particles=not args.no_particles)
        text = json.dumps(report, indent=2, allow_nan=False)
        print(text)
        if args.json:
            args.json.parent.mkdir(parents=True, exist_ok=True)
            args.json.write_text(text + "\n")
        if args.output:
            _save(plot.comparison(report)[0], args.output)
        return 0 if report["passed"] else 1

    refs = dict(density_m3=args.density_m3, electron_temperature_eV=args.temperature_ev, lambda_D_m=args.lambda_D_m)
    if len(args.paths) == 1 and Path(args.paths[0]).is_file():
        obj = open(args.paths[0])
        units = Units(**refs)
    else:
        obj = open(args.paths, **refs)
        units = obj.units
    units = units if args.si else None
    if args.command == "info":
        state = obj if isinstance(obj, State) else (obj.states[-1] if obj.states else None)
        inventory = state.inventory() if state is not None else {}
        info = {"path": str(obj.path) if isinstance(obj, State) else list(map(str, obj.paths)),
                "saved_steps": [obj.step] if isinstance(obj, State) else list(obj.states.steps),
                "schema": state.metadata["schema"] if state else None,
                "time": state.time if state else None,
                "cells": inventory.get("cells/id", ((0,), ""))[0][0],
                "particles": inventory.get("particles/id", ((0,), ""))[0][0],
                "surface_available": bool(state and state.surface.available),
                "floating_tags": state.floating["tag"].tolist() if state else []}
        print(json.dumps({**info, "config": obj.config}, indent=2, default=str))
        if args.output:
            _save(plot.info_panel(info)[0], args.output)
        return 0

    if args.command == "timeseries" or (args.command == "surface" and args.history):
        if getattr(args, "average", False):
            raise ValueError("--average displays saved EMA fields; it cannot be combined with --history")
        if not isinstance(obj, Run):
            raise ValueError("histories require a run directory")
        mode = args.table if args.command == "timeseries" else "surface"
        columns = args.columns.split(",") if getattr(args, "columns", None) else None
        if mode == "surface":
            if args.tag is None:
                raise ValueError("surface histories require --tag")
            table = obj.surface_history(args.tag, species=None if args.species is None else int(args.species))
            columns = columns or ["net_charge_total", "current"]
        else:
            table = getattr(obj, {"diagnostics": "timeseries", "floating": "timeseries",
                                  "reservoir": "reservoir", "load_balance": "load_balance"}[mode])
            if mode == "floating":
                prefix = "floating_" if args.tag is None else f"floating_{args.tag}_"
                columns = columns or [k for k in table if k.startswith(prefix)]
            if args.tag is not None and "tag" in table:
                table = table.select(tag=args.tag)
            if args.species is not None and "species" in table:
                table = table.select(species=int(args.species))
        _save(plot.timeseries(table, columns=columns, units=units)[0], args.output)
        return 0

    if args.command == "animate":
        if args.every < 1:
            raise ValueError("--every must be positive")
        states = [obj] if isinstance(obj, State) else obj.states[::args.every]
        plot.animate(states, args.output, kind=args.kind, field=args.field, axis=args.axis,
                     value=args.value, tag=args.tag, top=args.top, fps=args.fps, images=args.images, units=units)
        return 0

    state = _state(obj, args)
    if args.command == "slice":
        section = state.slice(field=args.field or "phi", component=args.component, axis=args.axis, value=args.value,
                              average=args.average, species=args.species)
        fig = plot.slice_plot(section, mesh=state.mesh, images=args.images, units=units)[0]
    elif args.command == "profile":
        if args.samples < 2:
            raise ValueError("--samples must be >=2")
        index = axis_index(args.axis)
        if args.mean:
            if args.start is not None or args.end is not None:
                raise ValueError("--mean cannot be combined with --start/--end")
            heights = np.linspace(*state.mesh.bounds[:, index], args.samples)
            table = state.horizontal_average(heights, axis=args.axis, field=args.field or "phi", component=args.component,
                                             average=args.average, species=args.species)
            line = Profile(np.zeros((len(heights), 3)), heights, table["mean"], np.full(len(heights), -1), args.field or "phi")
        else:
            if (args.start is None) != (args.end is None):
                raise ValueError("supply both --start and --end")
            if args.start is None:
                start = state.mesh.bounds.mean(axis=0)
                end = start.copy()
                start[index], end[index] = state.mesh.bounds[:, index]
            else:
                start, end = args.start, args.end
            line = state.line(start, end, n=args.samples, field=args.field or "phi", component=args.component,
                              average=args.average, species=args.species)
        fig = plot.profile(line, units=units)[0]
    elif args.command == "surface":
        if args.species is not None and not args.average:
            raise ValueError("--species on surface applies to --history")
        faces = state.averages.surface if args.average else state.surface
        if args.average and args.species is not None:
            faces = faces.select_species(state._species(args.species)[0])
        if args.tag is not None:
            faces = faces.select(args.tag)
        elif faces.available and 30 in faces["tag"]:
            faces = faces.select(30)
        elif len(state.floating["tag"]):
            faces = faces.select(state.floating["tag"])
        fig = plot.surface(faces, quantity=args.field or "sigma", top=args.top,
                           mesh=state.mesh, images=args.images, units=units)[0]
    elif args.command == "particles":
        if args.bins < 1:
            raise ValueError("--bins must be positive")
        data = state.particles(species=args.species, stride=args.stride, max_particles=args.max_particles,
                               fields=("position", "velocity", "weight"))
        fig = plot.particles(data, kind=args.kind, axis=args.axis, velocity_axis=args.velocity_axis, bins=args.bins,
                             mesh=state.mesh if args.kind == "density" else None, units=units)[0]
    else:
        raise ValueError(f"unknown command {args.command}")
    _save(fig, args.output)
    return 0


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if argv and argv[0] in ("config", "lint", "inspect", "describe", "mesh"):
        from .case import main as case_main
        return case_main(argv)
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        return _run(args)
    except (ValueError, KeyError, OSError, ImportError, RuntimeError, IndexError) as exc:
        parser.exit(2, f"plasmasimx: {exc}\n")


if __name__ == "__main__":
    sys.exit(main())
