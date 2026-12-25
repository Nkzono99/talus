"""Matplotlib plots; pyplot is imported only when a plot is requested."""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np

from .sampling import Profile, axis_index


def _plt():
    import matplotlib.pyplot as plt
    return plt


def _axis(ax=None, projection=None):
    if ax is not None:
        return ax.figure, ax
    fig = _plt().figure(figsize=(7.4, 5.4), constrained_layout=True)
    return fig, fig.add_subplot(111, projection=projection)


# Columns whose name says something else than their unit; None is dimensionless.
_QUANTITIES = {"absorbed_flux": "current_density", "emitted_flux": "current_density",
               "weight_potential_change": "energy", "weight_kinetic_change": "energy"}
# In sheath.csv every flux and current is per area, and energies are those of one particle in eV.
_SHEATH = {"current": "current_density", "observed_energy": "temperature", "sigma_current": None, "chi_current": None,
           "electron_barrier": "potential", "path_minimum": "potential", "electron_density": "density", "window_time": "time",
           "field_above": "electric_field", "field_below": "electric_field", "sigma_field": "electric_field",
           **dict.fromkeys(("electron_flux", "replaced_flux", "ion_flux", "outflow", "escape_flux", "return_flux", "observed_outflow"),
                           "number_flux")}


def _quantity(field, table=None):
    if table is not None and "electron_barrier" in table and field in _SHEATH:
        return _SHEATH[field]
    if field in _QUANTITIES:
        return _QUANTITIES[field]
    if field in ("density", "velocity", "temperature"):
        return field
    if field == "phi" or "potential" in field:
        return "potential"
    if field.startswith("E") or "electric" in field:
        return "electric_field"
    if field == "sigma":
        return "surface_charge_density"
    if "current" in field:
        return "current"
    if "charge" in field or field.startswith("q_"):
        return "charge"
    if "energy" in field or "heat" in field:
        return "energy"
    return None


def _scaled(values, quantity, units):
    return np.asarray(values) if units is None or quantity is None else units.to_si(values, quantity)


def _label(name, quantity=None, units=None):
    return f"{name} [{units.symbols[quantity]}]" if units is not None and quantity else f"{name} [normalized]"


def timeseries(table, *, columns=None, x=None, units=None, title=None):
    if not table.nrows:
        raise ValueError("no time-series rows to plot")
    x = x or ("time" if "time" in table else "step")
    columns = list(columns) if columns is not None else [k for k, a in table.items()
               if k not in (x, "step", "tag", "species", "history_complete") and a.ndim == 1 and a.dtype.kind in "fiu"]
    if not columns:
        raise ValueError("no numeric columns selected")
    ncols = min(3, len(columns))
    nrows = math.ceil(len(columns) / ncols)
    fig, axes = _plt().subplots(nrows, ncols, squeeze=False, figsize=(4.4 * ncols, 2.8 * nrows), constrained_layout=True)
    group_keys = [k for k in ("tag", "species") if k in table]
    groups = (np.unique(np.column_stack([table[k] for k in group_keys]), axis=0)
              if group_keys else [()])
    for ax, key in zip(axes.flat, columns):
        for group in groups:
            keep = np.ones(table.nrows, dtype=bool)
            for k, value in zip(group_keys, group):
                keep &= table[k] == value
            label = ", ".join(f"{k}={v}" for k, v in zip(group_keys, group))
            ax.plot(_scaled(table[x][keep], "time" if x == "time" else None, units),
                    _scaled(table[key][keep], _quantity(key, table), units), marker=".", label=label)
        ax.set(xlabel=_label(x, "time" if x == "time" else None, units),
               ylabel=_label(key, _quantity(key, table), units))
        ax.grid(alpha=.25)
        if group_keys:
            ax.legend(fontsize="small")
    for ax in list(axes.flat)[len(columns):]:
        ax.set_visible(False)
    if title:
        fig.suptitle(title)
    return fig, axes


def slice_plot(section, *, ax=None, mesh=None, images=0, units=None, cmap="viridis",
               vmin=None, vmax=None, colorbar=True):
    import matplotlib.tri as mtri
    if not len(section.triangles):
        raise ValueError("plane does not cut the selected mesh/material")
    fig, ax = _axis(ax)
    values = section.values
    if values.ndim == 3:
        values = np.linalg.norm(values, axis=-1)
    values = _scaled(values, _quantity(section.field), units)
    offsets = list(mesh.periodic_shifts(images, section.normal)) if mesh is not None else [np.zeros(3)]
    points = np.concatenate([section.xy + [s @ section.u, s @ section.v] for s in offsets]).reshape(-1, 2)
    points = _scaled(points, "length", units)
    triangles = np.arange(len(points)).reshape(-1, 3)
    artist = ax.tripcolor(mtri.Triangulation(points[:, 0], points[:, 1], triangles),
                         np.tile(values.ravel(), len(offsets)), shading="gouraud", cmap=cmap, vmin=vmin, vmax=vmax)
    ulabel = "xyz"[np.argmax(np.abs(section.u))] if np.count_nonzero(section.u) == 1 else "u"
    vlabel = "xyz"[np.argmax(np.abs(section.v))] if np.count_nonzero(section.v) == 1 else "v"
    ax.set(xlabel=_label(ulabel, "length", units), ylabel=_label(vlabel, "length", units),
           title=section.field, aspect="equal")
    if colorbar:
        fig.colorbar(artist, ax=ax, label=_label(section.field, _quantity(section.field), units))
    return fig, ax


def profile(line, *, ax=None, units=None):
    fig, ax = _axis(ax)
    ax.plot(_scaled(line.distance, "length", units), _scaled(line.values, _quantity(line.field), units))
    ax.set(xlabel=_label("distance", "length", units), ylabel=_label(line.field, _quantity(line.field), units))
    ax.grid(alpha=.3)
    return fig, ax


def surface(faces, *, quantity="sigma", top=False, ax=None, mesh=None, images=0,
            units=None, cmap="viridis", vmin=None, vmax=None, colorbar=True):
    from matplotlib.collections import PolyCollection
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    if not faces.available:
        raise ValueError("this checkpoint has no /surface output")
    if quantity.endswith("_average") and not faces.averages_valid:
        raise ValueError("surface averages are not valid; enable surface_average_start and accumulate a window")
    values = faces[quantity]
    if values.ndim != 1:
        raise ValueError(f"surface {quantity} is not scalar per face; select/aggregate species explicitly")
    triangles = faces.triangles
    if not len(triangles):
        raise ValueError("no selected surface faces")
    offsets = list(mesh.periodic_shifts(images)) if mesh is not None else [np.zeros(3)]
    triangles = np.concatenate([triangles + shift for shift in offsets])
    values = _scaled(np.tile(values, len(offsets)), _quantity(quantity), units)
    triangles = _scaled(triangles, "length", units)
    fig, ax = _axis(ax, None if top else "3d")
    if top:
        order = np.argsort(triangles[:, :, 2].mean(axis=1), kind="stable")
        artist = PolyCollection(triangles[order, :, :2], array=values[order], cmap=cmap,
                                edgecolors="none", antialiased=False)
        ax.add_collection(artist)
        ax.autoscale_view()
        ax.set_aspect("equal")
    else:
        artist = Poly3DCollection(triangles, array=values, cmap=cmap, edgecolors="none")
        ax.add_collection3d(artist)
        points = triangles.reshape(-1, 3)
        ax.auto_scale_xyz(*points.T)
        span = np.ptp(points, axis=0)
        ax.set_box_aspect(np.maximum(span, 1e-12))
        if span[2] < .08 * max(float(span.max()), 1e-12):
            # Keep true geometric aspect without overlapping ticks on a thin sheet.
            ax.set_zticks([float(points[:, 2].mean())])
        ax.set_zlabel(_label("z", "length", units))
    artist.set_clim(vmin, vmax)
    ax.set(xlabel=_label("x", "length", units), ylabel=_label("y", "length", units), title=quantity)
    if colorbar:
        fig.colorbar(artist, ax=ax, label=_label(quantity, _quantity(quantity), units), shrink=.8)
    return fig, ax


def particles(data, *, kind="velocity", axis="z", velocity_axis=None, bins=40, mesh=None, units=None, ax=None):
    fig, ax = _axis(ax)
    i, j = axis_index(axis), axis_index(velocity_axis or axis)
    if not data.nrows:
        raise ValueError("no particles selected")
    if kind == "velocity":
        velocities = _scaled(data["velocity"][:, j], "velocity", units)
        ax.hist(velocities, bins=bins, weights=data["weight"], histtype="stepfilled", alpha=.7)
        ax.set(xlabel=_label(f"v{'xyz'[j]}", "velocity", units), ylabel="Selected macro weight")
    elif kind == "phase":
        artist = ax.scatter(_scaled(data["position"][:, i], "length", units),
                            _scaled(data["velocity"][:, j], "velocity", units),
                            c=data["weight"], s=5, alpha=.6)
        ax.set(xlabel=_label("xyz"[i], "length", units), ylabel=_label(f"v{'xyz'[j]}", "velocity", units))
        fig.colorbar(artist, ax=ax, label="Macro weight [normalized]")
    elif kind == "density":
        table = data.density_profile(axis=axis, bins=bins, mesh=mesh)
        ax.plot(_scaled(table["coordinate"], "length", units), _scaled(table["density"], "density", units), marker=".")
        ax.set(xlabel=_label("xyz"[i], "length", units), ylabel=_label("number density", "density", units))
    else:
        raise ValueError("particle plot kind must be velocity, density or phase")
    ax.set_title(f"{kind}: {data.nrows}/{data.population} particles" + (" (subsample estimate)" if data.sampled else ""))
    ax.grid(alpha=.2)
    return fig, ax


def comparison(report):
    fig, ax = _axis()
    errors = sorted(report["maximum_errors"].items(), key=lambda x: x[1], reverse=True)[:12]
    if errors:
        labels, values = zip(*errors)
        ax.barh(labels, values)
        ax.invert_yaxis()
    ax.set(xlabel="Maximum absolute difference [normalized]",
           title=f"{'PASS' if report['passed'] else 'FAIL'}: exact IDs/RNG; atol={report['atol']:g}, rtol={report['rtol']:g}")
    if report["differences"]:
        fig.text(.02, .01, "\n".join(f"{d['dataset']}: {d['reason']}" for d in report["differences"][:4]), fontsize=7)
    return fig, ax


def info_panel(info):
    fig, ax = _axis()
    ax.axis("off")
    lines = ["talus run"] + [f"{k}: {v}" for k, v in info.items() if k != "path"]
    ax.text(.02, .98, "\n".join(lines), va="top", transform=ax.transAxes, fontsize=11)
    return fig, ax


def shown_surface(state, tag=None, faces=None):
    """The faces of one tag; without a tag the dielectric, or else the floating bodies, or else all."""
    faces = state.surface if faces is None else faces
    if tag is not None:
        return faces.select(tag)
    if faces.available and 30 in faces["tag"]:
        return faces.select(30)
    return faces.select(state.floating["tag"]) if len(state.floating["tag"]) else faces


def animate(states, output, *, kind="slice", field=None, axis="z", value=None,
            tag=None, top=False, fps=5, images=0, units=None):
    """Write GIF via Pillow, MP4 only with available ffmpeg; fixed color limits."""
    from matplotlib import animation, colors, cm
    from .facade import State
    output = Path(output)
    if not np.isfinite(fps) or fps <= 0:
        raise ValueError("fps must be finite and positive")
    if output.suffix.lower() == ".gif":
        writer = animation.PillowWriter(fps=fps)
    elif output.suffix.lower() == ".mp4":
        if not animation.writers.is_available("ffmpeg"):
            raise RuntimeError("MP4 requires ffmpeg; use a .gif output with Pillow")
        writer = animation.FFMpegWriter(fps=fps)
    else:
        raise ValueError("animation output must end in .gif or .mp4")
    if kind not in ("slice", "surface"):
        raise ValueError("animation kind must be slice or surface")
    paths = [state.path for state in states]
    if not paths:
        raise ValueError("animation has no states")
    field = field or ("phi" if kind == "slice" else "sigma")

    def data(state):
        if kind == "slice":
            return state.slice(axis=axis, value=value, field=field)
        return shown_surface(state, tag)

    lo, hi = np.inf, -np.inf
    for path in paths:
        item = data(State(path))
        values = item.values if kind == "slice" else item[field]
        if kind == "slice" and values.ndim == 3:
            values = np.linalg.norm(values, axis=-1)
        values = _scaled(values, _quantity(field), units)
        if values.size and np.any(np.isfinite(values)):
            lo, hi = min(lo, float(np.nanmin(values))), max(hi, float(np.nanmax(values)))
    if not np.isfinite(lo + hi):
        raise ValueError("no finite animation values")
    if lo == hi:
        lo, hi = lo - 1e-12 * max(1, abs(lo)), hi + 1e-12 * max(1, abs(hi))
    fig, ax = _axis(projection="3d" if kind == "surface" and not top else None)
    fig.colorbar(cm.ScalarMappable(norm=colors.Normalize(lo, hi), cmap="viridis"), ax=ax,
                 label=_label(field, _quantity(field), units))
    output.parent.mkdir(parents=True, exist_ok=True)
    try:
        with writer.saving(fig, str(output), dpi=110):
            for path in paths:
                state = State(path)
                ax.clear()
                options = dict(ax=ax, mesh=state.mesh, images=images, units=units, colorbar=False, vmin=lo, vmax=hi)
                if kind == "slice":
                    slice_plot(data(state), **options)
                else:
                    surface(data(state), quantity=field, top=top, **options)
                ax.set_title(f"{field}: step {state.step}, t={state.time:g}")
                writer.grab_frame()
    finally:
        _plt().close(fig)
    return output
