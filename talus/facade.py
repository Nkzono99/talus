"""Small public objects connecting lazy I/O, numerical sampling and plots."""
from __future__ import annotations

from collections.abc import Sequence, Mapping
from functools import cached_property
from pathlib import Path
import json
import math
import re

import numpy as np

from . import io
from .sampling import Mesh, Profile, axis_index
from .units import Units


class Field:
    """Array-compatible field with dimension-aware slice/line plotting helpers."""
    def __init__(self, state, name):
        self.state, self.name = state, name

    @cached_property
    def values(self):
        return self.state._reader.field_values(self.name)

    @property
    def shape(self):
        return self.values.shape

    def __array__(self, dtype=None, copy=None):
        a = np.asarray(self.values, dtype=dtype)
        return a.copy() if copy else a

    def __getitem__(self, key):
        return self.values[key]

    def __len__(self):
        return len(self.values)

    def at(self, points, **kwargs):
        return self.state.sample(points, field=self.name, **kwargs)

    def slice(self, **kwargs):
        return self.state.slice(field=self.name, **kwargs)

    def line(self, start, end, **kwargs):
        return self.state.line(start, end, field=self.name, **kwargs)

    def plot(self, *, axis="z", value=None, component=None, **kwargs):
        return self.slice(axis=axis, value=value, component=component).plot(**kwargs)


class ParticleData(io.Table):
    def __init__(self, columns, *, population, stride, mesh=None):
        super().__init__(columns)
        self.population, self.stride, self.mesh = population, stride, mesh

    @property
    def sampled(self):
        return self.stride > 1

    def velocity_histogram(self, *, axis="z", bins=50, density=False):
        return np.histogram(self["velocity"][:, axis_index(axis)], bins=bins,
                            weights=self["weight"], density=density)

    def density_profile(self, *, axis="z", bins=32, mesh=None):
        mesh = mesh or self.mesh
        if mesh is None:
            raise ValueError("density_profile needs the state mesh")
        index = axis_index(axis)
        edges = np.linspace(*mesh.bounds[:, index], bins + 1) if np.isscalar(bins) else np.asarray(bins)
        counts, edges = np.histogram(self["position"][:, index], bins=edges, weights=self["weight"])
        volumes = mesh.slab_volumes(edges, axis=index)
        correction = self.population / self.nrows if self.nrows else 1.
        density = np.divide(counts * correction, volumes, out=np.full(len(counts), np.nan), where=volumes > 0)
        return io.Table({"coordinate": (edges[:-1] + edges[1:]) / 2, "density": density,
                         "volume": volumes, "sample_weight": counts})

    def plot(self, **kwargs):
        from .plot import particles
        return particles(self, **kwargs)


class State:
    def __init__(self, path):
        self._reader = io.StateReader(path)
        self.path = self._reader.path

    @cached_property
    def metadata(self):
        return self._reader.metadata()

    @property
    def step(self):
        return self.metadata["step"]

    @property
    def time(self):
        return self.metadata["time"]

    @cached_property
    def config(self):
        return {**self._reader.physics(), **self.metadata}

    @cached_property
    def mesh(self):
        return Mesh(**self._reader.mesh_arrays())

    @cached_property
    def phi(self):
        return Field(self, "phi")

    @cached_property
    def E(self):
        return Field(self, "E")

    @cached_property
    def surface(self):
        return io.Surface(self._reader)

    @cached_property
    def averages(self):
        return io.Averages(self._reader)

    @cached_property
    def floating(self):
        return self._reader.floating()

    @property
    def xdmf(self):
        path = self.path.with_suffix(".xdmf")
        return path if path.exists() else None

    def validate_xdmf(self):
        return self._reader.validate_xdmf()

    def dataset(self, name, selection=()):
        """Explicit read of a named dataset, optionally an HDF5 slice."""
        return self._reader.read(name, selection)

    def inventory(self):
        return self._reader.inventory()

    @cached_property
    def _cell_phi(self):
        return self._reader.cell_phi()

    def _field(self, name, component=None, average=False, species=None):
        if name == "phi":
            if component is not None:
                raise ValueError("phi is scalar; --component applies to E")
            return (self.averages["cell_potential"].reshape(-1, 4) if average else self._cell_phi), "node"
        if name in ("E", "Ex", "Ey", "Ez", "E_magnitude"):
            a = self.averages["E"] if average else self.E.values
            if name in ("Ex", "Ey", "Ez"):
                component = name[1].lower()
            if name == "E_magnitude" or component == "magnitude":
                a = np.linalg.norm(a, axis=1)
            elif component is not None:
                a = a[:, axis_index(component)]
            return a, "cell"
        if average and name in ("density", "velocity", "temperature"):
            if species is None:
                raise ValueError("Select species for EMA particle moments")
            selected = self._species(species)
            if len(selected) != 1:
                raise ValueError("Select exactly one species for an EMA field")
            values = self.averages[name]
            if not 0 <= selected[0] < values.shape[1]:
                raise ValueError("EMA species index out of range")
            a = values[:, selected[0]]
            if component == "magnitude" and name != "density":
                a = np.linalg.norm(a, axis=1)
            elif component is not None and name != "density":
                a = a[:, axis_index(component)]
            elif component is not None:
                raise ValueError("density is scalar")
            return a, "cell"
        raise ValueError("field must be phi, E, Ex, Ey, Ez, or E_magnitude")

    def sample(self, points, *, field="phi", component=None, average=False, species=None, **kwargs):
        values, location = self._field(field, component, average, species)
        return self.mesh.sample(values, points, location=location, **kwargs)

    def slice(self, *, field="phi", component=None, average=False, species=None, **kwargs):
        values, location = self._field(field, component, average, species)
        return self.mesh.cut(values, location=location, field=field, **kwargs)

    def line(self, start, end, *, field="phi", component=None, average=False, species=None, **kwargs):
        values, location = self._field(field, component, average, species)
        return self.mesh.line(values, start, end, location=location, field=field, **kwargs)

    def horizontal_average(self, heights, *, field="phi", component=None, average=False, species=None, **kwargs):
        values, location = self._field(field, component, average, species)
        h, mean, area = self.mesh.horizontal_average(values, heights, location=location, **kwargs)
        return io.Table({"coordinate": h, "mean": mean, "area": area})

    def _species(self, species):
        if species is None:
            return None
        result = []
        for value in np.atleast_1d(species):
            if isinstance(value, str) and not value.isdigit():
                matches = [int(k.split("_")[1]) for k, v in self.config.items()
                           if re.fullmatch(r"species_\d+_name", k) and v == value]
                if not matches:
                    raise ValueError(f"unknown species name {value!r}")
                result.extend(matches)
            else:
                result.append(int(value))
        return result

    def iter_particles(self, *, species=None, stride=1, fields=io.PARTICLE_FIELDS, chunk_size=65536):
        """Stream bounded chunks; species/stride selection precedes materialization."""
        return self._reader.iter_particles(self._species(species), stride, fields, chunk_size)

    def particles(self, *, species=None, stride=1, max_particles=None,
                  fields=io.PARTICLE_FIELDS, chunk_size=65536):
        if not fields:
            raise ValueError("request at least one particle field")
        if int(stride) != stride or stride < 1:
            raise ValueError("stride must be a positive integer")
        if max_particles is not None and (int(max_particles) != max_particles or max_particles < 1):
            raise ValueError("max_particles must be a positive integer")
        species = self._species(species)
        population = self._reader.particle_count(species, chunk_size)
        stride = max(int(stride), math.ceil(population / max_particles)) if max_particles else int(stride)
        columns = {k: [] for k in fields}
        for chunk in self._reader.iter_particles(species, stride, fields, chunk_size):
            for key, array in chunk.items():
                columns[key].append(array)
        shapes = self._reader.particle_shapes(fields)
        arrays = {key: np.concatenate(parts) if parts else np.empty((0,) + shapes[key][0], dtype=shapes[key][1])
                  for key, parts in columns.items()}
        # Mesh is deliberately not loaded by a particle read. Density plots request
        # it separately, while velocity plots need only particle datasets.
        return ParticleData(arrays, population=population, stride=stride)

    def to_pyvista(self):
        try:
            import pyvista as pv
        except ImportError as exc:
            raise ImportError("state.to_pyvista() needs the optional 'pyvista' extra") from exc
        nc = len(self.mesh.cell_ids)
        cells = np.column_stack((np.full(nc, 4), np.arange(nc * 4).reshape(nc, 4)))
        grid = pv.UnstructuredGrid(cells.ravel(), np.full(nc, 10, dtype=np.uint8), self.mesh.points.reshape(-1, 3))
        grid.point_data["phi"] = self._cell_phi.ravel()
        grid.cell_data["E"] = self.E.values
        grid.cell_data["global_cell"] = self.mesh.cell_ids
        grid.cell_data["material"] = self.mesh.material
        return grid

    def __repr__(self):
        return f"State({str(self.path)!r})"


class _Steps(Mapping):
    def __init__(self, states):
        self.states = states

    def __getitem__(self, step):
        return self.states.at_step(step)

    def __iter__(self):
        return iter(self.states.steps)

    def __len__(self):
        return len(self.states)


class States(Sequence):
    """Position via states[i], timestep via states.by_step[step] or at_step(step)."""
    def __init__(self, directories, configs):
        paths = {}
        for directory, config in zip(directories, configs):
            boundary = config.get("initial_step")
            if boundary is not None:
                paths = {k: p for k, p in paths.items() if k <= boundary}
            for path in directory.glob("state_*.h5"):
                match = re.fullmatch(r"state_(\d+)\.h5", path.name)
                if match:
                    paths[int(match[1])] = path
        self._paths = dict(sorted(paths.items()))
        self.steps = tuple(self._paths)
        self.by_step = _Steps(self)

    def __len__(self):
        return len(self._paths)

    def __getitem__(self, index):
        if isinstance(index, slice):
            return [State(self._paths[step]) for step in self.steps[index]]
        return State(self._paths[self.steps[index]])

    def at_step(self, step):
        try:
            return State(self._paths[step])
        except KeyError as exc:
            raise KeyError(f"No saved state at step {step}; available: {self.steps}") from exc


class Run:
    def __init__(self, paths, *, density_m3=None, electron_temperature_eV=None, lambda_D_m=None):
        if isinstance(paths, (str, Path)):
            paths = [paths]
        self.paths = tuple(Path(path) for path in paths)
        if not self.paths:
            raise ValueError("at least one run directory is required")
        for path in self.paths:
            if not path.is_dir():
                raise NotADirectoryError(path)
        self.configs = []
        for path in self.paths:
            physics = path / "physics.opts"
            self.configs.append({**(io.parse_options(physics.read_text()) if physics.exists() else {}),
                                 **io.read_key_values(path / "run_config.txt")})
        self.config = {}
        for config in self.configs:
            if "dt" in self.config and "dt" in config and self.config["dt"] != config["dt"]:
                raise io.SchemaError("restart chain has inconsistent dt")
            self.config.update(config)
        self.summaries = tuple(io.read_key_values(path / "summary.txt") for path in self.paths)
        self.summary = self.summaries[-1]
        self.states = States(self.paths, self.configs)
        for directory in self.paths:
            resolved = directory / "case.resolved.toml"
            if resolved.exists():
                try:
                    import tomllib
                except ImportError:
                    import tomli as tomllib
                normalization = tomllib.loads(resolved.read_text()).get("normalization", {})
                if density_m3 is None:
                    density_m3 = normalization.get("number_density_m3")
                if electron_temperature_eV is None:
                    electron_temperature_eV = normalization.get("temperature_ev")
        if lambda_D_m is None:
            for directory, config in zip(self.paths, self.configs):
                source = config.get("input_mesh")
                if source:
                    mesh = Path(source)
                    candidates = [mesh.with_suffix(".json")] if mesh.is_absolute() else [
                        (directory / mesh).with_suffix(".json"), (directory.parent / mesh).with_suffix(".json")]
                    for path in candidates:
                        if path.is_file():
                            lambda_D_m = json.loads(path.read_text()).get("lambda_D_m")
                            if lambda_D_m is not None:
                                break
        self.units = Units(density_m3, electron_temperature_eV, lambda_D_m)

    @cached_property
    def timeseries(self):
        return io.join_csv(self.paths, "diagnostics.csv", self.configs)

    @cached_property
    def surface_ledger(self):
        return io.join_csv(self.paths, "surface.csv", self.configs)

    @cached_property
    def reservoir(self):
        return io.join_csv(self.paths, "reservoir.csv", self.configs)

    @cached_property
    def sheath(self):
        return io.join_csv(self.paths, "sheath.csv", self.configs)

    @cached_property
    def load_balance(self):
        return io.join_csv(self.paths, "load_balance.csv", self.configs)

    def surface_history(self, tag, *, species=None):
        return io.surface_history(self.surface_ledger, tag, self.config.get("dt", np.nan), species)

    def plot(self, **kwargs):
        return self.timeseries.plot(**kwargs)

    def __repr__(self):
        return f"Run(paths={self.paths!r}, states={len(self.states)})"


def open(path_or_paths, **kwargs):
    """Open directories as a Run, or an HDF5/XDMF path as a lazy State."""
    if isinstance(path_or_paths, (str, Path)) and Path(path_or_paths).is_file():
        if kwargs:
            raise TypeError("unit references belong to Run or Units, not a standalone State")
        return State(path_or_paths)
    return Run(path_or_paths, **kwargs)
