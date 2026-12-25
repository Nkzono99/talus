"""All on-disk schema knowledge: text, CSV, HDF5 and XDMF.

HDF5 files are opened read-only for a bounded operation and immediately closed.
Constructing a State or Run never loads particle arrays. Extra datasets survive
discovery and can be requested by name; missing optional products stay optional.
"""
from __future__ import annotations

import csv
from collections.abc import Mapping
from contextlib import contextmanager
from pathlib import Path
import re
import shlex
import xml.etree.ElementTree as ET

import numpy as np

EVENTS = ("absorbed", "reflected", "secondary", "photo", "thermal", "escaped", "injected")
EMISSION_EVENTS = ("secondary", "photo", "thermal")
PARTICLE_FIELDS = ("id", "species", "position", "velocity", "weight", "charge", "mass", "cell")


class SchemaError(ValueError):
    """A file is incomplete, unsupported, or internally inconsistent."""


class MissingDataError(KeyError):
    """A requested dataset is absent (including optional legacy products)."""


def scalar(text):
    text = text.strip()
    if text.lower() in ("true", "false"):
        return text.lower() == "true"
    if re.fullmatch(r"[+-]?\d+", text):
        return int(text)
    try:
        return float(text)
    except ValueError:
        if "," in text:
            return tuple(scalar(x) for x in text.split(","))
        return text


def read_key_values(path):
    path = Path(path)
    if not path.exists():
        return {}
    return {key.strip(): scalar(value) for line in path.read_text().splitlines()
            if "=" in line and not line.lstrip().startswith("#")
            for key, value in [line.split("=", 1)]}


def parse_options(text):
    tokens = shlex.split(text, comments=True)
    result = {}
    i = 0
    while i < len(tokens):
        key = tokens[i]
        if not re.match(r"^-[A-Za-z_]", key):
            raise SchemaError(f"Expected a PETSc option, got {key!r}")
        i += 1
        value = True
        if i < len(tokens) and not re.match(r"^-[A-Za-z_]", tokens[i]):
            value = scalar(tokens[i])
            i += 1
        result[key.lstrip("-")] = value
    return result


class Table(Mapping):
    """Column mapping; ``len(table)`` counts columns, ``table.nrows`` counts rows."""

    def __init__(self, columns=None):
        self._data = {k: np.asarray(v) for k, v in (columns or {}).items()}
        lengths = {len(v) for v in self._data.values()}
        if len(lengths) > 1:
            raise SchemaError("Table columns have unequal row counts")
        self.nrows = next(iter(lengths), 0)

    def __getitem__(self, name):
        return self._data[name]

    def __iter__(self):
        return iter(self._data)

    def __len__(self):
        return len(self._data)

    @property
    def columns(self):
        return tuple(self._data)

    def select(self, **criteria):
        keep = np.ones(self.nrows, dtype=bool)
        for key, value in criteria.items():
            keep &= np.isin(self[key], np.atleast_1d(value))
        return Table({k: v[keep] for k, v in self.items()})

    def plot(self, **kwargs):
        from .plot import timeseries
        return timeseries(self, **kwargs)

    def __repr__(self):
        return f"Table(nrows={self.nrows}, columns={self.columns!r})"


def _column(values):
    """Keep uint64 counters exact, including values larger than 2**53."""
    if values and all(isinstance(x, (int, bool)) for x in values):
        dtype = np.uint64 if min(values) >= 0 and max(values) > np.iinfo(np.int64).max else np.int64
        return np.asarray(values, dtype=dtype)
    return np.asarray(values)


def read_csv(path):
    path = Path(path)
    if not path.exists():
        return Table()
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream)
        columns = {name: [] for name in (reader.fieldnames or ())}
        for line, row in enumerate(reader, 2):
            if None in row or any(v is None for v in row.values()):
                raise SchemaError(f"{path}:{line}: incomplete CSV row")
            for key, value in row.items():
                columns[key].append(scalar(value) if value.strip() else np.nan)
    return Table({k: _column(v) for k, v in columns.items()})


def join_csv(directories, filename, configs):
    """Later restart segments replace an old tail; keys include tag and species.

    Keep the old surface ledger boundary row, whose per-step increments describe
    the completed interval (a restarted initial row has zero increments).
    """
    rows, names = {}, []
    for directory, config in zip(directories, configs):
        table = read_csv(directory / filename)
        if not table:
            continue
        for name in table:
            if name not in names:
                names.append(name)
        keys = [k for k in ("step", "tag", "species") if k in table]
        if not keys:
            raise SchemaError(f"{directory / filename}: missing step key")
        boundary = config.get("initial_step")
        if boundary is not None:
            rows = {k: v for k, v in rows.items() if k[0] <= boundary}
        for i in range(table.nrows):
            key = tuple(table[k][i].item() for k in keys)
            if filename == "surface.csv" and key in rows and key[0] == boundary:
                continue
            rows[key] = {k: table[k][i].item() for k in table}
    ordered = [rows[k] for k in sorted(rows)]
    return Table({k: _column([r.get(k, np.nan) for r in ordered]) for k in names})


def resolve_state(path):
    path = Path(path)
    if path.suffix.lower() in (".xdmf", ".xmf"):
        root = ET.parse(path).getroot()
        files = {item.text.strip().split(":", 1)[0] for item in root.findall(".//DataItem")
                 if item.get("Format", "").upper() == "HDF" and item.text}
        if len(files) != 1:
            raise SchemaError(f"{path}: expected a single HDF5 companion, got {sorted(files)}")
        path = path.parent / next(iter(files))
    if not path.is_file():
        raise FileNotFoundError(path)
    return path


class StateReader:
    def __init__(self, path):
        self.path = resolve_state(path)

    @contextmanager
    def handle(self):
        import h5py
        with h5py.File(self.path, "r") as f:
            if "run/schema_step_flags" not in f:
                raise SchemaError(f"{self.path}: missing /run/schema_step_flags")
            version = int(f["run/schema_step_flags"][0])
            if version not in (1, 2):
                raise SchemaError(f"{self.path}: unsupported checkpoint schema {version}")
            if "run/complete" not in f or f["run/complete"][()].tolist() != [1]:
                raise SchemaError(f"{self.path}: incomplete checkpoint (/run/complete)")
            yield f

    def read(self, name, selection=()):
        with self.handle() as f:
            if name not in f:
                raise MissingDataError(f"{self.path}: missing /{name.lstrip('/')} (possibly a legacy checkpoint)")
            return f[name][selection]

    def has(self, name):
        with self.handle() as f:
            return name in f

    def keys(self, group):
        with self.handle() as f:
            return tuple(f[group]) if group in f else ()

    def inventory(self):
        with self.handle() as f:
            result = {}
            f.visititems(lambda name, obj: result.update({name: (obj.shape, str(obj.dtype))})
                         if hasattr(obj, "shape") else None)
            return result

    def metadata(self):
        with self.handle() as f:
            flags, params = f["run/schema_step_flags"][()], f["run/parameters"][()]
            return {"schema": int(flags[0]), "step": int(flags[1]), "time": float(params[5]),
                    "dt": float(params[0]), "epsilon": float(params[1]),
                    "voltage_bottom": float(params[2]), "voltage_top": float(params[3]),
                    "material_epsilon": ([float(x) for x in f["run/material_epsilon"][()]]
                                         if "run/material_epsilon" in f else []),
                    # Of volume tags 2, 3, ...; empty where no dielectric conducts.
                    **{name: ([float(x) for x in f["run/" + name][()]] if "run/" + name in f else [])
                       for name in ("conductivity", "surface_conductivity")}}

    def physics(self):
        if not self.has("configuration/physics_options"):
            return {}
        return parse_options(bytes(self.read("configuration/physics_options")).decode())

    def mesh_arrays(self):
        # Repeated geometric vertices preserve periodic images; field_dof maps
        # them to the (possibly identified) P1 unknowns in nodes/potential.
        with self.handle() as f:
            required = ("cells/id", "cells/points", "cells/vertex", "cells/material")
            for name in required:
                if name not in f:
                    raise MissingDataError(f"{self.path}: missing /{name}")
            result = dict(points=f["cells/points"][()].reshape(-1, 4, 3),
                          cell_ids=f["cells/id"][()], vertices=f["cells/vertex"][()],
                          material=f["cells/material"][()])
            result["field_dof"] = f["cells/field_dof"][()] if "cells/field_dof" in f else None
            result["periodic"] = tuple(bool(x) for x in f["configuration/mesh"][3:6])
            result["bounds"] = f["configuration/bounds_hmin"][:6].reshape(2, 3)
            result["nodes"] = f["nodes/position"][()] if "nodes/position" in f else None
            return result

    def cell_phi(self):
        if self.has("cells/potential"):
            return self.read("cells/potential").reshape(-1, 4)
        return self.read("nodes/potential")[self.read("cells/field_dof")]

    def field_values(self, name):
        return self.read({"phi": "nodes/potential", "E": "cells/electric"}[name])

    def floating(self):
        with self.handle() as f:
            names = ("floating_tags", "floating_charge", "floating_potential")
            present = [f"run/{name}" in f for name in names]
            if any(present) and not all(present):
                raise SchemaError(f"{self.path}: incomplete /run/floating_* datasets")
            if not any(present):
                return Table({"tag": np.array([], dtype=int), "charge": [], "potential": []})
            return Table({key: f[f"run/{name}"][()] for key, name in zip(("tag", "charge", "potential"), names)})

    def validate_xdmf(self):
        path = self.path.with_suffix(".xdmf")
        if not path.exists():
            raise FileNotFoundError(path)
        root = ET.parse(path).getroot()
        with self.handle() as f:
            for item in root.findall(".//DataItem"):
                if item.get("Format", "").upper() != "HDF":
                    continue
                filename, dataset = item.text.strip().split(":", 1)
                if (path.parent / filename).resolve() != self.path.resolve():
                    raise SchemaError(f"{path}: references a different state: {filename}")
                if dataset not in f or tuple(map(int, item.get("Dimensions", "").split())) != f[dataset].shape:
                    raise SchemaError(f"{path}: invalid dataset/dimensions for {dataset}")
        return path

    def particle_count(self, species=None, chunk_size=65536):
        if int(chunk_size) != chunk_size or chunk_size < 1:
            raise ValueError("chunk_size must be a positive integer")
        chunk_size = int(chunk_size)
        with self.handle() as f:
            if "particles/id" not in f:
                raise MissingDataError(f"{self.path}: missing /particles/id")
            n = len(f["particles/id"])
            if species is None:
                return n
            return sum(int(np.isin(f["particles/species"][i:i + chunk_size], species).sum())
                       for i in range(0, n, chunk_size))

    def iter_particles(self, species=None, stride=1, fields=PARTICLE_FIELDS, chunk_size=65536):
        if int(stride) != stride or stride < 1 or int(chunk_size) != chunk_size or chunk_size < 1:
            raise ValueError("stride and chunk_size must be positive integers")
        stride, chunk_size = int(stride), int(chunk_size)
        with self.handle() as f:
            for name in fields:
                if f"particles/{name}" not in f:
                    raise MissingDataError(f"{self.path}: missing /particles/{name}")
            if "particles/id" not in f:
                raise MissingDataError(f"{self.path}: missing /particles/id")
            n, seen = len(f["particles/id"]), 0
            for start in range(0, n, chunk_size):
                stop = min(n, start + chunk_size)
                keep = (np.arange(stop - start) if species is None else
                        np.flatnonzero(np.isin(f["particles/species"][start:stop], species)))
                selected = keep[(np.arange(len(keep)) + seen) % stride == 0] + start
                seen += len(keep)
                if len(selected):
                    # Selection is increasing, unique, and bounded by chunk_size.
                    # Slice a chunk once; avoid h5py's expensive large fancy reads.
                    yield {name: f[f"particles/{name}"][start:stop][selected - start] for name in fields}

    def particle_shapes(self, fields):
        with self.handle() as f:
            return {k: (f[f"particles/{k}"].shape[1:], f[f"particles/{k}"].dtype) for k in fields}

    def comparison_items(self, include_particles=True):
        """Physical datasets in ID order, one array at a time; no partition data.

        Neighbor and particle-cell indices address checkpoint rows; translate to
        cell IDs. Field DOFs address nodes rows; translate to representative vertex
        IDs. Surface IDs encode cell row*4+face, so use (cell ID, local face).
        """
        with self.handle() as f:
            ids = f["cells/id"][()]
            order = {"cells": _unique_order(ids, "cells/id")}
            node_ids = f["nodes/vertex"][()]
            order["nodes"] = _unique_order(node_ids, "nodes/vertex")
            if include_particles and "particles/id" in f:
                order["particles"] = _unique_order(f["particles/id"][()], "particles/id")
            surface_ids = None
            if "surface/id" in f:
                # Mixing signed int64 cell IDs with uint64 face IDs would promote
                # to float64 and lose exactness above 2**53.
                local_face = (f["surface/id"][()] % 4).astype(np.int64)
                surface_ids = np.column_stack((f["surface/cell_id"][()], local_face))
                order["surface"] = np.lexsort((surface_ids[:, 1], surface_ids[:, 0]))
                if len(surface_ids) > 1 and np.any(np.all(np.diff(surface_ids[order["surface"]], axis=0) == 0, axis=1)):
                    raise SchemaError("duplicate surface IDs")
            omitted = {"cells/connectivity", "cells/surface_offset", "surface/connectivity"}
            surface_metadata = {"schema", "window", "average_valid"}
            for group in ("cells", "configuration", "nodes", "particles", "run", "surface"):
                if group not in f or (group == "particles" and not include_particles):
                    continue
                for name in sorted(f[group]):
                    key = f"{group}/{name}"
                    if key in omitted:
                        continue
                    a = f[key][()]
                    if key == "run/events":
                        a = np.delete(a, 2)  # MPI migrations depend on rank count.
                    if key == "cells/neighbor" or key == "particles/cell":
                        a = a.copy()
                        mask = a >= 0
                        a[mask] = ids[a[mask]]
                    if key in ("cells/field_dof", "surface/node_dof"):
                        a = node_ids[a]
                    if group == "cells" and name in ("points", "potential"):
                        a = a.reshape((len(ids), 4) + a.shape[1:])
                    if group == "surface" and name not in surface_metadata:
                        nf = len(surface_ids) if surface_ids is not None else 0
                        if name == "id":
                            a = surface_ids
                        elif name == "points" or name.startswith("node_"):
                            a = a.reshape((nf, 3) + a.shape[1:])
                    if group in order and not (group == "surface" and name in surface_metadata):
                        a = a[order[group]]
                    yield key, a


def _unique_order(ids, name):
    order = np.argsort(ids, kind="stable")
    if len(ids) > 1 and np.any(ids[order][1:] == ids[order][:-1]):
        raise SchemaError(f"duplicate IDs in {name}")
    return order


class Averages(Mapping):
    """Lazy, bias-corrected EMA fields; absent legacy history stays unavailable.

    Density has shape (cells, species), velocity/temperature (cells, species, 3).
    Temperature is mass times the central second moment of the EMA number
    moments, sampled using the deposition-phase (pre-final-kick) velocities.
    """
    aliases = {"phi": "potential", "E": "electric"}
    metadata_names = {"schema", "species_count", "tau", "start", "every", "W",
                      "last_update_time", "effective_start", "origin_step", "pending_time"}

    def __init__(self, reader):
        self.reader = reader

    @property
    def available(self):
        return self.reader.has("averages")

    @property
    def valid(self):
        return self.available and float(self.reader.read("averages/W")[0]) > 0

    def require_valid(self):
        if not self.valid:
            raise MissingDataError("No valid EMA samples in this state (disabled, not started, or legacy checkpoint)")
        if self.reader.read("averages/schema").tolist() != [1]:
            raise SchemaError("Unsupported EMA schema")

    def __iter__(self):
        return iter(self.reader.keys("averages"))

    def __len__(self):
        return len(self.reader.keys("averages"))

    def __getitem__(self, key):
        key = self.aliases.get(key, key)
        if key not in self.metadata_names:
            self.require_valid()
        a = self.reader.read(f"averages/{key}")
        if key in ("density", "velocity", "temperature", "absorbed_flux", "emitted_flux"):
            ns = int(self.reader.read("averages/species_count")[0])
            a = a.reshape((-1, ns, 3) if key in ("velocity", "temperature") else (-1, ns))
        return a

    def __getattr__(self, key):
        if key.startswith("_"):
            raise AttributeError(key)
        return self[key]

    @property
    def surface(self):
        self.require_valid()
        return Surface(self.reader, average=True)


class Surface(Mapping):
    """Lazy face arrays, including original average validity/window metadata."""

    def __init__(self, reader, mask=None, *, average=False, species=None):
        self.reader, self.mask = reader, mask
        self.average, self.species = average, species

    @property
    def available(self):
        return self.reader.has("surface")

    def __iter__(self):
        if self.average:
            geometry = {"tag", "points", "area", "id", "cell_id", "connectivity", "node_dof", "lit_fraction"}
            return iter(sorted(geometry.intersection(self.reader.keys("surface")) |
                               {"sigma", "potential", "normal_electric_flux", "absorbed_flux", "emitted_flux"}))
        return iter(self.reader.keys("surface"))

    def __len__(self):
        return len(tuple(iter(self)))

    def __getitem__(self, key):
        ema_names = {"sigma": "sigma", "potential": "surface_potential",
                     "normal_electric_flux": "normal_electric_flux",
                     "absorbed_flux": "absorbed_flux", "emitted_flux": "emitted_flux"}
        if self.average and key in ema_names:
            a = Averages(self.reader)[ema_names[key]]
            if key in ("absorbed_flux", "emitted_flux"):
                if self.species is None:
                    if a.shape[1] != 1:
                        raise ValueError("Select a species for an EMA charge-flux surface map")
                    a = a[:, 0]
                else:
                    a = a[:, self.species]
        elif self.average and key not in ("tag", "points", "area", "id", "cell_id", "connectivity",
                                          "node_dof", "lit_fraction"):
            raise MissingDataError(f"No EMA surface quantity {key!r}")
        else:
            a = self.reader.read(f"surface/{key}")
        if key in ("schema", "window", "average_valid"):
            return a
        if key == "points" or key.startswith("node_"):
            a = a.reshape((-1, 3) + a.shape[1:])
        if key in ("absorbed_charge", "emitted_charge", "absorbed_current_average", "emitted_current_average"):
            ns = int(self.reader.read("surface/schema")[1])
            a = a.reshape(-1, ns)
        if self.mask is not None:
            a = a[self.mask]
        return a

    def __getattr__(self, key):
        if key.startswith("_"):
            raise AttributeError(key)
        try:
            return self[key]
        except MissingDataError as exc:
            raise MissingDataError(str(exc)) from exc

    def select(self, tag):
        tags = self.reader.read("surface/tag")
        mask = np.isin(tags, np.atleast_1d(tag))
        if self.mask is not None:
            mask &= self.mask
        return Surface(self.reader, mask, average=self.average, species=self.species)

    def select_species(self, species):
        ns = int(self.reader.read("averages/species_count")[0])
        if not 0 <= int(species) < ns:
            raise ValueError("EMA species index out of range")
        return Surface(self.reader, self.mask, average=self.average, species=int(species))

    @property
    def triangles(self):
        return self["points"]

    @property
    def averages_valid(self):
        if self.average:
            return Averages(self.reader).valid
        return self.available and self.reader.has("surface/average_valid") and bool(self["average_valid"][0])

    def integrated_charge(self, tag=None):
        face = self if tag is None else self.select(tag)
        return float(np.dot(face["sigma"], face["area"]))

    def plot(self, **kwargs):
        from .plot import surface
        return surface(self, **kwargs)


def surface_history(ledger, tag, dt, species=None):
    """Signed deposited charge/current, not induced electrode charge or displacement current."""
    table = ledger.select(tag=tag)
    if species is not None:
        table = table.select(species=species)
    if not table.nrows:
        raise MissingDataError(f"No surface.csv rows for tag {tag}, species={species}")
    steps = np.unique(table["step"])
    rows = {k: [] for k in ("step", "time", "history_complete", "absorbed_charge", "emitted_charge",
                            "absorbed_charge_total", "emitted_charge_total", "net_charge_total", "current")}
    if not np.isfinite(dt) or dt <= 0:
        raise SchemaError("positive dt is required to convert surface step charge to current")
    for step in steps:
        keep = table["step"] == step
        absorbed = table["absorbed_charge"][keep].sum()
        emitted = sum(table[f"{k}_charge"][keep].sum() for k in EMISSION_EVENTS)
        a_total = table["absorbed_charge_total"][keep].sum()
        e_total = sum(table[f"{k}_charge_total"][keep].sum() for k in EMISSION_EVENTS)
        values = (step, table["time"][keep][0], int(np.all(table["history_complete"][keep])),
                  absorbed, emitted, a_total, e_total, a_total - e_total, (absorbed - emitted) / dt)
        for key, value in zip(rows, values):
            rows[key].append(value)
    return Table(rows)
