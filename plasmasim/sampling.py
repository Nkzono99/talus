"""Tetrahedral P1 interpolation and geometric cuts (no grid interpolation)."""
from __future__ import annotations

from dataclasses import dataclass
from functools import cached_property
from itertools import product

import numpy as np

EDGES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))


def axis_index(axis):
    if axis in (0, 1, 2):
        return int(axis)
    if axis in ("x", "y", "z"):
        return "xyz".index(axis)
    raise ValueError("axis must be x, y, z or 0, 1, 2")


def plane_basis(normal):
    normal = np.asarray(normal, dtype=float)
    if normal.shape != (3,) or not np.all(np.isfinite(normal)) or np.linalg.norm(normal) == 0:
        raise ValueError("plane normal must be a finite nonzero 3-vector")
    normal = normal / np.linalg.norm(normal)
    # Familiar axis-aligned views: xy, xz, yz.
    axis = int(np.argmax(np.abs(normal)))
    if np.count_nonzero(normal) == 1:
        others = [i for i in range(3) if i != axis]
        return normal, np.eye(3)[others[0]], np.eye(3)[others[1]]
    u = np.cross(normal, np.eye(3)[np.argmin(np.abs(normal))])
    u /= np.linalg.norm(u)
    return normal, u, np.cross(normal, u)


@dataclass
class Profile:
    points: np.ndarray
    distance: np.ndarray
    values: np.ndarray
    cell_ids: np.ndarray
    field: str = "phi"

    def plot(self, **kwargs):
        from .plot import profile
        return profile(self, **kwargs)


@dataclass
class PlaneSlice:
    """Triangles cut from tetrahedra; vertex values retain the exact linear field."""
    triangles: np.ndarray
    values: np.ndarray
    cell_ids: np.ndarray
    origin: np.ndarray
    normal: np.ndarray
    u: np.ndarray
    v: np.ndarray
    field: str = "phi"

    @property
    def xy(self):
        relative = self.triangles - self.origin
        return np.stack((relative @ self.u, relative @ self.v), axis=-1)

    @property
    def areas(self):
        return np.linalg.norm(np.cross(self.triangles[:, 1] - self.triangles[:, 0],
                                       self.triangles[:, 2] - self.triangles[:, 0]), axis=1) / 2

    @property
    def integral(self):
        return np.einsum("i,i...->...", self.areas, self.values.mean(axis=1))

    @property
    def mean(self):
        area = self.areas.sum()
        return self.integral / area if area else np.nan

    def plot(self, **kwargs):
        from .plot import slice_plot
        return slice_plot(self, **kwargs)


class Mesh:
    def __init__(self, points, cell_ids, vertices, material, field_dof=None,
                 periodic=(False, False, False), bounds=None, nodes=None):
        self.points = np.asarray(points, dtype=float)
        self.cell_ids = np.asarray(cell_ids)
        self.vertices = np.asarray(vertices)
        self.material = np.asarray(material)
        self.field_dof = field_dof
        self.nodes = nodes
        self.periodic = tuple(periodic)
        if self.points.shape != (len(self.cell_ids), 4, 3) or not np.all(np.isfinite(self.points)):
            raise ValueError("mesh points must be finite with shape (cells, 4, 3)")
        if not len(self.cell_ids):
            raise ValueError("empty tetrahedral mesh")
        self.bounds = np.asarray(bounds if bounds is not None else
                                 [self.points.min(axis=(0, 1)), self.points.max(axis=(0, 1))])

    @cached_property
    def _matrices(self):
        return (self.points[:, 1:] - self.points[:, :1]).transpose(0, 2, 1)

    @cached_property
    def volumes(self):
        return np.abs(np.linalg.det(self._matrices)) / 6

    @cached_property
    def _inverse(self):
        try:
            return np.linalg.inv(self._matrices)
        except np.linalg.LinAlgError as exc:
            raise ValueError("mesh contains a degenerate tetrahedron") from exc

    @cached_property
    def _tree(self):
        """AABB hierarchy: robust for stretched/graded cells, without a nearest-k guess."""
        lo, hi = self.points.min(axis=1), self.points.max(axis=1)
        centres = (lo + hi) / 2

        def build(indices):
            lower, upper = lo[indices].min(axis=0), hi[indices].max(axis=0)
            if len(indices) <= 24:
                return lower, upper, indices, None
            axis = np.argmax(np.ptp(centres[indices], axis=0))
            indices = indices[np.argsort(centres[indices, axis], kind="stable")]
            mid = len(indices) // 2
            return lower, upper, build(indices[:mid]), build(indices[mid:])

        return build(np.arange(len(self.points)))

    def wrap(self, points):
        points = np.asarray(points, dtype=float).copy()
        for axis, periodic in enumerate(self.periodic):
            if periodic:
                lo, hi = self.bounds[:, axis]
                points[..., axis] = lo + (points[..., axis] - lo) % (hi - lo)
        return points

    def locate(self, points, *, periodic=True, tolerance=1e-11):
        """Return cell row and four barycentric weights; outside rows are -1/NaN."""
        points = np.asarray(points, dtype=float)
        if points.shape[-1:] != (3,) or not np.all(np.isfinite(points)):
            raise ValueError("points must be finite with trailing dimension 3")
        shape = points.shape[:-1]
        queries = (self.wrap(points) if periodic else points).reshape(-1, 3)
        indices = np.full(len(queries), -1, dtype=int)
        weights = np.full((len(queries), 4), np.nan)
        epsilon = tolerance * max(float(np.ptp(self.bounds, axis=0).max()), 1.)
        tree, inverse = self._tree, self._inverse
        for i, point in enumerate(queries):
            stack = [tree]
            while stack:
                lower, upper, left, right = stack.pop()
                if np.any(point < lower - epsilon) or np.any(point > upper + epsilon):
                    continue
                if right is not None:
                    stack.extend((right, left))
                    continue
                w123 = np.einsum("ijk,ik->ij", inverse[left], point - self.points[left, 0])
                w = np.column_stack((1 - w123.sum(axis=1), w123))
                hits = np.flatnonzero(np.all((w >= -tolerance) & (w <= 1 + tolerance), axis=1))
                if len(hits):
                    j = hits[0]
                    indices[i], weights[i] = left[j], w[j]
                    break
        return indices.reshape(shape), weights.reshape(shape + (4,))

    def sample(self, values, points, *, location="node", outside="nan", periodic=True):
        if outside not in ("nan", "raise") or location not in ("node", "cell"):
            raise ValueError("outside must be nan/raise; location must be node/cell")
        values = np.asarray(values)
        cells, weights = self.locate(points, periodic=periodic)
        shape, flat = cells.shape, cells.ravel()
        valid = flat >= 0
        if outside == "raise" and not np.all(valid):
            raise ValueError(f"{np.count_nonzero(~valid)} point(s) outside the tetrahedral domain")
        tail = values.shape[2:] if location == "node" else values.shape[1:]
        result = np.full((len(flat),) + tail, np.nan)
        if location == "node":
            result[valid] = np.einsum("ij,ij...->i...", weights.reshape(-1, 4)[valid], values[flat[valid]])
        else:
            result[valid] = values[flat[valid]]
        return result.reshape(shape + tail)

    def line(self, values, start, end, *, n=201, location="node", field="phi", **kwargs):
        if not isinstance(n, (int, np.integer)) or n < 2:
            raise ValueError("line sample count n must be an integer >= 2")
        start, end = np.asarray(start, dtype=float), np.asarray(end, dtype=float)
        if start.shape != (3,) or end.shape != (3,):
            raise ValueError("start and end must be 3-vectors")
        points = np.linspace(start, end, n)
        cells, _ = self.locate(points, periodic=kwargs.get("periodic", True))
        ids = np.full(n, -1, dtype=np.int64)
        ids[cells >= 0] = self.cell_ids[cells[cells >= 0]]
        return Profile(points, np.linspace(0, np.linalg.norm(end - start), n),
                       self.sample(values, points, location=location, **kwargs), ids, field)

    def cut(self, values, *, axis="z", value=None, origin=None, normal=None,
            location="node", field="phi", material=None):
        """Intersect tetrahedra with a plane, triangulate each convex cut exactly.

        Coplanar shared faces are emitted once, including at mesh boundaries.
        Material can restrict the cut, e.g. material=1 for plasma-only averages.
        """
        if normal is None:
            index = axis_index(axis)
            normal = np.eye(3)[index]
            origin = np.zeros(3)
            origin[index] = self.bounds[:, index].mean() if value is None else value
        elif origin is None:
            raise ValueError("an arbitrary normal also requires origin")
        origin = np.asarray(origin, dtype=float)
        if origin.shape != (3,) or not np.all(np.isfinite(origin)):
            raise ValueError("plane origin must be a finite 3-vector")
        normal, u, v = plane_basis(normal)
        values = np.asarray(values)
        distance = (self.points - origin) @ normal
        scale = max(float(np.ptp(self.bounds, axis=0).max()), 1.)
        tol = 64 * np.finfo(float).eps * scale
        mask = (distance.min(axis=1) <= tol) & (distance.max(axis=1) >= -tol)
        if material is not None:
            mask &= np.isin(self.material, np.atleast_1d(material))
        triangles, result, ids, seen = [], [], [], set()
        eye = np.eye(4)
        for ci in np.flatnonzero(mask):
            d, points = distance[ci], self.points[ci]
            positions, bary = [], []
            for j in range(4):
                if abs(d[j]) <= tol:
                    positions.append(points[j])
                    bary.append(eye[j])
            for a, b in EDGES:
                if (d[a] < -tol and d[b] > tol) or (d[b] < -tol and d[a] > tol):
                    t = d[a] / (d[a] - d[b])
                    positions.append(points[a] + t * (points[b] - points[a]))
                    bary.append(eye[a] + t * (eye[b] - eye[a]))
            if len(positions) < 3:
                continue
            positions, bary = np.asarray(positions), np.asarray(bary)
            key = tuple(sorted(tuple(x) for x in np.rint((positions - self.bounds[0]) / tol).astype(np.int64)))
            if key in seen:
                continue
            seen.add(key)
            relative = positions - positions.mean(axis=0)
            order = np.argsort(np.arctan2(relative @ v, relative @ u))
            positions, bary = positions[order], bary[order]
            nodal = (np.einsum("ij,j...->i...", bary, values[ci]) if location == "node" else
                     np.broadcast_to(values[ci], (len(positions),) + values.shape[1:]))
            for j in range(1, len(positions) - 1):
                tri = positions[[0, j, j + 1]]
                if np.linalg.norm(np.cross(tri[1] - tri[0], tri[2] - tri[0])) <= tol**2:
                    continue
                triangles.append(tri)
                result.append(nodal[[0, j, j + 1]])
                ids.append(self.cell_ids[ci])
        tail = values.shape[2:] if location == "node" else values.shape[1:]
        return PlaneSlice(np.asarray(triangles).reshape(-1, 3, 3),
                          np.asarray(result).reshape((-1, 3) + tail), np.asarray(ids, dtype=np.int64),
                          origin, normal, u, v, field)

    def horizontal_average(self, values, heights, *, axis="z", location="node", material=1):
        """Area-weighted exact integral of each P1 cut; no voxel/grid sampling."""
        heights = np.atleast_1d(np.asarray(heights, dtype=float))
        means, areas = [], []
        for height in heights:
            section = self.cut(values, axis=axis, value=height, location=location, material=material)
            means.append(section.mean)
            areas.append(section.areas.sum())
        return heights, np.asarray(means), np.asarray(areas)

    def slab_volumes(self, edges, *, axis="z", material=1):
        """Exact plasma volume per bin via piecewise-quadratic cut areas.

        Split at vertex heights, then two-point Gauss integration. This is intended
        for bounded profile analysis; on a large irregular mesh it can be costly.
        """
        index = axis_index(axis)
        edges = np.asarray(edges, dtype=float)
        if edges.ndim != 1 or len(edges) < 2 or np.any(np.diff(edges) <= 0):
            raise ValueError("density bin edges must be strictly increasing")
        levels = np.unique(self.points[:, :, index])
        result = np.zeros(len(edges) - 1)
        zeros = np.zeros(len(self.points))
        for i, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])):
            breaks = np.r_[lo, levels[(levels > lo) & (levels < hi)], hi]
            for a, b in zip(breaks[:-1], breaks[1:]):
                for sign in (-1, 1):
                    height = (a + b) / 2 + sign * (b - a) / (2 * np.sqrt(3))
                    section = self.cut(zeros, axis=index, value=height, location="cell", material=material)
                    result[i] += (b - a) / 2 * section.areas.sum()
        return result

    def periodic_shifts(self, images=0, normal=None):
        if not isinstance(images, (int, np.integer)) or images < 0:
            raise ValueError("periodic images must be a nonnegative integer")
        lengths = self.bounds[1] - self.bounds[0]
        for multiple in product(*(range(-images, images + 1) if p else (0,) for p in self.periodic)):
            shift = np.asarray(multiple) * lengths
            if normal is None or abs(np.dot(shift, normal)) < 1e-12 * max(1., float(lengths.max())):
                yield shift
