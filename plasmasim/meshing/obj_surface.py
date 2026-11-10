"""Read closed, orientable polygonal OBJ shells (geometry only).

No hole filling, smoothing, approximate welding, or unit conversion is implicit.
Exactly coincident vertices are welded, including duplicated texture seams.
"""
from collections import defaultdict, deque
from dataclasses import dataclass
from pathlib import Path

import numpy as np


@dataclass
class Surface:
    vertices: np.ndarray
    faces: list[list[int]]
    shells: list[list[int]]
    volumes: list[float]


def _check_polygon(points, label):
    """Reject degenerate, nonplanar, or self-crossing planar polygons."""
    points = points - points[0]
    scale = float(np.max(np.linalg.norm(points, axis=1)))
    if scale == 0:
        raise ValueError(f"{label}: degenerate face")
    points = points / scale
    normal = np.sum(np.cross(points, np.roll(points, -1, axis=0)), axis=0)
    length = np.linalg.norm(normal)
    if length < 1e-12:
        raise ValueError(f"{label}: degenerate or self-crossing face")
    normal /= length
    if np.max(np.abs(points @ normal)) > 1e-8:
        raise ValueError(f"{label}: nonplanar polygon; triangulate it in the source model")
    xy = np.delete(points, int(np.argmax(np.abs(normal))), axis=1)

    def cross(a, b, c):
        u, v = b - a, c - a
        return u[0] * v[1] - u[1] * v[0]

    def on_segment(a, b, c):
        return (abs(cross(a, b, c)) <= 1e-12
                and np.all(c >= np.minimum(a, b) - 1e-12)
                and np.all(c <= np.maximum(a, b) + 1e-12))

    n = len(xy)
    for i in range(n):
        a, b = xy[i], xy[(i + 1) % n]
        if np.linalg.norm(b - a) < 1e-12:
            raise ValueError(f"{label}: zero length edge")
        for j in range(i + 1, n):
            if j == i + 1 or (i == 0 and j == n - 1):
                continue
            c, d = xy[j], xy[(j + 1) % n]
            crossing = (cross(a, b, c) * cross(a, b, d) < 0
                        and cross(c, d, a) * cross(c, d, b) < 0)
            if crossing or any((on_segment(a, b, c), on_segment(a, b, d),
                                on_segment(c, d, a), on_segment(c, d, b))):
                raise ValueError(f"{label}: self-crossing polygon")


def read_obj(path: Path) -> Surface:
    path = Path(path)
    vertices, faces = [], []
    # Normals, texture coordinates, group names and display materials do not
    # define PIC materials. Free-form geometry/lines/points must not disappear.
    ignored = {"vn", "vt", "o", "g", "s", "usemtl", "mtllib"}
    pending = ""
    for number, raw in enumerate(path.read_text(encoding="utf-8-sig").splitlines(), 1):
        line = pending + raw.split("#", 1)[0].strip()
        if line.endswith("\\"):
            pending = line[:-1] + " "
            continue
        pending = ""
        words = line.split()
        if not words:
            continue
        key, values = words[0], words[1:]
        label = f"{path}:{number}"
        if key == "v":
            if len(values) not in (3, 4):
                raise ValueError(f"{label}: expected v x y z [w]")
            point = np.array([float(v) for v in values])
            if not np.all(np.isfinite(point)) or (len(point) == 4 and point[3] == 0):
                raise ValueError(f"{label}: non-finite vertex or zero homogeneous weight")
            with np.errstate(over="ignore", invalid="ignore"):
                cartesian = point[:3] if len(point) == 3 else point[:3] / point[3]
            if not np.all(np.isfinite(cartesian)):
                raise ValueError(f"{label}: non-finite Cartesian vertex after division by w")
            vertices.append(cartesian)
        elif key == "f":
            if len(values) < 3:
                raise ValueError(f"{label}: face needs at least three vertices")
            face = []
            for value in values:
                fields = value.split("/")
                if len(fields) > 3 or not fields[0]:
                    raise ValueError(f"{label}: invalid face index {value!r}")
                index = int(fields[0])
                index = index - 1 if index > 0 else len(vertices) + index if index < 0 else -1
                if not 0 <= index < len(vertices):
                    raise ValueError(f"{label}: vertex index out of range: {value!r}")
                face.append(index)
            faces.append(face)
        elif key not in ignored:
            raise ValueError(f"{label}: unsupported OBJ record {key!r}; export a polygon mesh")
    if pending:
        raise ValueError(f"{path}: unfinished line continuation")
    if not vertices or not faces:
        raise ValueError(f"{path}: OBJ needs vertices and polygon faces")

    # Weld only exactly equal coordinates; never close a physical gap by tolerance.
    unique, mapping, points = {}, {}, []
    for i, point in enumerate(vertices):
        key = tuple(point)
        if key not in unique:
            unique[key] = len(points)
            points.append(point)
        mapping[i] = unique[key]
    vertices = np.array(points)
    faces = [[mapping[v] for v in face] for face in faces]
    edges, incident, seen = defaultdict(list), defaultdict(set), set()
    for i, face in enumerate(faces):
        label = f"{path}: face {i + 1}"
        if len(set(face)) != len(face):
            raise ValueError(f"{label}: repeated vertex after exact welding")
        signature = tuple(sorted(face))
        if signature in seen:
            raise ValueError(f"{label}: duplicate face")
        seen.add(signature)
        _check_polygon(vertices[face], label)
        for a, b in zip(face, face[1:] + face[:1]):
            edges[min(a, b), max(a, b)].append((i, 1 if a < b else -1))
            incident[a].add(i)
    for edge, uses in edges.items():
        if len(uses) != 2:
            raise ValueError(f"{path}: open or non-manifold edge {edge}: {len(uses)} faces; need 2")
    adjacency = defaultdict(list)
    vertex_links = defaultdict(lambda: defaultdict(set))
    for (a, b), ((i, sign_i), (j, sign_j)) in edges.items():
        adjacency[i].append((j, -sign_i * sign_j))
        adjacency[j].append((i, -sign_i * sign_j))
        for v in (a, b):
            vertex_links[v][i].add(j)
            vertex_links[v][j].add(i)
    for v, neighbors in vertex_links.items():
        visited, stack = set(), [next(iter(neighbors))]
        while stack:
            i = stack.pop()
            if i not in visited:
                visited.add(i)
                stack.extend(neighbors[i] - visited)
        if visited != incident[v]:
            raise ValueError(f"{path}: non-manifold vertex {v}; shells touch at a point")

    signs, shells, volumes = {}, [], []
    for seed in range(len(faces)):
        if seed in signs:
            continue
        signs[seed] = 1
        queue, shell = deque([seed]), []
        while queue:
            i = queue.popleft()
            shell.append(i)
            for j, relation in adjacency[i]:
                expected = signs[i] * relation
                if j in signs and signs[j] != expected:
                    raise ValueError(f"{path}: surface is not orientable")
                if j not in signs:
                    signs[j] = expected
                    queue.append(j)
        for i in shell:
            if signs[i] < 0:
                faces[i].reverse()
        used = sorted({v for i in shell for v in faces[i]})
        origin = vertices[used].mean(axis=0)
        volume = 0.0
        for i in shell:
            p = vertices[faces[i]] - origin
            # Signed fan integration is exact also for concave planar polygons.
            volume += float(np.sum(np.einsum("ij,ij->i", p[1:-1],
                                            np.cross(p[2:], p[0])))) / 6
        span = float(np.max(np.ptp(vertices[used], axis=0)))
        if abs(volume) <= 1e-12 * span**3:
            raise ValueError(f"{path}: closed shell has zero or negligible enclosed volume")
        if volume < 0:
            for i in shell:
                faces[i].reverse()
            volume = -volume
        shells.append(shell)
        volumes.append(volume)
    return Surface(vertices, faces, shells, volumes)
