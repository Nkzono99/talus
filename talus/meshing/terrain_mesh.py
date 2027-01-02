"""Structured Kuhn tetrahedra and mesh checks shared by the terrain backends.

The six-tetrahedra construction and graded layers originate in the review's
shared/mk_mesh.py. Opposite box faces have the same low-to-high diagonal.
"""
import itertools
import math

import gmsh
import numpy as np

from .sized_mesh import FlatElement


def graded(start, end, small, large, ratio):
    """Monotone layers with an exact endpoint, without a tiny final layer."""
    nodes = [start]
    sign = 1 if end > start else -1
    step = small
    while abs(end - nodes[-1]) > 1e-12 * max(1, abs(end), abs(start)):
        step = min(step, large)
        if abs(end - nodes[-1]) < 1.5 * step:
            nodes.append(end)
            break
        nodes.append(nodes[-1] + sign * step)
        step *= ratio
    return np.array(nodes)


def uniform(start, end, size, label):
    count = (end - start) / size
    if not math.isclose(count, round(count), abs_tol=1e-8, rel_tol=1e-10):
        raise ValueError(f"{label}: extent must be an integer multiple of mesh.dx")
    return np.linspace(start, end, round(count) + 1)


def kuhn(scene):
    """Return points, positive tets/materials, tagged faces and periodic faces."""
    d, sizing, ground = scene['domain'], scene['mesh'], scene['ground']
    dx = sizing['dx']
    # Bound the allocation before constructing even the coordinate vectors.
    lower_count = ((d['x'][1] - d['x'][0]) / dx * (d['y'][1] - d['y'][0]) / dx *
                   (d['z_top'] - d['z_bottom']) / (sizing['bulk_size'] if sizing['z_grading'] else dx))
    if not math.isfinite(lower_count) or 6 * lower_count > sizing['max_tets']:
        raise ValueError('Kuhn grid exceeds mesh.max_tets; increase mesh.dx or the explicit limit')
    xs, ys = [uniform(*d[key], dx, f'domain.{key}') for key in ('x', 'y')]
    for f in scene['features']:
        for axis, nodes in enumerate((xs, ys)):
            for wall in (f['bounds'][axis], f['bounds'][axis + 2]):
                if np.min(abs(nodes - wall)) > 1e-9 * max(1, abs(wall)):
                    raise ValueError(f"{f['name']}: Kuhn feature walls must lie on mesh.dx nodes")
    floor = min([0.] + [-f['depth'] if 'depth' in f else min(0, f['height'])
                        for f in scene['features']])
    fine = max([sizing['fine_height']] + [f.get('height', 0) for f in scene['features']])
    if sizing['z_grading']:
        mid = uniform(floor, fine, dx, 'mesh.fine_height / feature depth')
        zs = np.concatenate((graded(floor, d['z_bottom'], dx, sizing['bulk_size'],
                                     sizing['solid_growth'])[::-1][:-1], mid[:-1],
                             graded(fine, d['z_top'], dx, sizing['bulk_size'], sizing['growth'])))
    else:
        zs = uniform(d['z_bottom'], d['z_top'], dx, 'domain.z')
    for height in [0.] + [-f['depth'] if 'depth' in f else f['height'] for f in scene['features']]:
        if np.min(abs(zs - height)) > 1e-9 * max(1, abs(height)):
            raise ValueError('Kuhn ground and feature heights must lie on mesh.dx nodes')
    nx, ny, nz = len(xs) - 1, len(ys) - 1, len(zs) - 1
    if 6 * nx * ny * nz > sizing['max_tets']:
        raise ValueError('Kuhn grid exceeds mesh.max_tets; increase mesh.dx or the explicit limit')
    cx, cy, cz = [(a[:-1] + a[1:]) / 2 for a in (xs, ys, zs)]
    X, Y = np.meshgrid(cx, cy, indexing='ij')
    heights = np.zeros_like(X)
    for f in scene['features']:
        a, b, c, e = f['bounds']
        inside = (X > a) & (X < c) & (Y > b) & (Y < e)
        heights[inside] = -f['depth'] if 'depth' in f else f['height']
    mat = np.where(cz[None, None, :] < heights[:, :, None],
                   2 if ground['kind'] == 'dielectric' else 0, 1)
    nid = lambda i, j, k: i + (nx + 1) * (j + (ny + 1) * k)
    I, J, K = np.meshgrid(np.arange(nx), np.arange(ny), np.arange(nz), indexing='ij')
    keep = mat.ravel() != 0
    tets = []
    for perm in itertools.permutations(range(3)):
        offset, offsets = [0, 0, 0], [(0, 0, 0)]
        for axis in perm:
            offset = list(offset)
            offset[axis] = 1
            offsets.append(tuple(offset))
        ids = [nid(I + a, J + b, K + c).ravel()[keep] for a, b, c in offsets]
        if np.linalg.det(np.eye(3)[list(perm)]) < 0:
            ids[2], ids[3] = ids[3], ids[2]
        tets.append(np.stack(ids, axis=1))
    tets = np.concatenate(tets)
    materials = np.tile(mat.ravel()[keep], 6)
    triangles, tags, periodic_faces = [], [], {0: [[], []], 1: [[], []]}

    def quad(axis, plane, mask, tag, periodic_side=None):
        other = [a for a in range(3) if a != axis]
        indices = np.indices(mask.shape)
        corners = []
        for da, db in ((0, 0), (1, 0), (1, 1), (0, 1)):
            ijk = [None] * 3
            ijk[axis] = plane
            ijk[other[0]] = indices[0][mask] + da
            ijk[other[1]] = indices[1][mask] + db
            corners.append(nid(*ijk))
        faces = np.concatenate([np.stack([corners[i] for i in tri], axis=1)
                                for tri in ((0, 1, 2), (0, 2, 3))])
        if periodic_side is not None:
            periodic_faces[axis][periodic_side].append(faces)
        elif len(faces):
            triangles.append(faces)
            tags.append(np.full(len(faces), tag, dtype=int))

    for axis, count in enumerate((nx, ny, nz)):
        for side, plane in enumerate((0, count)):
            boundary = np.take(mat, 0 if side == 0 else count - 1, axis=axis)
            if axis < 2 and d['periodic'][axis]:
                quad(axis, plane, boundary != 0, 0, side)
            else:
                tag = 20 if axis < 2 else ground['bottom_tag'] if side == 0 else d['top_tag']
                quad(axis, plane, boundary != 0, tag)
        for plane in range(1, count):
            a, b = np.take(mat, plane - 1, axis=axis), np.take(mat, plane, axis=axis)
            interface = (a != b) & (a != 0) & (b != 0)
            quad(axis, plane, interface, 30)
            wall = (a != b) & ((a == 0) | (b == 0))
            quad(axis, plane, wall, ground['boundary_tag'])
    X, Y, Z = np.meshgrid(xs, ys, zs, indexing='ij')
    points = np.stack([a.ravel('F') for a in (X, Y, Z)], axis=1)
    triangles = np.concatenate(triangles)
    tags = np.concatenate(tags)
    used = np.unique(tets)
    remap = np.full(len(points), -1, dtype=int)
    remap[used] = np.arange(len(used))
    periodic_faces = {a: [remap[np.concatenate(p)] if p else np.empty((0, 3), int)
                           for p in sides] for a, sides in periodic_faces.items()}
    return (points[used], remap[tets], materials, remap[triangles], tags, periodic_faces,
            {'x_nodes': xs.tolist(), 'y_nodes': ys.tolist(), 'z_nodes': zs.tolist(),
             'z_layers': nz, 'nxy': [nx, ny]})


def check_periodic(points, faces, enabled):
    """Check the solver's geometric bijection and triangle contract, without $Periodic."""
    lo, hi = points.min(axis=0), points.max(axis=0)
    tolerance = 1e-10 * np.linalg.norm(hi - lo)
    result = {}
    for axis in range(2):
        if not enabled[axis]:
            continue
        low_faces, high_faces = faces[axis]
        low, high = [np.unique(f) for f in (low_faces, high_faces)]
        if len(low) == 0 or len(low) != len(high):
            raise ValueError('periodic planes have different node sets')
        other = [a for a in range(3) if a != axis]
        bins = {}
        for v in low:
            key = tuple(np.rint((points[v, other] - lo[other]) / tolerance).astype(np.int64))
            bins.setdefault(key, []).append(int(v))
        mapping, errors = {}, []
        for v in high:
            key = np.rint((points[v, other] - lo[other]) / tolerance).astype(np.int64)
            matches = [u for da, db in itertools.product((-1, 0, 1), repeat=2)
                       for u in bins.get((key[0] + da, key[1] + db), [])
                       if np.max(abs(points[v, other] - points[u, other])) < tolerance]
            if len(matches) != 1:
                raise ValueError('periodic planes need matching geometric nodes (not just matching counts)')
            mapping[int(v)] = matches[0]
            errors.append(float(np.max(abs(points[v, other] - points[matches[0], other]))))
        if len(set(mapping.values())) != len(low):
            raise ValueError('periodic node map is not bijective')
        a = {tuple(sorted(f)) for f in low_faces}
        b = {tuple(sorted(mapping[int(v)] for v in f)) for f in high_faces}
        if a != b or len(a) != len(low_faces) or len(b) != len(high_faces):
            raise ValueError('periodic planes need matching triangle connectivity')
        result['xy'[axis]] = {'node_pairs': len(low), 'triangle_pairs': len(a),
                              'max_coordinate_error': max(errors), 'tolerance': float(tolerance)}
    return result


def measure(points, tets, materials, triangles, tags, minimum):
    volumes = np.empty(len(tets))
    for start in range(0, len(tets), 50000):
        x = points[tets[start:start + 50000]]
        det = np.einsum('ij,ij->i', x[:, 1] - x[:, 0],
                        np.cross(x[:, 2] - x[:, 0], x[:, 3] - x[:, 0]))
        scale = np.max(np.linalg.norm(x[:, 1:] - x[:, :1], axis=2), axis=1)
        if np.any(~np.isfinite(det)) or np.any(det <= 1e-12 * scale**3):
            raise ValueError('inverted or ill-conditioned tetrahedra')
        volumes[start:start + len(x)] = det / 6
    # A discrete model measures exactly the tets that will be written, in both modes.
    gmsh.model.add('terrain_quality')
    entity = gmsh.model.addDiscreteEntity(3)
    gmsh.model.mesh.addNodes(3, entity, np.arange(1, len(points) + 1), points.ravel())
    gmsh.model.mesh.addElementsByType(entity, 4, np.arange(1, len(tets) + 1), (tets + 1).ravel())
    quality = gmsh.model.mesh.getElementQualities(np.arange(1, len(tets) + 1), 'minSICN')
    qmin = float(quality.min())
    if not np.all(np.isfinite(quality)) or qmin < minimum:
        raise FlatElement(qmin, minimum, points[tets[np.argmin(quality)]])
    x = points[triangles]
    areas = np.linalg.norm(np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]), axis=1) / 2
    present = sorted({1, 2} | set(np.unique(materials).tolist()))
    return {'nodes': len(points), 'tets': len(tets),
            'plasma_tets': int(np.count_nonzero(materials == 1)),
            'solid_tets': int(np.count_nonzero(materials != 1)), 'tris': len(triangles),
            'tetrahedra': {str(m): int(np.count_nonzero(materials == m)) for m in present},
            'volume': {str(m): float(volumes[materials == m].sum()) for m in present},
            'plasma_volume': float(volumes[materials == 1].sum()), 'min_sicn': qmin,
            'tag_areas': {str(t): float(areas[tags == t].sum()) for t in np.unique(tags)},
            'boundary_triangles': {str(t): int(np.count_nonzero(tags == t)) for t in np.unique(tags)}}


def write_msh(path, points, tets, materials, triangles, tags):
    """Write only used nodes, physical boundary/interface triangles and linear tets."""
    with open(path, 'w') as f:
        f.write(f'$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n{len(points)}\n')
        np.savetxt(f, np.column_stack((np.arange(1, len(points) + 1), points)),
                   fmt=['%d', '%.17g', '%.17g', '%.17g'])
        f.write(f'$EndNodes\n$Elements\n{len(triangles) + len(tets)}\n')
        for offset in range(0, len(triangles), 50000):
            tri, tag = triangles[offset:offset + 50000], tags[offset:offset + 50000]
            n = len(tri)
            np.savetxt(f, np.column_stack((np.arange(offset + 1, offset + n + 1),
                        np.full(n, 2), np.full(n, 2), tag, tag, tri + 1)), fmt='%d')
        for offset in range(0, len(tets), 50000):
            tet, mat = tets[offset:offset + 50000], materials[offset:offset + 50000]
            n, start = len(tet), len(triangles) + offset + 1
            np.savetxt(f, np.column_stack((np.arange(start, start + n), np.full(n, 4),
                        np.full(n, 2), mat, mat, tet + 1)), fmt='%d')
        f.write('$EndElements\n')
