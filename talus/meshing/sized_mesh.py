"""Gmsh meshes from the sizes on the surfaces, refined where the electric field needs it, with the tetrahedra improved at the end."""
import gmsh
import numpy as np

from .adapt import Field

GROWTH = .4      # largest change of size per length that the error may ask for
LARGER = 1.2     # Gmsh makes tetrahedra with the mean volume 0.2 h^3 for the size h, that of the regular one with the edge 1.2 h
PASSES = 3       # further meshes at most
IMPROVED = .88   # the improvement of the tetrahedra at the end leaves about this part of the error
MARGIN = 1.2     # a mesh made for an error e has about 1.1 e, since the tetrahedra scatter around their size


class FlatElement(ValueError):
    """A tetrahedron below mesh.min_sicn. corners: its four points, in the unit of the mesh; text() names the place in another unit."""
    def __init__(self, quality, minimum, corners):
        self.quality, self.minimum, self.corners = quality, minimum, np.asarray(corners).reshape(4, 3)
        super().__init__(self.text())

    def text(self, scale=1., unit=''):
        x = self.corners * scale; i, j = np.triu_indices(4, 1)
        return (f"minimum SICN {self.quality:.6g} is below mesh.min_sicn={self.minimum:g} near ({', '.join(f'{v:.4g}' for v in x.mean(axis=0))}){unit}, where the shortest "
                f"edge is {np.linalg.norm(x[i] - x[j], axis=1).min():.2g}{unit}. Faces that nearly coincide or meet at a sharp angle leave flat tetrahedra: "
                "move or resize a part there, refine the mesh, or lower mesh.min_sicn")


def size_field(surfaces, size, sizing, sampling):
    """`size` on the surfaces, growing linearly with the distance to the bulk size."""
    field = gmsh.model.mesh.field
    distance = field.add('Distance')
    field.setNumbers(distance, 'SurfacesList', surfaces); field.setNumber(distance, 'Sampling', sampling)
    threshold = field.add('Threshold')
    for key, value in (('InField', distance), ('SizeMin', size), ('SizeMax', sizing['bulk_size']),
                       ('DistMin', sizing['distance_min']), ('DistMax', sizing['distance_max'])):
        field.setNumber(threshold, key, value)
    return threshold


def background(sized, sizing, extra=(), view=None):
    """The smallest of the sizes around each group of surfaces [(surfaces, size, sampling)], of the extra formulas and of a view of nodal sizes."""
    field = gmsh.model.mesh.field
    for tag in field.list():
        field.remove(tag)
    fields = [size_field(surfaces, size, sizing, sampling) for surfaces, size, sampling in sized if len(surfaces)]
    for formula in extra:
        fields.append(field.add('MathEval')); field.setString(fields[-1], 'F', formula)
    if view is not None:
        fields.append(field.add('PostView'))
        field.setNumber(fields[-1], 'ViewTag', view); field.setNumber(fields[-1], 'UseClosest', 1)
    if fields:
        minimum = field.add('Min')
        field.setNumbers(minimum, 'FieldsList', fields); field.setAsBackgroundMesh(minimum)


def extract(materials, groups, lateral):
    """points, tets, materials, triangles, tags, {axis: [low triangles, high triangles]} and the pairs of periodic nodes."""
    node_tags, coordinates, _ = gmsh.model.mesh.getNodes()
    order = np.argsort(node_tags)
    node_tags, points = node_tags[order], coordinates.reshape(-1, 3)[order]
    tets, mats, triangles, tags = [], [], [], []
    for mat, entities in materials.items():
        for entity in entities:
            kinds, elements, nodes = gmsh.model.mesh.getElements(3, entity)
            if list(kinds) != [4] or len(elements[0]) == 0:
                raise ValueError(f'volume {entity} must contain only linear tetrahedra')
            tets.append(np.searchsorted(node_tags, nodes[0]).reshape(-1, 4))
            mats.append(np.full(len(elements[0]), mat))
    def faces(entities):
        arrays = [np.searchsorted(node_tags, gmsh.model.mesh.getElementsByType(2, e)[1]).reshape(-1, 3)
                  for e in entities]
        return np.concatenate(arrays) if arrays else np.empty((0, 3), int)
    for tag, entities in groups.items():
        f = faces(entities)
        triangles.append(f); tags.append(np.full(len(f), tag))
    periodic = {a: [faces(sides[0]), faces(sides[1])] for a, sides in lateral.items()}
    tets, mats = np.concatenate(tets), np.concatenate(mats)
    used = np.unique(tets)
    remap = np.full(len(points), -1, dtype=int); remap[used] = np.arange(len(used))
    pairs = []
    for sides in lateral.values():
        for face in sides[1]:
            _, high, low, _ = gmsh.model.mesh.getPeriodicNodes(2, face)
            pairs.append((remap[np.searchsorted(node_tags, low)], remap[np.searchsorted(node_tags, high)]))
    return (points[used], remap[tets], mats, remap[np.concatenate(triangles)], np.concatenate(tags),
            {a: [remap[f] for f in fs] for a, fs in periodic.items()}, pairs)


def dihedral_range(points, tets):
    """The smallest and the largest dihedral angle, in degrees."""
    low, high = 180., 0.
    for start in range(0, len(tets), 100000):
        x = points[tets[start:start + 100000]]
        normals = np.stack([np.cross(x[:, b] - x[:, a], x[:, c] - x[:, a]) * sign for a, b, c, sign in
                            ((1, 2, 3, 1), (0, 2, 3, -1), (0, 1, 3, 1), (0, 1, 2, -1))], axis=1)
        normals /= np.linalg.norm(normals, axis=2)[:, :, None]
        i, j = np.triu_indices(4, 1)
        angles = np.degrees(np.arccos(np.clip(-np.einsum('mik,mik->mi', normals[:, i], normals[:, j]), -1, 1)))
        low, high = min(low, float(angles.min())), max(high, float(angles.max()))
    return low, high


def mesh_volumes(sized, sizing, extra, materials, groups, lateral):
    """Mesh the CAD model that build_occ or _build left, and return extract(...) with a report.

    sized: [(surfaces, size, limit, sampling)]. Without sizing['field_error'] the sizes are used once, as they are. With it they give the
    first mesh, and as long as the error of the field is above that number the model is meshed again with the sizes that spread the error
    evenly, nowhere above the limits (which come from the Debye length, the curvature and the sizes that were written)."""
    for key in ('MeshSizeExtendFromBoundary', 'MeshSizeFromPoints', 'MeshSizeFromCurvature'):
        gmsh.option.setNumber('Mesh.' + key, 0)
    gmsh.option.setNumber('Mesh.ElementOrder', 1); gmsh.option.setNumber('Mesh.Algorithm3D', 1)
    def generate(rows, smallest, view=None):
        background(rows, sizing, extra, view)
        gmsh.option.setNumber('Mesh.MeshSizeMin', smallest); gmsh.option.setNumber('Mesh.MeshSizeMax', sizing['bulk_size'])
        gmsh.model.mesh.generate(3)
    generate([(s, size, sampling) for s, size, _, sampling in sized], min([size for _, size, _, _ in sized] + [sizing['surface_size']]))
    target, history = sizing.get('field_error', 0.), []
    while target:
        points, tets, mats, triangles, tags, _, pairs = extract(materials, groups, lateral)
        field = Field(points, tets, mats, triangles, tags, sizing.get('debye_length', 0.))
        error, share = field.errors()
        if not np.isfinite(error):
            raise ValueError('the error of the field is not finite; mesh.field_error = 0 keeps the first mesh')
        history.append({'tets': len(tets), 'field_error': error})
        if IMPROVED * error <= target or len(history) > PASSES:
            break
        h, count = field.sizes(share, target / MARGIN, GROWTH * LARGER, pairs)
        h /= LARGER
        if count > sizing['max_tets']:
            raise ValueError(f"a field error of {target:g} needs about {count:.3g} tetrahedra, more than mesh.max_tets = {sizing['max_tets']}; "
                             'raise mesh.max_tets or mesh.field_error')
        old, view = gmsh.view.getTags(), gmsh.view.add('size')
        corners = np.concatenate([points[tets].transpose(0, 2, 1).reshape(-1, 12), h[tets]], axis=1)
        gmsh.view.addListData(view, 'SS', len(tets), corners.ravel())
        gmsh.model.mesh.clear()
        # Gmsh raises every size to the smallest one it is given, so that one covers the limits and the formulas too.
        smallest = min([float(h.min())] + [limit for _, _, limit, _ in sized] + [sizing['surface_size']] * bool(extra))
        try:
            generate([(s, limit, sampling) for s, _, limit, sampling in sized], smallest, view)
        except Exception as exc:
            raise ValueError(f'mesh {len(history) + 1}, with the sizes from the error of the field: {exc}; mesh.field_error = 0 keeps the first mesh') from exc
        for tag in old:  # the last one stays, since the field that reads it does
            gmsh.view.remove(tag)
    # The improvement takes minutes for a large mesh and removes up to a tenth of its tetrahedra.
    count = sum(len(gmsh.model.mesh.getElementsByType(4, entity)[0]) for entities in materials.values() for entity in entities)
    if count > 1.2 * sizing['max_tets']:
        raise ValueError(f"mesh exceeds mesh.max_tets = {sizing['max_tets']}: {count} tetrahedra; coarsen the mesh or increase the explicit limit")
    # Both keep the triangles of the surfaces and of the periodic faces.
    gmsh.model.mesh.optimize('Relocate3D'); gmsh.model.mesh.optimize('Netgen')
    mesh = extract(materials, groups, lateral)
    report = dict(zip(('dihedral_min', 'dihedral_max'), dihedral_range(*mesh[:2])))
    if target:
        report.update(field_error=Field(*mesh[:5], sizing.get('debye_length', 0.)).errors()[0], field_error_target=target, passes=history)
    return mesh, report
