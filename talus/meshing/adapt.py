"""Error of the electric field on a mesh, and the element sizes that spread it evenly.

The potential of a few loads is solved with linear elements: each conductor at its own voltage, or a charge on the dielectric surfaces, in a
plasma that screens over the Debye length, with 0 V on the fixed and open faces of the box. The residual against the quadratic function of
every edge gives the energy of the error in each tetrahedron. A mesh has the least error for its number of tetrahedra when all of them carry
the same share, and the error of one tetrahedron of size h goes as h^5 (h^2 for the energy density, h^3 for the volume).

Only numpy is needed. All lengths are in the unit of the mesh.
"""
import numpy as np

EDGES = np.array([(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)])
FACE_EDGES = np.array([(0, 1), (0, 2), (1, 2)])
EPSILON = 4.  # of every dielectric: the mesh does not depend on the materials of a case


def _dot(a, b):
    """Not a @ b: the last digits of BLAS depend on its number of threads, and the mesh would too."""
    return float(np.einsum('i,i->', a, b))


def _conjugate_gradient(apply, diagonal, rhs, tolerance, limit):
    x, r = np.zeros_like(rhs), rhs.copy()
    z = r / diagonal; p = z.copy(); rz = _dot(r, z); stop = tolerance**2 * rz
    for _ in range(limit):
        if rz <= stop:
            break
        q = apply(p); step = rz / _dot(p, q)
        x += step * p; r -= step * q
        z = r / diagonal; rz, old = _dot(r, z), rz
        p = z + rz / old * p
    return x


class Field:
    """The linear elements of one mesh. triangles and tags are the boundary and interface triangles with their physical tags."""

    def __init__(self, points, tets, materials, triangles, tags, debye):
        self.points, self.tets, self.triangles, self.tags = points, tets, triangles, np.asarray(tags)
        n = len(points); x = points[tets]
        e = x[:, 1:] - x[:, :1]
        inverse = np.stack([np.cross(e[:, 1], e[:, 2]), np.cross(e[:, 2], e[:, 0]), np.cross(e[:, 0], e[:, 1])], axis=1)
        determinant = np.einsum('mi,mi->m', e[:, 0], inverse[:, 0])
        self.volume = np.abs(determinant) / 6
        inverse /= determinant[:, None, None]
        self.gradient = np.concatenate([-inverse.sum(axis=1, keepdims=True), inverse], axis=1)
        # A Debye length beyond the box, or none, screens over the box: the matrix stays positive definite without a fixed face.
        reach = min(debye if debye and debye > 0 else np.inf, np.linalg.norm(points.max(axis=0) - points.min(axis=0)))
        self.weight = np.where(materials == 1, 1., EPSILON) * self.volume
        self.screening = np.where(materials == 1, reach**-2, 0.) * self.volume
        pairs = np.sort(tets[:, EDGES], axis=2)
        keys, edge = np.unique(pairs[..., 0] * n + pairs[..., 1], return_inverse=True)
        self.edge, self.ends = edge.reshape(-1, 6), np.stack([keys // n, keys % n], axis=1)
        self.products = np.einsum('mia,mja->mij', self.gradient, self.gradient) * self.weight[:, None, None]
        i, j = EDGES.T
        self.off = np.bincount(self.edge.ravel(), (self.products[:, i, j] + self.screening[:, None] / 20).ravel(), len(keys))
        self.diagonal = np.bincount(tets.ravel(), (np.einsum('mii->mi', self.products) + self.screening[:, None] / 10).ravel(), n)
        pairs = np.sort(triangles[:, FACE_EDGES], axis=2)
        self.triangle_edge = np.searchsorted(keys, pairs[..., 0] * n + pairs[..., 1])
        t = points[triangles]
        self.area = np.linalg.norm(np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0]), axis=1) / 2
        self.size = np.cbrt(6 * np.sqrt(2) * self.volume)  # edge of the regular tetrahedron with the same volume
        self._quadratic()

    def _quadratic(self):
        """Stiffness of the edge functions 4 L_i L_j in each tetrahedron."""
        self.local = np.empty((len(self.tets), 6, 6), dtype=np.float32)
        for a, (i, j) in enumerate(EDGES):
            for b, (k, l) in enumerate(EDGES):
                self.local[:, a, b] = .8 * ((1 + (i == k)) * self.products[:, j, l] + (1 + (i == l)) * self.products[:, j, k] +
                                            (1 + (j == k)) * self.products[:, i, l] + (1 + (j == l)) * self.products[:, i, k])
        self.local_diagonal = np.bincount(self.edge.ravel(), np.einsum('maa->ma', self.local).ravel(), len(self.ends))

    def _apply(self, u):
        a, b = self.ends.T; n = len(u)
        return self.diagonal * u + np.bincount(a, self.off * u[b], n) + np.bincount(b, self.off * u[a], n)

    def error(self, voltages, charge):
        """Energy of the error in each tetrahedron over the energy of the field.

        voltages: {tag: value} of the conductors. charge: surface charge density on each triangle."""
        n, m = len(self.points), len(self.ends)
        fixed, u = np.isin(np.arange(n), self.triangles[np.isin(self.tags, (10, 11, 50))]), np.zeros(n)
        fixed_edge = np.zeros(m, dtype=bool); fixed_edge[self.triangle_edge[np.isin(self.tags, (10, 11, 50))]] = True
        for tag, value in voltages.items():
            on = self.tags == tag; nodes = np.unique(self.triangles[on])
            fixed[nodes] = True; u[nodes] = value; fixed_edge[self.triangle_edge[on]] = True
        part = np.repeat(charge * self.area / 3, 3)
        rhs = np.bincount(self.triangles.ravel(), part, n)
        free = ~fixed
        def apply(v):
            w = self._apply(np.where(free, v, 0.)); w[fixed] = 0
            return w
        residual = rhs - self._apply(u); residual[fixed] = 0
        u += _conjugate_gradient(apply, self.diagonal, residual, 1e-5, 5000)
        energy = _dot(u, self._apply(u))
        nodal = u[self.tets]; field = np.einsum('mi,mij->mj', nodal, self.products)  # weight * grad(u) . grad(L_j)
        i, j = EDGES.T
        work = field[:, i] + field[:, j] + self.screening[:, None] / 30 * (nodal.sum(axis=1)[:, None] + nodal[:, i] + nodal[:, j])
        rest = np.bincount(self.triangle_edge.ravel(), part, m) - np.bincount(self.edge.ravel(), work.ravel(), m)
        rest[fixed_edge] = 0
        def apply_quadratic(v):
            w = np.bincount(self.edge.ravel(), np.einsum('mab,mb->ma', self.local, v[self.edge].astype(np.float32)).ravel(), m); w[fixed_edge] = 0
            return w
        e = _conjugate_gradient(apply_quadratic, self.local_diagonal, rest, .03, 30)[self.edge]
        return np.maximum(np.einsum('ma,mab,mb->m', e, self.local, e), 0) / energy

    def _patches(self, on):
        """Connected pieces of the selected triangles: the label of each one, or -1."""
        label = np.full(len(self.points), len(self.points)); nodes = self.triangles[on]
        label[nodes] = nodes
        while True:
            least = label[nodes].min(axis=1); before = label.copy()
            np.minimum.at(label, nodes.ravel(), np.repeat(least, 3))
            label[nodes] = label[label[nodes]]
            if np.array_equal(before, label):
                break
        out = np.full(len(self.triangles), -1)
        out[on] = np.unique(label[nodes[:, 0]], return_inverse=True)[1]
        return out

    def loads(self):
        """[(voltages, charge)] that together put a field at every surface.

        Each conductor differs from each other one in some load. Bodies and pits of different sizes get voltages and charges that give
        them about the same energy, so that a small one counts as much as a large one. Faces in the plane z = 0, where flat ground
        is, stay without charge unless there is nothing else."""
        low, high = self.points.min(axis=0), self.points.max(axis=0); slack = 1e-7 * np.max(high - low)
        x = self.points[self.triangles]; none = np.zeros(len(self.triangles)); rows = []
        conductors = [t for t in np.unique(self.tags) if t not in (10, 11, 20, 30, 40, 50)]
        for bit in range(len(conductors).bit_length()):
            rows.append(({t: self.area[self.tags == t].sum()**-.25 if (k + 1) >> bit & 1 else 0. for k, t in enumerate(conductors)}, none))
        on_box = ((np.abs(x - low) < slack).all(axis=1) | (np.abs(x - high) < slack).all(axis=1)).any(axis=1)
        solid = (self.tags == 30) | (self.tags == 20) & ~on_box
        raised = solid & ~(np.abs(x[:, :, 2]) < slack).all(axis=1)
        chosen = raised if raised.any() or conductors else solid
        if chosen.any():
            patch = self._patches(chosen); area = np.bincount(patch[chosen], self.area[chosen])
            charge = none.copy(); charge[chosen] = area[patch[chosen]]**-.75
            rows.append(({t: 0. for t in conductors}, charge))
        return rows

    def errors(self):
        """The largest relative error over the loads, and in each tetrahedron the largest share."""
        rows = [self.error(*load) for load in self.loads()]
        return max((float(row.sum()) for row in rows), default=0.), np.max(rows, axis=0) if rows else np.zeros(len(self.tets))

    def sizes(self, share, target, growth, pairs=()):
        """Size at every node for a mesh whose error is the target, and the number of tetrahedra it takes.

        pairs: [(nodes, nodes)] of opposite periodic faces, which get the same sizes. `growth` bounds the change of size per length."""
        n = len(self.points)
        def star(v):
            return np.bincount(self.tets.ravel(), np.repeat(v, 4), n)
        volume = star(self.volume) / 4
        density = np.maximum(star(share), 1e-300) / star(self.size**5)  # error = density h^5, averaged over the star of a node
        # The error of one tetrahedron, e, follows from the target = sum of e over the tetrahedra, 6 sqrt(2) dV / h^3 of them with h = (e / density)^(1/5).
        each = (target / (6 * np.sqrt(2) * (volume * density**.6).sum()))**2.5
        now = star(self.size) / star(np.ones(len(self.tets)))
        h = np.clip((each / density)**.2, now / 6, now * 3)
        a, b = self.ends.T; reach = growth * np.linalg.norm(self.points[a] - self.points[b], axis=1)
        for _ in range(1000):
            before = h.copy()
            for low, high in pairs:
                h[low] = h[high] = np.minimum(h[low], h[high])
            np.minimum.at(h, a, h[b] + reach); np.minimum.at(h, b, h[a] + reach)
            if np.all(before - h <= 1e-3 * h):
                break
        return h, float(6 * np.sqrt(2) * (volume / h**3).sum())
