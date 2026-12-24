"""Independent reader of a Gmsh 2.2 mesh: incidence of every face, tags, periodic faces, volumes and areas."""
from collections import defaultdict
import itertools

import numpy as np


def inspect_mesh(path, periodic=(True, True)):
    """Independent parser/face-incidence check, including omitted periodic faces."""
    with open(path) as f:
        assert f.readline().strip() == '$MeshFormat'
        assert f.readline().strip() == '2.2 0 8'
        assert f.readline().strip() == '$EndMeshFormat'
        assert f.readline().strip() == '$Nodes'
        nodes = {}
        for _ in range(int(f.readline())):
            v, *xyz = f.readline().split()
            nodes[int(v)] = np.array(xyz, float)
        assert f.readline().strip() == '$EndNodes'
        assert f.readline().strip() == '$Elements'
        faces, tagged, volumes, areas, used = defaultdict(list), {}, defaultdict(float), defaultdict(float), set()
        for _ in range(int(f.readline())):
            _, kind, n, *row = map(int, f.readline().split())
            tag, ids = row[0], row[n:]
            if kind == 2:
                key = tuple(sorted(ids))
                assert key not in tagged
                tagged[key] = tag
                a, b, c = [nodes[v] for v in ids]
                areas[tag] += np.linalg.norm(np.cross(b-a, c-a)) / 2
            else:
                assert kind == 4
                used.update(ids)
                p = np.array([nodes[v] for v in ids])
                determinant = np.linalg.det(p[1:] - p[0])
                assert determinant > 0
                volumes[tag] += determinant / 6
                for face in itertools.combinations(ids, 3):
                    faces[tuple(sorted(face))].append(tag)
        assert f.readline().strip() == '$EndElements'
    assert used == set(nodes)
    xyz = np.array(list(nodes.values()))
    lo, hi = xyz.min(axis=0), xyz.max(axis=0)
    unmatched = {}
    for face, mats in faces.items():
        assert len(mats) in (1, 2)
        if len(mats) == 2:
            if (mats[0] == 1) != (mats[1] == 1):
                assert tagged.pop(face) == 30
            else:
                assert face not in tagged
        elif face in tagged:
            tag = tagged.pop(face)
            assert tag in (10, 11, 20, 50) or (tag > 0 and tag not in (1, 2, 30, 40))
        else:
            unmatched[face] = mats[0]
    assert not tagged
    for axis, enabled in enumerate(periodic):
        if not enabled:
            continue
        other = [a for a in range(3) if a != axis]
        low = [v for v, p in nodes.items() if abs(p[axis]-lo[axis]) < 1e-9]
        high = [v for v, p in nodes.items() if abs(p[axis]-hi[axis]) < 1e-9]
        key = lambda v: tuple(np.round(nodes[v][other], 9))
        low_map = {key(v): v for v in low}
        assert len(low_map) == len(low) == len(high)
        mapping = {v: low_map[key(v)] for v in high}
        low_set, high_set = set(low), set(high)
        low_faces = {f: m for f, m in unmatched.items() if set(f) <= low_set}
        high_faces = {f: m for f, m in unmatched.items() if set(f) <= high_set}
        mapped = {tuple(sorted(mapping[v] for v in f)): m for f, m in high_faces.items()}
        assert low_faces == mapped and low_faces
        for face in low_faces.keys() | high_faces.keys():
            unmatched.pop(face)
    assert not unmatched
    return volumes, areas, xyz
