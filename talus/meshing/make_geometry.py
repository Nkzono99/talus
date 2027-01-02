"""Prepare a conforming plasma/dielectric Gmsh mesh from a TOML scene.

Usage: python scripts/make_geometry.py cases/geometry/objects.toml runs/objects.msh
Python >= 3.11, numpy and gmsh are required. Run on a compute node on KUDPC.
"""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import tempfile
try:
    import tomllib
except ImportError:
    import tomli as tomllib

import gmsh
import numpy as np

from .obj_surface import read_obj
from .sized_mesh import FlatElement, mesh_volumes


def _table(value, allowed, label):
    if not isinstance(value, dict):
        raise ValueError(f"{label}: expected a table")
    unknown = set(value) - set(allowed)
    if unknown:
        raise ValueError(f"{label}: unknown keys {sorted(unknown)}")
    return value


def _number(value, label, positive=False):
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ValueError(f"{label}: expected a finite number")
    if positive and value <= 0:
        raise ValueError(f"{label}: must be positive")
    return float(value)


def _vector(value, label, positive=False):
    if not isinstance(value, list) or len(value) != 3:
        raise ValueError(f"{label}: expected three numbers")
    return [_number(v, label, positive) for v in value]


def read_scene(path):
    path = Path(path).resolve()
    from ..case import legacy_scene
    scene, resolved = legacy_scene(path, terrain=False)
    return _normalize_scene(path, scene)


def _normalize_scene(path, scene):
    path = Path(path).resolve()
    domain = _table(scene.get("domain", {}), {"min", "max", "tags"}, "domain")
    lo = _vector(domain.get("min", [0, 0, 0]), "domain.min")
    hi = _vector(domain.get("max", [1, 1, 1]), "domain.max")
    if any(b <= a for a, b in zip(lo, hi)):
        raise ValueError("domain.max must exceed domain.min in every direction")
    tags = domain.get("tags", [10, 11, 20])  # bottom, top, sides
    if len(tags) != 3 or any(tag not in allowed for tag, allowed in zip(tags, ((10, 20, 50), (11, 20, 50), (20, 50)))):
        raise ValueError("domain.tags: expected the tags of the bottom, the top and the sides")
    span = min(b - a for a, b in zip(lo[:2], hi[:2]))  # the width of the box
    mesh = _table(scene.get("mesh", {}),
                  {"surface_size", "bulk_size", "distance_min", "distance_max", "min_sicn", "max_tets", "field_error", "debye_length"}, "mesh")
    sizes = {key: _number(mesh.get(key, default * span), f"mesh.{key}", positive=True)
             for key, default in (("surface_size", .05), ("bulk_size", .14),
                                  ("distance_max", .4))}
    sizes["distance_min"] = _number(mesh.get("distance_min", 0.), "mesh.distance_min")
    if sizes["surface_size"] > sizes["bulk_size"]:
        raise ValueError("mesh.surface_size must not exceed mesh.bulk_size")
    if not 0 <= sizes["distance_min"] < sizes["distance_max"]:
        raise ValueError("require 0 <= mesh.distance_min < mesh.distance_max")
    sizes["min_sicn"] = _number(mesh.get("min_sicn", .05), "mesh.min_sicn", positive=True)
    sizes["max_tets"] = mesh.get("max_tets", 5000000)
    for key in ("field_error", "debye_length"):
        sizes[key] = _number(mesh.get(key, 0.), f"mesh.{key}")
    objects = scene.get("objects", [])
    if not isinstance(objects, list) or not objects:
        raise ValueError("at least one [[objects]] table is required")
    normalized, names = [], set()
    params = {"sphere": {"radius"}, "ellipsoid": {"radii"}, "box": {"size"},
              "cylinder": {"radius", "height"}, "tube": {"radius", "inner_radius", "height"}, "obj": {"path"}}
    for index, obj in enumerate(objects):
        label = f"objects[{index}]"
        if (not isinstance(obj, dict) or not isinstance(obj.get("shape"), str)
                or obj["shape"] not in params):
            raise ValueError(f"{label}.shape must be one of {sorted(params)}")
        shape = obj["shape"]
        _table(obj, {"name", "shape", "position", "scale", "rotation_deg", "surface_size", "size_limit", "surface_model", "boundary_tag",
                     "volume_tag", "body"}
               | params[shape], label)
        name = obj.get("name", f"object_{index}")
        if not isinstance(name, str) or not name.strip() or name in names:
            raise ValueError(f"{label}.name must be a unique, nonempty string")
        names.add(name)
        item = {"name": name, "shape": shape}
        if "body" in obj:
            item["body"] = str(obj["body"])
        if 'volume_tag' in obj:
            item['volume_tag'] = int(obj['volume_tag'])
        if obj.get('surface_model','insulator') != 'insulator':
            if obj['surface_model'] not in ('wall','conductor'):
                raise ValueError(f'{label}: invalid surface_model')
            item.update(surface_model=obj['surface_model'],boundary_tag=int(obj['boundary_tag']))
        for key, default in (("position", [0, 0, 0]), ("rotation_deg", [0, 0, 0])):
            item[key] = _vector(obj.get(key, default), f"{label}.{key}")
        scale = obj.get("scale", [1, 1, 1])
        if isinstance(scale, (int, float)):
            scale = [scale] * 3
        item["scale"] = _vector(scale, f"{label}.scale", positive=True)
        item["surface_size"] = _number(obj.get("surface_size", sizes["surface_size"]),
                                       f"{label}.surface_size", positive=True)
        if item["surface_size"] > sizes["bulk_size"]:
            raise ValueError(f"{label}.surface_size must not exceed mesh.bulk_size")
        item["size_limit"] = _number(obj.get("size_limit", item["surface_size"]), f"{label}.size_limit", positive=True)
        for key in params[shape]:
            if key not in obj:
                raise ValueError(f"{label}.{key} is required for {shape}")
            if key == "path":
                if not isinstance(obj[key], str) or not obj[key]:
                    raise ValueError(f"{label}.path must be a filename")
                item[key] = str((path.parent / obj[key]).resolve())
            elif key in ("size", "radii"):
                item[key] = _vector(obj[key], f"{label}.{key}", positive=True)
            else:
                item[key] = _number(obj[key], f"{label}.{key}", positive=True)
        if shape == "tube" and item["inner_radius"] >= item["radius"]:
            raise ValueError(f"{label}.inner_radius must be smaller than radius")
        normalized.append(item)
    return {"domain": {"min": lo, "max": hi, "tags": list(tags)},
            "mesh": sizes, "objects": normalized}


def _obj_volumes(path):
    """Build planar OCC faces sharing edges, then one volume per closed shell."""
    surface = read_obj(Path(path))
    occ = gmsh.model.occ
    used = sorted({v for face in surface.faces for v in face})
    points = {v: occ.addPoint(*surface.vertices[v]) for v in used}
    edges, faces = {}, []
    for face in surface.faces:
        curves = []
        for a, b in zip(face, face[1:] + face[:1]):
            key = min(a, b), max(a, b)
            if key not in edges:
                edges[key] = occ.addLine(points[key[0]], points[key[1]])
            curves.append(edges[key] if a < b else -edges[key])
        faces.append(occ.addPlaneSurface([occ.addCurveLoop(curves)]))
    volumes = []
    for shell, expected in zip(surface.shells, surface.volumes):
        volume = occ.addVolume([occ.addSurfaceLoop([faces[i] for i in shell])])
        actual = occ.getMass(3, volume)
        if actual <= 0 or not math.isclose(actual, expected, rel_tol=1e-7, abs_tol=1e-15):
            raise ValueError(f"{path}: CAD shell volume disagrees with OBJ; check surface intersections")
        volumes.append(volume)
    return volumes, {"vertices": len(used), "polygons": len(faces),
                     "shells": len(volumes), "reference_volume": sum(surface.volumes),
                     "sha256": hashlib.sha256(Path(path).read_bytes()).hexdigest()}


def _object_volumes(obj):
    occ = gmsh.model.occ
    shape = obj["shape"]
    details = {}
    if shape == "obj":
        volumes, details = _obj_volumes(obj["path"])
    elif shape == "sphere":
        volumes = [occ.addSphere(0, 0, 0, obj["radius"])]
        details["reference_volume"] = 4 * math.pi * obj["radius"]**3 / 3
    elif shape == "ellipsoid":
        volumes = [occ.addSphere(0, 0, 0, 1)]
        occ.dilate([(3, volumes[0])], 0, 0, 0, *obj["radii"])
        details["reference_volume"] = 4 * math.pi * math.prod(obj["radii"]) / 3
    elif shape == "box":
        volumes = [occ.addBox(*[-v / 2 for v in obj["size"]], *obj["size"])]
        details["reference_volume"] = math.prod(obj["size"])
    elif shape == "tube":  # local axis z and midpoint at the origin, open at both ends
        low, height = -obj["height"] / 2, obj["height"]
        cut, _ = occ.cut([(3, occ.addCylinder(0, 0, low, 0, 0, height, obj["radius"]))],
                         [(3, occ.addCylinder(0, 0, low, 0, 0, height, obj["inner_radius"]))])
        volumes = [v for _, v in cut]
        details["reference_volume"] = math.pi * (obj["radius"]**2 - obj["inner_radius"]**2) * height
    else:  # cylinder, local axis z and midpoint at the origin
        volumes = [occ.addCylinder(0, 0, -obj["height"] / 2, 0, 0, obj["height"], obj["radius"])]
        details["reference_volume"] = math.pi * obj["radius"]**2 * obj["height"]
    entities = [(3, v) for v in volumes]
    if obj["scale"] != [1, 1, 1]:
        occ.dilate(entities, 0, 0, 0, *obj["scale"])
    for axis, degrees in enumerate(obj["rotation_deg"]):
        if degrees:
            direction = [int(d == axis) for d in range(3)]
            occ.rotate(entities, 0, 0, 0, *direction, math.radians(degrees))
    occ.translate(entities, *obj["position"])
    details["reference_volume"] *= math.prod(obj["scale"])
    return volumes, details


def join_bodies(items, volumes, details):
    """Fuse the solids that share a body name; the first part keeps the result and the smallest surface size."""
    out, first = [], {}
    for item, tags, info in zip(items, volumes, details):
        body = item.get("body")
        if body is None or body not in first:
            out.append([dict(item), list(tags), dict(info), []])
            if body is not None:
                first[body] = out[-1]
        else:
            first[body][3].append((item, tags, info))
    for row in out:
        item, tags, info, others = row
        if not others:
            continue
        box = lambda tags_: np.array([gmsh.model.occ.getBoundingBox(3, v) for v in tags_])
        sizes = lambda part: (part["surface_size"], part["size_limit"])
        item["part_sizes"] = [(np.min(q[:, :3], axis=0), np.max(q[:, 3:], axis=0), size) for q, size in
                              [(box(tags), sizes(item))] + [(box(more), sizes(other)) for other, more, _ in others]]
        fused, _ = gmsh.model.occ.fuse([(3, v) for v in tags], [(3, v) for _, more, _ in others for v in more])
        row[1] = [v for d, v in fused if d == 3]
        for key in ("surface_size", "size_limit"):
            item[key] = min([item[key]] + [other[key] for other, _, _ in others])
        info.update(body=item["body"], parts=[item["name"]] + [other["name"] for other, _, _ in others],
                    reference_volume=sum(gmsh.model.occ.getMass(3, v) for v in row[1]))
    return [row[0] for row in out], [row[1] for row in out], [row[2] for row in out]


def sized_surfaces(item, surfaces):
    """[(surfaces, size, limit)]: on a joined body each face keeps the sizes of the smallest part whose box contains it."""
    whole = item["surface_size"], item["size_limit"]
    if "part_sizes" not in item:
        return [(sorted(surfaces), *whole)]
    rows = {}
    for surface in sorted(surfaces):
        q = np.array(gmsh.model.occ.getBoundingBox(2, surface)); slack = 1e-5 + 1e-6 * np.max(np.abs(q))
        inside = [(np.prod(high - low), size) for low, high, size in item["part_sizes"] if np.all(q[:3] >= low - slack) and np.all(q[3:] <= high + slack)]
        # A face made of several parts takes the smallest size among the parts it touches.
        near = [size for low, high, size in item["part_sizes"] if np.all(q[:3] <= high + slack) and np.all(q[3:] >= low - slack)]
        rows.setdefault(min(inside)[1] if inside else min(near, default=whole), []).append(surface)
    return [(own, *size) for size, own in rows.items()]


def _surfaces(volumes):
    return {tag for dim, tag in gmsh.model.getBoundary([(3, v) for v in volumes],
                                                     combined=False, oriented=False) if dim == 2}


def contact(first, second, tolerance):
    """Whether two solids (item, volumes) come within the tolerance. Finds contacts at a point, where the solids share no CAD entity.

    Distances from OCC are used only where they hold. A sphere is measured from its centre, since the distance between two curved faces misses
    contacts. The distance of an ellipsoid can also be 0 across a wide gap, so ellipsoids are, except against a sphere, left to the comparison of shared entities
    after fragmentation. So is an overlap with the centre of the sphere inside the other solid (distance 0)."""
    occ = gmsh.model.occ
    if not hasattr(occ, "getDistance"):
        raise ValueError(f"Gmsh 4.13 or later is required, found {gmsh.__version__}")
    low, high = zip(*((np.min(q[:, :3], axis=0), np.max(q[:, 3:], axis=0)) for q in
                      (np.array([occ.getBoundingBox(3, v) for v in volumes]) for _, volumes in (first, second))))
    if np.any(low[0] > high[1] + tolerance) or np.any(low[1] > high[0] + tolerance):
        return False
    for (item, _), (_, volumes) in ((first, second), (second, first)):
        if item["shape"] in ("sphere", "ellipsoid"):
            radii = np.multiply(item.get("radii", [item.get("radius")] * 3), item["scale"])
            if np.ptp(radii) <= 1e-12 * max(radii):
                centre = occ.addPoint(*item["position"])
                distances = [occ.getDistance(0, centre, 3, v)[0] for v in volumes]
                occ.remove([(0, centre)])
                return any(0 < distance <= max(radii) + tolerance for distance in distances)
    if any(item["shape"] in ("sphere", "ellipsoid") for item, _ in (first, second)):
        return False
    return any(occ.getDistance(3, a, 3, b)[0] <= tolerance for a in first[1] for b in second[1])


def closure(volumes):
    """Surfaces, curves and points of the volumes."""
    entities, result = [(3, v) for v in volumes], set()
    for dim in (2, 1, 0):
        entities = [(dim, t) for t in {abs(t) for d, t in gmsh.model.getBoundary(entities, combined=False, oriented=False) if d == dim}]
        result.update(entities)
    return result


def check_solids(scene, build):
    """Build the solids as generate() does and stop before meshing, to find overlaps, contacts and lost parts."""
    gmsh.initialize([], readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("General.NumThreads", 1)
        gmsh.model.add("check")
        build(scene)
    except ValueError:
        raise
    except Exception as error:  # the Gmsh API raises plain Exception
        raise ValueError(f"Gmsh cannot build the geometry: {error}") from error
    finally:
        gmsh.finalize()


def check_scene(path):
    check_solids(read_scene(path), _build)


def _build(scene):
    occ = gmsh.model.occ
    lo, hi = (np.array(scene["domain"][key]) for key in ("min", "max"))
    tolerance = max(2e-7, float(np.max(hi - lo)) * 1e-8)
    box = occ.addBox(*lo, *(hi - lo))
    objects, sources, details = [], [], []
    for obj in scene["objects"]:
        volumes, extra = _object_volumes(obj)
        objects.append(volumes)
        details.append({**obj, **extra})
    group = lambda item: item.get("body", item["name"])
    for i, (a, v) in enumerate(zip(scene["objects"], objects)):
        for b, w in zip(scene["objects"][:i], objects):
            if group(a) != group(b) and contact((a, v), (b, w), tolerance):
                raise ValueError(f"{a['name']} and {b['name']}: objects overlap or touch; leave a finite plasma gap between closed shells")
    scene_objects, objects, details = join_bodies(scene["objects"], objects, details)
    for obj, volumes, info in zip(scene_objects, objects, details):
        for volume in volumes:
            bounds = np.array(occ.getBoundingBox(3, volume))
            if np.any(bounds[:3] <= lo + tolerance) or np.any(bounds[3:] >= hi - tolerance):
                raise ValueError(f"{obj['name']}: object must lie strictly inside the domain with a gap")
        sources.extend((3, v) for v in volumes)
        info["cad_volume"] = sum(occ.getMass(3, v) for v in volumes)
    _, mapping = occ.fragment([(3, box)], sources)
    occ.synchronize()
    domain = {tag for dim, tag in mapping[0] if dim == 3}
    pieces, solid = [], set()
    for mapped in mapping[1:]:
        tags = {tag for dim, tag in mapped if dim == 3}
        if not tags or not tags <= domain or solid & tags:
            raise ValueError("objects overlap or shells are nested; use separate, disjoint solids")
        solid.update(tags)
        pieces.append(tags)
    plasma = domain - solid
    if len(plasma) != 1:
        raise ValueError("geometry must leave one connected plasma volume")
    # The shells of one object, and once more all of them by the entities they share after fragmentation.
    boundaries = []
    for tags in pieces:
        boundary = closure(tags)
        if any(boundary & other for other in boundaries):
            raise ValueError("objects touch; leave a finite plasma gap between closed shells")
        boundaries.append(boundary)
    interface = _surfaces(solid)
    plasma_boundary = _surfaces(plasma)
    if not interface <= plasma_boundary:
        raise ValueError("every dielectric surface must border plasma; cavities/nested shells are unsupported")
    exterior = plasma_boundary - interface
    dielectric={v:2 for v in solid};hole_volume=0.
    groups = {10: [], 11: [], 20: [], 30: sorted(interface), 50: []}
    offset=0
    for obj,original,info in zip(scene_objects,objects,details):
        volumes=set().union(*pieces[offset:offset+len(original)]);offset+=len(original)
        if obj.get('surface_model','insulator')!='insulator':
            for v in volumes:del dielectric[v]
            surfaces=_surfaces(volumes)
            groups[30]=sorted(set(groups[30])-surfaces)
            groups.setdefault(obj['boundary_tag'],[]).extend(sorted(surfaces))
            hole_volume+=info['reference_volume']
        else:
            dielectric.update(dict.fromkeys(volumes,obj.get('volume_tag',2)))
    materials={1:sorted(plasma),2:[],**{m:[] for m in sorted(set(dielectric.values()))}}
    for v in sorted(dielectric):materials[dielectric[v]].append(v)
    for surface in sorted(exterior):
        z = occ.getCenterOfMass(2, surface)[2]
        bottom, top, sides = scene["domain"]["tags"]
        tag = bottom if abs(z - lo[2]) < tolerance else top if abs(z - hi[2]) < tolerance else sides
        groups[tag].append(surface)
    for tag, entities in materials.items():
        name = {1: "plasma", 2: "dielectric"}.get(tag, f"dielectric_{tag}")
        if entities:gmsh.model.addPhysicalGroup(3, entities, tag, name)
    for tag, surfaces in groups.items():
        if surfaces:
            gmsh.model.addPhysicalGroup(2, surfaces, tag)
    offset, sized = 0, []
    for obj, original, info in zip(scene_objects, objects, details):
        volumes = set().union(*pieces[offset:offset + len(original)])
        offset += len(original)
        surfaces = sorted(_surfaces(volumes))
        info["volume_entities"] = sorted(volumes)
        info["surface_entities"] = surfaces
        sized += [(*row, 100) for row in sized_surfaces(obj, surfaces)]
    holes = solid - set(dielectric)
    if holes:
        occ.remove([(3, v) for v in holes], recursive=True)
        occ.synchronize()
    return details, materials, groups, sized


def _enclosed(points, tets, triangles):
    """Volume inside a closed surface with tetrahedra only on its outer side."""
    key = lambda f: np.sort(f, axis=1) @ np.array([1, len(points), len(points)**2])
    faces = np.array([(1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2)])
    keys = np.concatenate([key(tets[:, f]) for f in faces])
    order = np.argsort(keys); found = order[np.searchsorted(keys, key(triangles), sorter=order)]
    behind = points[tets[found % len(tets), found // len(tets)]]
    a, b, c = (points[triangles[:, i]] for i in range(3))
    normal = np.cross(b - a, c - a); normal *= np.sign(np.einsum('ij,ij->i', normal, behind - a))[:, None]
    return float(np.einsum('ij,ij->', a, normal) / 6)


def _measure(scene, materials, details, groups):
    node_tags, coordinates, _ = gmsh.model.mesh.getNodes()
    order = np.argsort(node_tags)
    node_tags, points = node_tags[order], coordinates.reshape(-1, 3)[order]
    counts, volumes, quality, cells = {}, {}, [], []
    for material, entities in materials.items():
        counts[material], volumes[material] = 0, 0.0
        for entity in entities:
            types, element_tags, nodes = gmsh.model.mesh.getElements(3, entity)
            if list(types) != [4] or len(element_tags[0]) == 0:
                raise ValueError(f"volume {entity} was not meshed with linear tetrahedra")
            cells.append(np.searchsorted(node_tags, nodes[0]).reshape(-1, 4))
            x = points[cells[-1]]
            determinants = np.einsum("ij,ij->i", x[:, 1] - x[:, 0],
                                     np.cross(x[:, 2] - x[:, 0], x[:, 3] - x[:, 0]))
            scale = np.max(np.linalg.norm(x[:, 1:] - x[:, :1], axis=2), axis=1)
            if np.any(~np.isfinite(determinants)) or np.any(determinants <= 1e-12 * scale**3):
                raise ValueError(f"volume {entity}: inverted or ill-conditioned tetrahedra")
            counts[material] += len(x)
            volumes[material] += float(np.sum(determinants) / 6)
            quality.extend(gmsh.model.mesh.getElementQualities(element_tags[0]).tolist())
    expected = math.prod(b - a for a, b in zip(scene["domain"]["min"], scene["domain"]["max"]))
    # Hole surfaces are faceted; compare against the volume inside the
    # triangles, not the analytic curved volume.
    for info in details:
        if info.get('surface_model','insulator')!='insulator':
            nodes = np.concatenate([gmsh.model.mesh.getElementsByType(2, e)[1] for e in info['surface_entities']])
            info["mesh_volume"] = _enclosed(points, np.concatenate(cells), np.searchsorted(node_tags, nodes).reshape(-1, 3))
            expected -= info["mesh_volume"]
    if not math.isclose(sum(volumes.values()), expected, rel_tol=1e-8):
        raise ValueError("tetrahedral volume does not match the domain; check surface intersections")
    for info in details:
        if "mesh_volume" not in info:
            info["mesh_volume"] = float(sum(gmsh.model.mesh.getElementQualities(
                gmsh.model.mesh.getElements(3, entity)[1][0], "volume").sum()
                for entity in info["volume_entities"]))
        # OCC mass integration itself is approximate for transformed curved CAD.
        # Use analytic primitive volumes / signed OBJ polygon integrals instead.
        info["relative_volume_error"] = info["mesh_volume"] / info["reference_volume"] - 1
    if sum(counts.values()) > scene["mesh"]["max_tets"]:
        raise ValueError("mesh exceeds mesh.max_tets; coarsen the mesh or increase the explicit limit")
    if min(quality) < scene["mesh"]["min_sicn"]:
        raise FlatElement(min(quality), scene["mesh"]["min_sicn"], points[np.concatenate(cells)[int(np.argmin(quality))]])
    triangles = {}
    for tag, entities in groups.items():
        if entities:
            triangles[tag] = sum(len(gmsh.model.mesh.getElementsByType(2, entity)[0]) for entity in entities)
    return {"nodes": len(node_tags), "tetrahedra": counts, "volume": volumes,
            "boundary_triangles": triangles, "min_sicn": min(quality)}


def generate(config, output, *, force=False, quiet=False):
    config, output = Path(config).resolve(), Path(output).resolve()
    if output.suffix.lower() != ".msh":
        raise ValueError("output filename must end in .msh")
    report_path = output.with_suffix(".mesh.json")
    scene = read_scene(config)
    inputs = {config} | {Path(o["path"]) for o in scene["objects"] if o["shape"] == "obj"}
    if output in inputs or report_path in inputs:
        raise ValueError("output must not replace an input file")
    for path in (output, report_path):
        if path.exists() and not force:
            raise FileExistsError(f"{path} already exists; choose a new path or use --force")
    output.parent.mkdir(parents=True, exist_ok=True)
    gmsh.initialize([], readConfigFiles=False)
    temporary = []
    try:
        gmsh.option.setNumber("General.Terminal", 0 if quiet else 1)
        gmsh.option.setNumber("General.NumThreads", 1)
        gmsh.model.add(config.stem)
        details, materials, groups, sized = _build(scene)
        for name, value in (("Mesh.MshFileVersion", 2.2), ("Mesh.Binary", 0)):
            gmsh.option.setNumber(name, value)
        _, quality = mesh_volumes(sized, scene["mesh"], (), materials, groups, {})
        report = {"schema": 1, "gmsh_version": gmsh.__version__, "config": str(config),
                  "config_sha256": hashlib.sha256(config.read_bytes()).hexdigest(),
                  "scene": scene, "objects": details,
                  "mesh": {**_measure(scene, materials, details, groups), **quality}}
        # Only publish after meshing and checks succeeded. Keep prior output on failure.
        for destination in (output, report_path):
            fd, name = tempfile.mkstemp(prefix=f".{output.stem}-", suffix=destination.suffix,
                                        dir=output.parent)
            os.close(fd)
            temporary.append(Path(name))
        gmsh.write(str(temporary[0]))
        report["mesh_sha256"] = hashlib.sha256(temporary[0].read_bytes()).hexdigest()
        temporary[1].write_text(json.dumps(report, indent=2) + "\n")
        os.replace(temporary[0], output)
        os.replace(temporary[1], report_path)
        return report
    finally:
        gmsh.finalize()
        for path in temporary:
            path.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--force", action="store_true", help="replace an existing mesh/report only on success")
    parser.add_argument("--quiet", action="store_true", help="hide Gmsh progress messages")
    args = parser.parse_args()
    try:
        report = generate(args.config, args.output, force=args.force, quiet=args.quiet)
    except Exception as error:
        parser.exit(2, f"geometry error: {error}\n")
    print(f"Wrote {args.output}: {report['mesh']['nodes']} nodes, "
          f"{sum(report['mesh']['tetrahedra'].values())} tetrahedra; "
          f"report {args.output.with_suffix('.mesh.json')}")


if __name__ == "__main__":
    main()
