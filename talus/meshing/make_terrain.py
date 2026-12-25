"""Build periodic ground, excavations and attached solids from a terrain TOML.

python scripts/make_terrain.py cases/geometry/terrain_cavity.toml runs/cavity.msh
Requires Python >= 3.11, numpy and gmsh. On KUDPC run on a compute node.
Existing make_geometry.py scenes and behaviour are unchanged.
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

from .make_geometry import _table, _number, _object_volumes, _surfaces, check_solids, closure, contact, join_bodies, sized_surfaces
from .obj_surface import read_obj
from .terrain_mesh import kuhn, check_periodic, measure, write_msh


def vector(value, count, label, positive=False):
    if not isinstance(value, list) or len(value) != count:
        raise ValueError(f'{label}: expected {count} numbers')
    return [_number(v, label, positive) for v in value]


def choice(value, choices, label):
    if isinstance(value, bool) or value not in choices:
        raise ValueError(f'{label}: must be one of {list(choices)}')
    return value


def boolean(value, label):
    if not isinstance(value, bool):
        raise ValueError(f'{label}: expected a boolean')
    return value


def hole_tag(value, label):
    if (not isinstance(value, int) or isinstance(value, bool) or value <= 0 or
            value > 2147483647 or value in (1, 2, 11, 30, 40, 50)):
        raise ValueError(f'{label}: expected 10 (fixed), 20 (wall), or a nonreserved positive floating tag')
    return value


def support_height(feature, center):
    if feature['shape'] == 'step' and feature['height'] > 0:
        a, b, c, d = feature['bounds']
        if a < center[0] < c and b < center[1] < d:
            return feature['height']
    if feature['shape'] == 'crater' and feature['rim_height'] > 0:
        radius = math.dist(center, feature['center'])
        if feature['radius'] < radius < feature['radius'] + feature['rim_width']:
            return feature['rim_height'] * (1 - (radius - feature['radius']) / feature['rim_width'])
    raise ValueError(f"on={feature['name']!r}: attachment center must lie on a raised rim or positive step")


def read_scene(path):
    path = Path(path).resolve()
    from ..case import legacy_scene
    raw, resolved = legacy_scene(path, terrain=True)
    return _normalize_scene(path, raw)


def check_scene(path):
    check_solids(read_scene(path), build_occ)


def _normalize_scene(path, raw):
    path = Path(path).resolve()
    ld = _number(raw['lambda_D_m'], 'lambda_D_m', True) if 'lambda_D_m' in raw else None
    unit = raw.get('length_unit', 'm' if ld is not None else 'lambda_D')
    if isinstance(unit, (int, float)) and not isinstance(unit, bool):
        factor = _number(unit, 'length_unit', True)
    elif unit == 'lambda_D':
        factor = 1.
    elif unit in ('m', 'cm', 'mm', 'um'):
        if ld is None:
            raise ValueError('length_unit in SI requires positive lambda_D_m')
        factor = {'m': 1., 'cm': .01, 'mm': .001, 'um': 1e-6}[unit] / ld
    else:
        raise ValueError('length_unit must be lambda_D, m, cm, mm, um or a positive normalized multiplier')
    if not math.isfinite(factor) or factor <= 0:
        raise ValueError('length_unit / lambda_D_m must produce a finite positive conversion')

    def length(v, key, positive=False):
        result = _number(v, key, positive) * factor
        if not math.isfinite(result):
            raise ValueError(f'{key}: normalized length must be finite')
        return result
    d = _table(raw.get('domain', {}), {'x', 'y', 'z_bottom', 'z_top', 'periodic', 'top_tag', 'side_tag'}, 'domain')
    bare = raw.get('ground', {}).get('kind') == 'none'  # bodies and plates in a box without ground
    domain = {key: [v * factor for v in vector(d.get(key, [0., 1.]), 2, f'domain.{key}')]
              for key in ('x', 'y')}
    if any(domain[k][0] >= domain[k][1] for k in ('x', 'y')):
        raise ValueError('domain.x and domain.y must be increasing intervals')
    domain['z_bottom'] = length(d.get('z_bottom', -1.), 'domain.z_bottom')
    domain['z_top'] = length(d.get('z_top', 2.), 'domain.z_top', not bare)
    if domain['z_bottom'] >= (domain['z_top'] if bare else 0):
        raise ValueError('domain.z_bottom must be strictly below ' + ('z_top' if bare else 'ground z=0'))
    periodic = d.get('periodic', [True, True])
    if not isinstance(periodic, list) or len(periodic) != 2:
        raise ValueError('domain.periodic: expected two booleans [x,y]')
    domain['periodic'] = [boolean(v, 'domain.periodic') for v in periodic]
    domain['top_tag'] = choice(d.get('top_tag', 11), (11, 50), 'domain.top_tag')
    domain['side_tag'] = choice(d.get('side_tag', 20), (20, 50), 'domain.side_tag')
    g = _table(raw.get('ground', {}), {'kind', 'eps_r', 'boundary_tag', 'bottom_tag', 'volume_tag', 'profile', 'profile_axis'}, 'ground')
    ground = {'kind': choice(g.get('kind', 'dielectric'), ('dielectric', 'hole', 'none'), 'ground.kind'),
              'eps_r': _number(g.get('eps_r', 1.), 'ground.eps_r', True),
              'volume_tag': int(g.get('volume_tag', 2)),
              'boundary_tag': hole_tag(g.get('boundary_tag', 20), 'ground.boundary_tag'),
              'bottom_tag': choice(g.get('bottom_tag', 10), (10, 20), 'ground.bottom_tag')}
    if 'profile' in g:  # (horizontal, height) points from one side of the box to the other, uniform along the other axis
        ground['profile'] = [[v * factor for v in vector(p, 2, 'ground.profile')] for p in g['profile']]
        ground['profile_axis'] = choice(g.get('profile_axis', 'x'), ('x', 'y'), 'ground.profile_axis')
    if ground['kind'] == 'dielectric' and 'boundary_tag' in g:
        raise ValueError('ground.boundary_tag is only valid for kind="hole"; dielectric interface is tag 30')
    if ground['kind'] == 'hole' and 'bottom_tag' in g:
        raise ValueError('ground.bottom_tag requires dielectric ground; a solid hole has no bottom mesh')
    m = _table(raw.get('mesh', {}), {'mode', 'surface_size', 'bulk_size', 'distance_min', 'distance_max',
               'z_grading', 'fine_height', 'growth', 'solid_growth', 'dx', 'min_sicn', 'max_tets'}, 'mesh')
    span = min(domain[k][1] - domain[k][0] for k in ('x', 'y'))
    mesh = {'mode': choice(m.get('mode', 'gmsh'), ('gmsh', 'kuhn'), 'mesh.mode')}
    for key, default in (('surface_size', .08 * span), ('bulk_size', .25 * span),
                         ('distance_min', 0.), ('distance_max', .4 * span), ('fine_height', 0.)):
        mesh[key] = length(m[key], f'mesh.{key}') if key in m else default
    if not 0 < mesh['surface_size'] <= mesh['bulk_size']:
        raise ValueError('require 0 < mesh.surface_size <= mesh.bulk_size')
    if not 0 <= mesh['distance_min'] < mesh['distance_max']:
        raise ValueError('require 0 <= mesh.distance_min < mesh.distance_max')
    if not 0 <= mesh['fine_height'] < (math.inf if bare else domain['z_top']):
        raise ValueError('mesh.fine_height must be >=0 and below domain.z_top')
    mesh['z_grading'] = boolean(m.get('z_grading', False), 'mesh.z_grading')
    for key, default in (('growth', 1.1), ('solid_growth', 1.2)):
        mesh[key] = _number(m.get(key, default), f'mesh.{key}')
        if not 1 <= mesh[key] <= 2:
            raise ValueError(f'mesh.{key}: require 1 <= growth <= 2')
    mesh['dx'] = length(m['dx'], 'mesh.dx', True) if 'dx' in m else mesh['surface_size']
    if mesh['mode'] == 'kuhn' and mesh['dx'] > mesh['bulk_size']:
        raise ValueError('mesh.dx must not exceed mesh.bulk_size')
    if mesh['mode'] == 'gmsh' and ('dx' in m or 'solid_growth' in m):
        raise ValueError('mesh.dx and mesh.solid_growth are only valid in Kuhn mode')
    mesh['min_sicn'] = _number(m.get('min_sicn', .05), 'mesh.min_sicn', True)
    if mesh['min_sicn'] > 1:
        raise ValueError('mesh.min_sicn must be <=1')
    mesh['max_tets'] = m.get('max_tets', 5000000)
    if isinstance(mesh['max_tets'], bool) or not isinstance(mesh['max_tets'], int) or mesh['max_tets'] < 6:
        raise ValueError('mesh.max_tets must be an integer >=6')
    features = raw.get('features', [])
    if not isinstance(features, list):
        raise ValueError('features must be an array of tables')
    allowed = {'cylindrical_pit': {'radius', 'depth', 'rim_radius', 'waist'},
               'rectangular_pit': {'size', 'depth', 'rim_radius', 'waist'},
               'trench': {'size', 'depth', 'rim_radius', 'waist'}, 'step': {'size', 'height'},
               'crater': {'radius', 'depth', 'rim_width', 'rim_height'},
               'boulder': {'radius', 'radii', 'burial_fraction', 'contact_depth', 'material', 'boundary_tag', 'on', 'volume_tag'},
               'obj': {'path', 'scale', 'rotation_deg', 'burial_fraction', 'contact_depth', 'material', 'boundary_tag', 'on', 'volume_tag'}}
    normalized, names = [], {}
    for i, f in enumerate(features):
        label = f'features[{i}]'
        _table(f, set().union(*allowed.values()) | {'name', 'shape', 'center', 'surface_size'}, label)
        shape = choice(f.get('shape'), tuple(allowed), f'{label}.shape')
        _table(f, allowed[shape] | {'name', 'shape', 'center', 'surface_size'}, label)
        name = f.get('name', f'feature_{i}')
        if not isinstance(name, str) or not name.strip() or name in names:
            raise ValueError(f'{label}.name must be a unique nonempty string')
        center = [v * factor for v in vector(f.get('center'), 2, f'{name}.center')]
        item = {'name': name, 'shape': shape, 'center': center}
        if 'surface_size' in f:
            item['surface_size'] = length(f['surface_size'], f'{name}.surface_size', True)
            if item['surface_size'] > mesh['bulk_size']:
                raise ValueError(f'{name}.surface_size must not exceed mesh.bulk_size')
        if 'waist' in f:
            item['waist'] = _number(f['waist'], f'{name}.waist', True)
        for key in ('radius', 'depth', 'height', 'rim_radius', 'rim_width', 'rim_height'):
            if key in f:
                item[key] = length(f[key], f'{name}.{key}', key in ('radius', 'depth'))
        if 'size' in allowed[shape]:
            item['size'] = [v * factor for v in vector(f.get('size'), 2, f'{name}.size', True)]
        if shape in ('cylindrical_pit', 'rectangular_pit', 'trench', 'crater'):
            if 'depth' not in item:
                raise ValueError(f'{name}.depth is required')
            if item['depth'] >= -domain['z_bottom']:
                raise ValueError(f'{name}.depth must leave solid above domain.z_bottom')
        if shape in ('cylindrical_pit', 'crater') and 'radius' not in item:
            raise ValueError(f'{name}.radius is required')
        if shape in ('cylindrical_pit', 'rectangular_pit', 'trench'):
            r = item.setdefault('rim_radius', 0.)
            width = item.get('radius', min(item.get('size', [math.inf])) / 2)
            if not 0 <= r < min(item['depth'], width) / 2:
                raise ValueError(f'{name}.rim_radius must be >=0 and < half the depth and half-width')
        if shape == 'step':
            if 'height' not in item or not domain['z_bottom'] < item['height'] < domain['z_top'] or item['height'] == 0:
                raise ValueError(f'{name}.height must be nonzero and between domain.z_bottom and domain.z_top')
        if shape == 'crater':
            if item['depth'] > item['radius']:
                raise ValueError(f'{name}: spherical-cap depth must not exceed opening radius')
            h, w = item.setdefault('rim_height', 0.), item.setdefault('rim_width', 0.)
            if h < 0 or w < 0 or (h == 0) != (w == 0) or h >= domain['z_top']:
                raise ValueError(f'{name}: rim_height and rim_width must both be zero or positive; rim below z_top')
        if shape in ('boulder', 'obj'):
            item['material'] = choice(f.get('material', 'dielectric'), ('dielectric', 'hole'), f'{name}.material')
            item['boundary_tag'] = hole_tag(f.get('boundary_tag', 10), f'{name}.boundary_tag')
            item['volume_tag'] = int(f.get('volume_tag', 2))
            if item['material'] == 'dielectric' and 'boundary_tag' in f:
                raise ValueError(f'{name}.boundary_tag requires material="hole"')
            item['burial_fraction'] = _number(f.get('burial_fraction', 0.), f'{name}.burial_fraction')
            if not 0 <= item['burial_fraction'] < 1:
                raise ValueError(f'{name}.burial_fraction must satisfy 0 <= fraction < 1')
            item['on'] = f.get('on')
            if item['on'] is not None and (not isinstance(item['on'], str) or item['on'] not in names):
                raise ValueError(f'{name}.on must name a preceding crater rim or positive step')
            base = support_height(names[item['on']], center) if item['on'] else 0.
            if shape == 'boulder':
                if ('radius' in f) == ('radii' in f):
                    raise ValueError(f'{name}: supply exactly one of radius or radii')
                radii = ([item['radius']] * 3 if 'radius' in item else
                         [v * factor for v in vector(f['radii'], 3, f'{name}.radii', True)])
                item['radii'] = radii
                height = 2 * radii[2]
                lower, upper = np.array([-r for r in radii]), np.array(radii)
            else:
                if not isinstance(f.get('path'), str) or not f['path']:
                    raise ValueError(f'{name}.path must be an OBJ filename')
                item['path'] = str((path.parent / f['path']).resolve())
                scale = f.get('scale', [1., 1., 1.])
                if isinstance(scale, (int, float)):
                    scale = [scale] * 3
                item['scale'] = [v * factor for v in vector(scale, 3, f'{name}.scale', True)]
                item['rotation_deg'] = vector(f.get('rotation_deg', [0., 0., 0.]), 3, f'{name}.rotation_deg')
                surface = read_obj(Path(item['path']))
                used = sorted({v for face in surface.faces for v in face})
                vertices = np.array(surface.vertices)[used] * item['scale']
                for axis, degrees in enumerate(item['rotation_deg']):
                    a, b = (axis + 1) % 3, (axis + 2) % 3
                    c, s = math.cos(math.radians(degrees)), math.sin(math.radians(degrees))
                    vertices[:, [a, b]] = vertices[:, [a, b]] @ np.array([[c, s], [-s, c]])
                lower, upper = vertices.min(axis=0), vertices.max(axis=0)
                height = upper[2] - lower[2]
            contact = length(f['contact_depth'], f'{name}.contact_depth') if 'contact_depth' in f else .01 * height
            if not 0 <= contact < height:
                raise ValueError(f'{name}.contact_depth must be >=0 and < object height')
            if shape == 'boulder' and contact == 0 and item['burial_fraction'] == 0:
                raise ValueError(f'{name}: tangent boulder requires positive contact_depth or burial_fraction')
            burial = max(height * item['burial_fraction'], contact)
            item.update(base_z=base, contact_depth=contact, effective_burial=burial)
            position = [center[0] - (lower[0] + upper[0]) / 2,
                        center[1] - (lower[1] + upper[1]) / 2, base - lower[2] - burial]
            item['position'] = position
            low, high = lower + position, upper + position
            item['bounds'] = [float(low[0]), float(low[1]), float(high[0]), float(high[1])]
            if low[2] <= domain['z_bottom'] or high[2] >= domain['z_top']:
                raise ValueError(f'{name}: solid must stay above z_bottom and below top reservoir')
        else:
            widest = max(1., item.get('waist', 1.))
            radius = item.get('radius', 0) * widest + item.get('rim_width', 0) + item.get('rim_radius', 0)
            widths = [s / 2 * widest + item.get('rim_radius', 0) for s in item['size']] if 'size' in item else [radius] * 2
            item['bounds'] = [center[0] - widths[0], center[1] - widths[1],
                              center[0] + widths[0], center[1] + widths[1]]
        for axis, key in enumerate(('x', 'y')):
            lo, hi = domain[key]
            margin = max(2e-7, (hi - lo) * 1e-8)
            if item['bounds'][axis] <= lo + margin or item['bounds'][axis + 2] >= hi - margin:
                why = 'crosses or touches a periodic boundary; wrapping is unsupported' if domain['periodic'][axis] else 'must lie inside the lateral domain with a finite gap'
                raise ValueError(f'{name}: {key} footprint {why}')
        for previous in normalized:
            overlap = all(item['bounds'][a] <= previous['bounds'][a + 2] and
                          previous['bounds'][a] <= item['bounds'][a + 2] for a in range(2))
            if overlap and item.get('on') != previous['name']:
                raise ValueError(f"{name} and {previous['name']}: overlapping/touching feature footprints; use an explicit on attachment for a boulder on a rim/step")
        if mesh['mode'] == 'kuhn' and (shape not in ('rectangular_pit', 'trench', 'step') or item.get('rim_radius', 0)):
            raise ValueError('Kuhn mode supports only rectangular_pit, trench and step without rim rounding')
        normalized.append(item)
        names[name] = item
    result = {'domain': domain, 'ground': ground, 'mesh': mesh, 'features': normalized,
              'units': {'length_unit': unit, 'lambda_D_m': ld, 'input_to_normalized': factor}}
    if raw.get('bodies'):
        from .make_geometry import _normalize_scene as normalize_bodies
        result['bodies']=normalize_bodies(path,{'domain':{'min':[domain['x'][0],domain['y'][0],domain['z_bottom']],
            'max':[domain['x'][1],domain['y'][1],domain['z_top']]},
            'mesh':{k:mesh[k] for k in ('surface_size','bulk_size','distance_min','distance_max')},'objects':raw['bodies']})['objects']
    result['plates'] = []
    for i, p in enumerate(raw.get('plates', [])):
        _table(p, {'name', 'axis', 'position', 'thickness', 'hole_radius', 'surface_size', 'surface_model', 'boundary_tag', 'volume_tag', 'body'}, f'plates[{i}]')
        axis = choice(p.get('axis', 'z'), ('x', 'y', 'z'), f"{p['name']}.axis")
        plate = {**p, 'axis': axis, 'position': vector(p['position'], 3, f"{p['name']}.center"), 'thickness': _number(p['thickness'], f"{p['name']}.thickness", True),
                 'hole_radius': _number(p.get('hole_radius', 0.), f"{p['name']}.hole_radius"), 'surface_size': _number(p.get('surface_size', mesh['surface_size']), f"{p['name']}.surface_size", True)}
        limits = [domain['x'], domain['y'], [domain['z_bottom'], domain['z_top']]]
        a = 'xyz'.index(axis)
        if not limits[a][0] < plate['position'][a] - plate['thickness'] / 2 < plate['position'][a] + plate['thickness'] / 2 < limits[a][1]:
            raise ValueError(f"{p['name']}: the plate must lie inside the box along {axis}")
        for b in range(3):
            if b != a and plate['hole_radius'] and not limits[b][0] < plate['position'][b] - plate['hole_radius'] < plate['position'][b] + plate['hole_radius'] < limits[b][1]:
                raise ValueError(f"{p['name']}: the hole must lie inside the plate")
        result['plates'].append(plate)
    if bare and not result.get('bodies') and not result['plates']:
        raise ValueError('a scene without ground needs a body or a plate')
    return result


def volumes(entities):
    return [(dim, tag) for dim, tag in entities if dim == 3]


def _cut(objects, tools):
    out, _ = gmsh.model.occ.cut(objects, tools)
    return volumes(out)


def _fuse(objects, tools):
    out, _ = gmsh.model.occ.fuse(objects, tools)
    return volumes(out)


def _round_rim(ground, feature, tolerance):
    occ = gmsh.model.occ
    occ.synchronize()
    surfaces = _surfaces([v for _, v in ground])
    curves = {abs(t) for dim, t in gmsh.model.getBoundary([(2, s) for s in surfaces],
                                                         combined=False) if dim == 1}
    a, b, c, d = feature['bounds']
    selected = []
    for tag in sorted(curves):
        bounds = occ.getBoundingBox(1, tag)
        if (abs(bounds[2]) < tolerance and abs(bounds[5]) < tolerance and
                bounds[0] > a - tolerance and bounds[3] < c + tolerance and
                bounds[1] > b - tolerance and bounds[4] < d + tolerance):
            selected.append(tag)
    if not selected:
        raise ValueError(f"{feature['name']}: could not identify the pit rim for rounding")
    try:
        return volumes(occ.fillet([v for _, v in ground], selected, [feature['rim_radius']]))
    except Exception as error:
        raise ValueError(f"{feature['name']}: rim rounding failed; reduce rim_radius: {error}") from error


def _waisted_pit(f, top):
    """Pit whose width changes with depth: full at the mouth and the floor, `waist` times that halfway down."""
    occ = gmsh.model.occ
    x, y = f['center']; depth, waist = f['depth'], f['waist']
    if f['shape'] == 'cylindrical_pit':  # r^2 is quadratic in depth: a hyperboloid (waist < 1) or an ellipsoid (waist > 1)
        s = np.linspace(-1, 1, 41); r = f['radius'] * np.sqrt(waist**2 + (1 - waist**2) * s**2)
        wall = [occ.addPoint(x + a, y, z) for a, z in zip(r, (s - 1) * depth / 2)]
        axis = [occ.addPoint(x, y, -depth), occ.addPoint(x, y, top), occ.addPoint(x + f['radius'], y, top)]
        curves = [occ.addLine(axis[0], wall[0]), occ.addBSpline(wall) if waist == 1 else occ.addSpline(wall), occ.addLine(wall[-1], axis[2]),
                  occ.addLine(axis[2], axis[1]), occ.addLine(axis[1], axis[0])]
        tool = volumes(occ.revolve([(2, occ.addPlaneSurface([occ.addCurveLoop(curves)]))], x, y, 0, 0, 0, 1, 2 * math.pi))
        return tool, math.pi * depth * f['radius']**2 * (1 + 2 * waist**2) / 3
    wx, wy = f['size']
    def ring(z, scale):
        p = [occ.addPoint(x + a * wx * scale / 2, y + b * wy * scale / 2, z) for a, b in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
        return occ.addCurveLoop([occ.addLine(p[i], p[(i + 1) % 4]) for i in range(4)])
    tool = [(3, occ.addBox(x - wx / 2, y - wy / 2, 0, wx, wy, top))]
    for a, b in ((-depth, -depth / 2), (-depth / 2, 0)):
        tool += volumes(occ.addThruSections([ring(z, waist if z == -depth / 2 else 1) for z in (a, b)], makeSolid=True, makeRuled=True))
    return tool, wx * wy * depth * (1 + waist + waist**2) / 3


def _plate(p, domain):
    occ = gmsh.model.occ
    a = 'xyz'.index(p['axis']); limits = [domain['x'], domain['y'], [domain['z_bottom'], domain['z_top']]]
    low = [v[0] for v in limits]; size = [v[1] - v[0] for v in limits]
    low[a] = p['position'][a] - p['thickness'] / 2; size[a] = p['thickness']
    plate = [(3, occ.addBox(*low, *size))]
    if p['hole_radius']:
        start = list(p['position']); start[a] = low[a] - p['thickness']; along = [0., 0., 0.]; along[a] = 3 * p['thickness']
        plate = _cut(plate, [(3, occ.addCylinder(*start, *along, p['hole_radius']))])
    return [v for _, v in plate]


def _clash(a, b):
    """Why two solids (name, group, tag of a floating conductor or 0, whether it is a body) may not meet, or None."""
    if a[1] == b[1]:
        return None
    if a[3] and b[3]:
        return f'{a[0]} and {b[0]}: bodies overlap or touch; leave a gap, or give them the same body name'
    if a[2] and b[2] and a[2] != b[2]:
        return f'{a[0]} and {b[0]}: different floating conductors overlap or touch; leave a gap'


def build_occ(scene):
    occ = gmsh.model.occ
    d, g, sizing = scene['domain'], scene['ground'], scene['mesh']
    x0, x1 = d['x']; y0, y1 = d['y']
    bottom, top = d['z_bottom'], d['z_top']
    tolerance = max(2e-6, 1e-7 * max(x1 - x0, y1 - y0, top - bottom))
    if g['kind'] == 'none':
        ground = []
    elif 'profile' in g:
        across = g['profile_axis'] == 'y'; line = g['profile']; start, end = d['x' if across else 'y']
        corner = lambda a, z: occ.addPoint(*((start, a, z) if across else (a, start, z)))
        p = [corner(a, z) for a, z in [[line[0][0], bottom]] + line + [[line[-1][0], bottom]]]
        face = occ.addPlaneSurface([occ.addCurveLoop([occ.addLine(p[i], p[(i + 1) % len(p)]) for i in range(len(p))])])
        ground = volumes(occ.extrude([(2, face)], *((end - start, 0, 0) if across else (0, end - start, 0))))
    else:
        ground = [(3, occ.addBox(x0, y0, bottom, x1 - x0, y1 - y0, -bottom))]
    details, objects = [], []
    raised = False  # a step or a rim already stands above z = 0
    floating = lambda tag: tag if tag >= 100 else 0
    parts = [(('the ground', None, floating(g['boundary_tag']) if g['kind'] == 'hole' else 0, False), {'shape': 'ground'}, ground)]
    for f in scene['features']:
        shape = f['shape']; x, y = f['center']
        if shape in ('boulder', 'obj'):
            item = dict(f)
            if shape == 'boulder':
                item.update(shape='ellipsoid', scale=[1., 1., 1.], rotation_deg=[0., 0., 0.])
            tags, info = _object_volumes(item)
            objects.append((f, [(3, v) for v in tags]))
            parts.append(((f['name'], f['name'], floating(f['boundary_tag']) if f['material'] == 'hole' else 0, False), item, objects[-1][1]))
            details.append({**f, **info})
            continue
        info = dict(f)
        if 'waist' in f:
            tool, info['analytic_excavation_volume'] = _waisted_pit(f, top)
            ground = _cut(ground, tool)
        elif shape == 'cylindrical_pit':
            tool = [(3, occ.addCylinder(x, y, -f['depth'], 0, 0, f['depth'] + top, f['radius']))]
            info['analytic_excavation_volume'] = math.pi * f['radius']**2 * f['depth']
            ground = _cut(ground, tool)
        elif shape in ('rectangular_pit', 'trench', 'step'):
            wx, wy = f['size']
            height = f.get('height', -f.get('depth', 0))
            if height < 0:
                ground = _cut(ground, [(3, occ.addBox(x - wx/2, y - wy/2, height, wx, wy, top - height))])
                info['analytic_excavation_volume'] = -wx * wy * height
            else:
                ground = _fuse(ground, [(3, occ.addBox(x - wx/2, y - wy/2, 0, wx, wy, height))])
        elif shape == 'crater':
            r, depth = f['radius'], f['depth']
            sphere_r = (r*r + depth*depth) / (2 * depth)
            tool = [(3, occ.addSphere(x, y, sphere_r - depth, sphere_r))]
            if raised:  # above z = 0 the sphere widens beyond the opening: keep its cap, and clear the column over the opening
                half = occ.addBox(x - 2*sphere_r, y - 2*sphere_r, -2*sphere_r, 4*sphere_r, 4*sphere_r, 2*sphere_r)
                tool = volumes(occ.intersect(tool, [(3, half)])[0]) + [(3, occ.addCylinder(x, y, 0, 0, 0, top, r))]
            ground = _cut(ground, tool)
            info['analytic_excavation_volume'] = math.pi * depth * (3 * r*r + depth*depth) / 6
            if f['rim_height']:
                h, w = f['rim_height'], f['rim_width']
                rim = _cut([(3, occ.addCone(x, y, 0, 0, 0, h, r + w, r))],
                           [(3, occ.addCylinder(x, y, -tolerance, 0, 0, h + 2*tolerance, r))])
                ground = _fuse(ground, rim)
                info['analytic_rim_volume'] = math.pi * h * (r*w + w*w/3)
        raised = raised or f.get('height', 0) > 0 or f.get('rim_height', 0) > 0
        if f.get('rim_radius', 0):
            ground = _round_rim(ground, f, tolerance)
            info.pop('analytic_excavation_volume', None)
        details.append(info)
    body_sizes = {}
    bodies = scene.get('bodies', []) + scene.get('plates', [])
    built = [_plate(obj, d) if 'axis' in obj else None for obj in bodies]
    built = [(tags, {}) if tags else _object_volumes(obj) for obj, tags in zip(bodies, built)]
    parts[0] = (*parts[0][:2], ground)  # with its pits and steps
    for obj, (tags, _) in zip(bodies, built):
        tag = floating(obj['boundary_tag']) if obj.get('surface_model') == 'conductor' else 0
        parts.append(((obj['name'], obj.get('body', obj['name']), tag, True), {'shape': 'plate', **obj}, [(3, v) for v in tags]))
    for i, (who, item, entities) in enumerate(parts):
        for other, item_, entities_ in parts[:i]:
            message = _clash(who, other)
            if message and contact((item, [v for _, v in entities]), (item_, [v for _, v in entities_]), tolerance):
                raise ValueError(message)
    for obj, tags, info in zip(*join_bodies(bodies, [t for t, _ in built], [i for _, i in built])):
        joined = [o for o in bodies if o is obj or o['name'] == obj['name'] or (obj.get('body') and o.get('body') == obj['body'])]
        for v in tags:
            bounds=occ.getBoundingBox(3,v)
            if not any('axis' in o for o in joined) and (bounds[0]<=x0 or bounds[1]<=y0 or bounds[2]<=bottom or bounds[3]>=x1 or bounds[4]>=y1 or bounds[5]>=top):
                raise ValueError(f"{obj['name']}: body must be inside terrain domain")
        feature=dict(obj,material='dielectric' if obj.get('surface_model','insulator')=='insulator' else 'hole',boundary_tag=obj.get('boundary_tag',30))
        objects.append((feature,[(3,v) for v in tags]));details.append({**{k: v for k, v in obj.items() if k != 'part_sizes'}, **info})
        body_sizes[len(objects)-1] = obj
    # Fragment all sources together. Overlap with the ground is intentional;
    # all interfaces are shared, and holes take precedence in buried portions.
    domain = (3, occ.addBox(x0, y0, bottom, x1-x0, y1-y0, top-bottom))
    sources = ground + [entity for _, entities in objects for entity in entities]
    _, mapping = occ.fragment([domain], sources)
    occ.synchronize()
    domain_volumes = {v for dim, v in mapping[0] if dim == 3}
    mapped = [{v for dim, v in part if dim == 3} for part in mapping[1:]]
    solid, holes, hole_tags = {}, set(), {}

    # A buried object keeps its own permittivity below the ground surface.
    def assign(pieces, kind, tag, material):
        if not pieces or not pieces <= domain_volumes:
            raise ValueError('terrain Boolean extends outside domain or lost a solid')
        if kind == 'dielectric':
            solid.update(dict.fromkeys(pieces, material))
        else:
            holes.update(pieces)
            for surface in _surfaces(pieces):
                hole_tags[surface] = tag

    if ground:
        assign(set().union(*mapped[:len(ground)]), g['kind'], g['boundary_tag'],
               g.get('volume_tag', 2))
    offset = len(ground)
    body_surfaces, own_surfaces = [], set()
    # Once more by the pieces and entities that the solids share after fragmentation.
    placed = [(parts[0][0], set().union(*mapped[:len(ground)]), closure(set().union(*mapped[:len(ground)])))] if ground else []
    for index, (f, entities) in enumerate(objects):
        pieces = set().union(*mapped[offset:offset + len(entities)])
        assign(pieces, f['material'], f['boundary_tag'], f.get('volume_tag', 2))
        who = (f['name'], f.get('body', f['name']), floating(f['boundary_tag']) if f['material'] == 'hole' else 0, index in body_sizes)
        boundary = closure(pieces)
        for other, pieces_, boundary_ in placed:
            message = _clash(who, other)
            if message and (pieces & pieces_ or boundary & boundary_):
                raise ValueError(message)
        placed.append((who, pieces, boundary))
        if index in body_sizes:
            own = _surfaces(pieces)
            own_surfaces |= own
            body_surfaces += sized_surfaces(body_sizes[index], own)
        offset += len(entities)
    solid = {v: m for v, m in solid.items() if v not in holes}
    plasma = domain_volumes - set(solid) - holes
    if not plasma:
        raise ValueError('terrain leaves no plasma volume')
    materials = {1: sorted(plasma), 2: [], **{m: [] for m in sorted(set(solid.values()))}}
    for v in sorted(solid):
        materials[solid[v]].append(v)
    cad_volume = {str(m): sum(occ.getMass(3, v) for v in vs) for m, vs in materials.items()}
    if holes:
        occ.remove([(3, v) for v in holes], recursive=True)
        occ.synchronize()
    owners = {}
    for mat, vs in materials.items():
        for v in vs:
            for surface in _surfaces([v]):
                owners.setdefault(surface, []).append(mat)
    groups = {10: [], 11: [], 20: [], 30: [], 50: []}
    lateral, sides = {0: [[], []], 1: [[], []]}, set()
    for surface, mats in owners.items():
        if len(mats) == 2:
            if (mats[0] == 1) != (mats[1] == 1):
                groups[30].append(surface)
            continue
        if len(mats) != 1:
            raise ValueError('non-manifold terrain surface')
        bounds = occ.getBoundingBox(2, surface)
        on_plane = lambda a, v: abs(bounds[a]-v) < tolerance and abs(bounds[a+3]-v) < tolerance
        if on_plane(2, top):
            groups[d['top_tag']].append(surface)
        elif on_plane(2, bottom):
            groups[g['bottom_tag']].append(surface)
        else:
            side = next(((a, s) for a, limits in enumerate((d['x'], d['y']))
                         for s, value in enumerate(limits) if on_plane(a, value)), None)
            if side is not None:
                a, s = side
                if d['periodic'][a]:
                    lateral[a][s].append(surface)
                else:
                    groups[d['side_tag']].append(surface); sides.add(surface)
            elif surface in hole_tags:
                groups.setdefault(hole_tags[surface], []).append(surface)
            else:
                raise ValueError(f'unclassified exterior terrain surface {surface}')
    for axis in range(2):
        if not d['periodic'][axis]:
            continue
        low, high = lateral[axis]
        if len(low) != len(high) or not low:
            raise ValueError('opposite periodic surfaces differ; feature wrapping is unsupported')
        shift = np.zeros(3); shift[axis] = d['xy'[axis]][1] - d['xy'[axis]][0]
        remaining, master = set(low), []
        for face in high:
            center = np.array(occ.getCenterOfMass(2, face)) - shift
            matches = [s for s in remaining if owners[s] == owners[face] and
                       np.linalg.norm(np.array(occ.getCenterOfMass(2, s)) - center) < tolerance and
                       math.isclose(occ.getMass(2, s), occ.getMass(2, face), rel_tol=1e-8, abs_tol=1e-12)]
            if len(matches) != 1:
                raise ValueError('periodic surfaces need identical geometry and material')
            master.append(matches[0]); remaining.remove(matches[0])
        transform = np.eye(4); transform[:3, 3] = shift
        gmsh.model.mesh.setPeriodic(2, high, master, transform.ravel().tolist())
    for mat, entities in materials.items():
        if entities:
            gmsh.model.addPhysicalGroup(3, entities, mat)
    for tag, entities in groups.items():
        if entities:
            gmsh.model.addPhysicalGroup(2, entities, tag)
    # Size fields start at the ground and the features; bodies have their own, and the box faces have none.
    skip = sides | own_surfaces
    terrain_surfaces = [s for s in groups[30] if s not in skip] + [s for tag in groups if tag not in (11, 30, 50) for s in groups[tag]
                        if s not in skip and abs(occ.getCenterOfMass(2, s)[2] - bottom) > tolerance]
    # One field per size: the ground, the pits and stones that ask for a finer one, and each body.
    fields, sized = [], [(terrain_surfaces, sizing['surface_size'])] if terrain_surfaces else []
    for f in scene['features']:
        if f.get('surface_size', sizing['surface_size']) != sizing['surface_size']:
            low, high = np.array(f['bounds'][:2]) - tolerance, np.array(f['bounds'][2:]) + tolerance
            boxes = {s: np.array(occ.getBoundingBox(2, s)) for s in terrain_surfaces}
            sized.append(([s for s, q in boxes.items() if np.all(q[:2] > low) and np.all(q[3:5] < high)], f['surface_size']))
    span = max(x1 - x0, y1 - y0)
    for surfaces, size in sized + body_surfaces:
        distance = gmsh.model.mesh.field.add('Distance')
        gmsh.model.mesh.field.setNumbers(distance, 'SurfacesList', surfaces)
        gmsh.model.mesh.field.setNumber(distance, 'Sampling', max(100, min(400, math.ceil(span / size))))
        threshold = gmsh.model.mesh.field.add('Threshold')
        for key, value in (('InField', distance), ('SizeMin', size),
                           ('SizeMax', sizing['bulk_size']), ('DistMin', sizing['distance_min']),
                           ('DistMax', sizing['distance_max'])):
            gmsh.model.mesh.field.setNumber(threshold, key, value)
        fields.append(threshold)
    if sizing['z_grading']:
        field = gmsh.model.mesh.field.add('MathEval')
        h, bulk, fine, growth = (sizing[k] for k in ('surface_size', 'bulk_size', 'fine_height', 'growth'))
        gmsh.model.mesh.field.setString(field, 'F',
            f'Min({bulk:.17g},{h:.17g}+{growth-1:.17g}*(Max(0,z-{fine:.17g})+Max(0,-z)))')
        fields.append(field)
    if fields:
        minimum = gmsh.model.mesh.field.add('Min')
        gmsh.model.mesh.field.setNumbers(minimum, 'FieldsList', fields)
        gmsh.model.mesh.field.setAsBackgroundMesh(minimum)
    return materials, groups, lateral, cad_volume, details


def extract_occ(materials, groups, lateral):
    node_tags, coordinates, _ = gmsh.model.mesh.getNodes()
    order = np.argsort(node_tags)
    node_tags, points = node_tags[order], coordinates.reshape(-1, 3)[order]
    tets, mats, triangles, tags = [], [], [], []
    for mat, entities in materials.items():
        for entity in entities:
            kinds, elements, nodes = gmsh.model.mesh.getElements(3, entity)
            if list(kinds) != [4] or len(elements[0]) == 0:
                raise ValueError('terrain volume must contain only linear tetrahedra')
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
    return (points[used], remap[tets], mats, remap[np.concatenate(triangles)], np.concatenate(tags),
            {a: [remap[f] for f in fs] for a, fs in periodic.items()})


def probes(scene, points, triangles, tags):
    """Node-based probe suggestions with cavity-compatible option strings."""
    d, h = scene['domain'], scene['mesh']['surface_size']
    surface_nodes = np.unique(triangles[~np.isin(tags, [11, 40, 50])])
    candidates = points[surface_nodes]
    targets, labels, count_boxes = [], [], []
    for f in scene['features']:
        x, y = f['center']; a, b, c, e = f['bounds']
        if 'depth' in f:
            depth = f['depth']
            targets.extend([[x, y, -depth], [a + f.get('rim_radius', 0), y, -depth/2]])
            if f['shape'] == 'crater':
                r = (f['radius']**2 + depth**2) / (2*depth)
                targets[-1][0] = x - math.sqrt(max(0, r*r - (r-depth/2)**2))
            labels.extend([f['name'] + ':bottom', f['name'] + ':wall_midheight'])
            count_boxes.append([a, c, b, e, -depth, 0.])
        elif f['shape'] == 'step':
            targets.extend([[x, y, f['height']], [a, y, f['height']/2]])
            labels.extend([f['name'] + ':terrace', f['name'] + ':wall_midheight'])
        else:
            targets.append([x, y, f['base_z']])
            labels.append(f['name'] + ':attachment')
    flat = candidates[np.abs(candidates[:, 2]) < 1e-10]
    if len(flat):
        distance = np.full(len(flat), np.inf)
        for f in scene['features']:
            a, b, c, e = f['bounds']
            gap = np.linalg.norm(np.maximum(np.maximum([a, b] - flat[:, :2], flat[:, :2] - [c, e]), 0), axis=1)
            distance = np.minimum(distance, gap)
        # Prefer a flat node away from features and the lateral corners.
        edge = np.min(np.column_stack((flat[:, 0]-d['x'][0], d['x'][1]-flat[:, 0],
                                       flat[:, 1]-d['y'][0], d['y'][1]-flat[:, 1])), axis=1)
        score = np.minimum(distance, edge)
        if score.max() > 0:
            targets.append(flat[np.argmax(score)].tolist()); labels.append('flat_reference')
    selected = [candidates[np.argmin(np.sum((candidates - p)**2, axis=1))].tolist() for p in targets]
    # Small node-average boxes always contain their suggested node. These are
    # diagnostics, not a promise of an analytically planar surface on a curved mesh.
    boxes = [[v for coordinate in p for v in (coordinate - .05*h, coordinate + .05*h)] for p in selected]
    result = {'probe_labels': labels, 'probe_targets': targets, 'probe_points': selected,
              'probe_boxes': boxes, 'count_boxes': count_boxes,
              'count_box_volumes': [math.prod(b[i+1]-b[i] for i in (0, 2, 4)) for b in count_boxes]}
    for key in ('probe_points', 'probe_boxes', 'count_boxes'):
        result['opt_' + key] = ';'.join(','.join(f'{v:.17g}' for v in row) for row in result[key])
        if scene['units']['lambda_D_m'] is not None:
            result[key + '_m'] = [[v * scene['units']['lambda_D_m'] for v in row] for row in result[key]]
    if scene['units']['lambda_D_m'] is not None:
        result['count_box_volume_m3'] = [v * scene['units']['lambda_D_m']**3 for v in result['count_box_volumes']]
    return result


def generate(config, output, *, force=False, quiet=False):
    config, output = Path(config).resolve(), Path(output).resolve()
    if output.suffix.lower() != '.msh':
        raise ValueError('output filename must end in .msh')
    report_path = output.with_suffix('.json')
    scene = read_scene(config)
    inputs = {config} | {Path(f['path']) for f in scene['features'] if f['shape'] == 'obj'}
    if output in inputs or report_path in inputs:
        raise ValueError('output must not replace an input file')
    for path in (output, report_path):
        if path.exists() and not force:
            raise FileExistsError(f'{path} already exists; choose another path or use --force')
    output.parent.mkdir(parents=True, exist_ok=True)
    gmsh.initialize([], readConfigFiles=False)
    temporary = []
    try:
        gmsh.option.setNumber('General.Terminal', 0 if quiet else 1)
        gmsh.option.setNumber('General.NumThreads', 1)
        gmsh.model.add(config.stem)
        grid, cad, details = {}, None, scene['features']
        if scene['mesh']['mode'] == 'kuhn':
            points, tets, mats, triangles, tags, periodic, grid = kuhn(scene)
        else:
            materials, groups, lateral, cad, details = build_occ(scene)
            for key, value in (('Mesh.MeshSizeExtendFromBoundary', 0), ('Mesh.MeshSizeFromPoints', 0),
                               ('Mesh.MeshSizeFromCurvature', 0), ('Mesh.ElementOrder', 1),
                               ('Mesh.Algorithm3D', 1), ('Mesh.MeshSizeMax', scene['mesh']['bulk_size']),
                               ('Mesh.MeshSizeMin', min([scene['mesh']['surface_size']] +
                                                        [o['surface_size'] for o in scene.get('bodies', []) + scene['plates'] + scene['features'] if 'surface_size' in o]))):
                gmsh.option.setNumber(key, value)
            gmsh.model.mesh.generate(3)
            points, tets, mats, triangles, tags, periodic = extract_occ(materials, groups, lateral)
        if len(tets) > scene['mesh']['max_tets']:
            raise ValueError('mesh exceeds mesh.max_tets; coarsen the mesh or increase the explicit limit')
        periodic_info = check_periodic(points, periodic, scene['domain']['periodic'])
        stats = measure(points, tets, mats, triangles, tags, scene['mesh']['min_sicn'])
        if cad is not None:
            stats['cad_volume'] = cad
            stats['cad_plasma_volume'] = cad['1']
            stats['plasma_relative_volume_error'] = stats['plasma_volume'] / cad['1'] - 1
        report = {'schema': 1, 'generator': 'make_terrain', 'config': str(config),
                  'config_sha256': hashlib.sha256(config.read_bytes()).hexdigest(),
                  'gmsh_version': gmsh.__version__, 'scene': scene, 'features': details,
                  **stats, **grid, 'periodic_matching': periodic_info,
                  'lambda_D_m': scene['units']['lambda_D_m'],
                  **probes(scene, points, triangles, tags)}
        report['avg_plasma_tet_volume'] = report['plasma_volume'] / report['plasma_tets']
        report['solver_options'] = {'periodic': [int(v) for v in scene['domain']['periodic']] + [0],
                                    'epsilon': scene['ground']['eps_r'],
                                    'voltage_bottom': 0, 'voltage_top': 0,
                                    'inflow_tags': [11] if scene['domain']['top_tag'] == 11 else []}
        report['solver_options']['floating_tags'] = sorted(int(tag) for tag in set(tags)
            if int(tag) not in (10, 11, 20, 30, 40, 50))
        for destination in (output, report_path):
            fd, name = tempfile.mkstemp(prefix=f'.{output.stem}-', suffix=destination.suffix, dir=output.parent)
            os.close(fd); temporary.append(Path(name))
        write_msh(temporary[0], points, tets, mats, triangles, tags)
        report['mesh_sha256'] = hashlib.sha256(temporary[0].read_bytes()).hexdigest()
        temporary[1].write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
        os.replace(temporary[0], output); os.replace(temporary[1], report_path)
        return report
    finally:
        gmsh.finalize()
        for path in temporary:
            path.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('config', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--force', action='store_true', help='replace output only after successful meshing/checks')
    parser.add_argument('--quiet', action='store_true')
    args = parser.parse_args()
    try:
        report = generate(args.config, args.output, force=args.force, quiet=args.quiet)
    except Exception as error:
        parser.exit(2, f'terrain error: {error}\n')
    print(f"Wrote {args.output}: {report['nodes']} nodes, {report['tets']} tets, "
          f"min SICN={report['min_sicn']:.6g}; report {args.output.with_suffix('.json')}")
    opts = report['solver_options']
    print(f"Solver: -periodic {','.join(map(str, opts['periodic']))} -epsilon {opts['epsilon']:g} "
          '-voltage_bottom 0 -voltage_top 0')
    if opts['inflow_tags']:
        print('Reservoir: set -species_N_inflow_tags 11 for each species')
    if opts['floating_tags']:
        print('Conductors: -floating_tags ' + ','.join(map(str, opts['floating_tags'])))


if __name__ == '__main__':
    main()
