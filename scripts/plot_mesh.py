"""Visualize an actual first-order Gmsh volume mesh without running the PIC solver.

Writes a four-panel PNG/PDF and a geometry audit JSON. Optional --html writes an
offline, rotatable Plotly view (requires plotly). Other dependencies are listed
in requirements-tools.txt. Run rendering on a compute node on KUDPC.
"""
import argparse
from collections import Counter
import hashlib
from itertools import combinations, product
import json
from pathlib import Path

import gmsh
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.patches import Patch, Rectangle
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import numpy as np


FACES = np.array(list(combinations(range(4), 3)))
EDGES = list(combinations(range(4), 2))
COLORS = {1: "#cce5f3", 2: "#f3b77f"}
NAMES = {1: "Plasma", 2: "Dielectric"}
INK = "#354954"


def read_mesh(path):
    """Read physical volume tags and original node connectivity, without remeshing."""
    gmsh.initialize([], readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("General.NumThreads", 1)
        gmsh.open(str(path))
        tags, xyz, _ = gmsh.model.mesh.getNodes()
        order = np.argsort(tags)
        tags, xyz = tags[order], xyz.reshape(-1, 3)[order]

        def indices(nodes):
            positions = np.searchsorted(tags, nodes)
            if np.any(positions >= len(tags)) or np.any(tags[positions] != nodes):
                raise ValueError("Element references an unknown node")
            return positions

        cells, materials, triangles, boundary_tags = [], [], [], []
        for _, entity in gmsh.model.getEntities(3):
            physical = gmsh.model.getPhysicalGroupsForEntity(3, entity)
            if len(physical) != 1 or physical[0] not in NAMES:
                raise ValueError("Expected volume tags 1 (plasma) or 2 (dielectric)")
            types, _, nodes = gmsh.model.mesh.getElements(3, entity)
            if list(types) != [4]:
                raise ValueError("Only linear tetrahedral volume elements are supported")
            cell = indices(nodes[0]).reshape(-1, 4)
            cells.append(cell)
            materials.extend([int(physical[0])] * len(cell))
        if not cells:
            raise ValueError("Mesh contains no tetrahedra")
        for _, entity in gmsh.model.getEntities(2):
            physical = gmsh.model.getPhysicalGroupsForEntity(2, entity)
            if not len(physical):
                continue
            types, _, nodes = gmsh.model.mesh.getElements(2, entity)
            if list(types) != [2] or len(physical) != 1:
                raise ValueError("Expected linear triangles with one boundary tag")
            tri = indices(nodes[0]).reshape(-1, 3)
            triangles.append(tri)
            boundary_tags.extend([int(physical[0])] * len(tri))
        return (xyz, np.concatenate(cells), np.array(materials),
                np.concatenate(triangles) if triangles else np.empty((0, 3), dtype=int),
                np.array(boundary_tags))
    finally:
        gmsh.finalize()


def exposed_faces(cells, materials):
    """Faces belonging to exactly one cell of a selected collection."""
    faces = cells[:, FACES].reshape(-1, 3)
    keys = np.sort(faces, axis=1)
    _, first, counts = np.unique(keys, axis=0, return_index=True, return_counts=True)
    if np.any(counts > 2):
        raise ValueError("Non-manifold volume mesh")
    index = first[counts == 1]
    return faces[index], np.repeat(materials, 4)[index]


def plane_slice(points, cells, materials, axis, level):
    """Intersect tetrahedra with a plane; keep the triangle/quadrilateral outlines.

    At a coplanar internal face, choose the positive-side cell to avoid counting
    the same face twice. No interpolation, smoothing, or 2D remeshing is used.
    """
    tolerance = float(np.ptp(points, axis=0).max()) * 1e-10
    planar = [d for d in range(3) if d != axis]
    polygons, labels, areas = [], [], []
    vertices = points[cells]
    distances = vertices[:, :, axis] - level
    candidates = np.flatnonzero((distances.min(axis=1) <= tolerance)
                               & (distances.max(axis=1) > tolerance))
    for i in candidates:
        xyz, d = vertices[i], distances[i]
        intersections = list(xyz[np.abs(d) <= tolerance])
        for a, b in EDGES:
            if (d[a] < -tolerance and d[b] > tolerance
                    or d[b] < -tolerance and d[a] > tolerance):
                intersections.append(xyz[a] + d[a] / (d[a] - d[b]) * (xyz[b] - xyz[a]))
        if len(intersections) < 3:
            continue
        polygon = np.array(intersections)
        polygon[:, axis] = level
        flat = polygon[:, planar]
        center = flat.mean(axis=0)
        order = np.argsort(np.arctan2(flat[:, 1] - center[1], flat[:, 0] - center[0]))
        polygon, flat = polygon[order], flat[order]
        area = .5 * abs(np.dot(flat[:, 0], np.roll(flat[:, 1], -1))
                       - np.dot(flat[:, 1], np.roll(flat[:, 0], -1)))
        if area <= tolerance**2:
            continue
        if len(polygon) not in (3, 4):
            raise ValueError("A tetrahedron section must have three or four vertices")
        polygons.append(polygon)
        labels.append(materials[i])
        areas.append(area)
    if not polygons:
        raise ValueError("The slice does not intersect the mesh")
    return polygons, np.array(labels), np.array(areas)


def box_edges(lo, hi):
    corners = np.array(list(product(*zip(lo, hi))))
    return [corners[[a, b]] for a, b in combinations(range(8), 2)
            if np.count_nonzero(corners[a] != corners[b]) == 1]


def setup_3d(ax, lo, hi, axis):
    for edge in box_edges(lo, hi):
        ax.plot(*edge.T, color=INK, lw=.6, alpha=.5)
    ax.set(xlim=(lo[0], hi[0]), ylim=(lo[1], hi[1]), zlim=(lo[2], hi[2]),
           xlabel=r"$x/L_0$", ylabel=r"$y/L_0$", zlabel=r"$z/L_0$")
    ax.set_box_aspect(hi - lo)
    ax.set_proj_type("ortho")
    # Look toward the removed (negative-axis) half.
    ax.view_init(elev=-23 if axis == 2 else 23, azim=-145 if axis == 0 else -65)
    ax.tick_params(labelsize=8, pad=0)
    for d, dim in enumerate((ax.xaxis, ax.yaxis, ax.zaxis)):
        ticks = np.linspace(lo[d], hi[d], 3)
        dim.set_ticks(ticks[1:] if d == 1 else ticks)
        dim.set_pane_color((1, 1, 1, 0))
    ax.grid(False)


def add_surface(ax, polygons, material):
    if len(polygons):
        artist = Poly3DCollection(polygons, facecolors=COLORS[material],
                                  edgecolors=INK, linewidths=.25, shade=True)
        ax.add_collection3d(artist)


def static_figure(points, interface, cut_faces, cut_material, polygons, labels,
                  axis, level, prefix, total_cells):
    lo, hi = points.min(axis=0), points.max(axis=0)
    planar = [d for d in range(3) if d != axis]
    axis_name = "xyz"[axis]
    plt.rcParams.update({"font.size": 10, "font.family": "DejaVu Sans",
                         "axes.labelcolor": INK, "text.color": INK,
                         "axes.titleweight": "bold", "pdf.fonttype": 42})
    fig = plt.figure(figsize=(10, 9))
    gs = fig.add_gridspec(2, 2, left=.08, right=.95, bottom=.14, top=.86,
                          hspace=.38, wspace=.28)
    ax = fig.add_subplot(gs[0, 0], projection="3d")
    setup_3d(ax, lo, hi, axis)
    add_surface(ax, points[interface], 2)
    ax.set_title("(a) Original interface triangles", pad=4)
    ax = fig.add_subplot(gs[0, 1], projection="3d")
    setup_3d(ax, lo, hi, axis)
    # One collection is essential: mplot3d sorts faces within a collection, and
    # separate material collections can incorrectly paint plasma over the solid.
    ax.add_collection3d(Poly3DCollection(
        points[cut_faces], facecolors=[COLORS[m] for m in cut_material],
        edgecolors=INK, linewidths=.3))
    ax.set_title(f"(b) Whole-cell cutaway: centroid {axis_name} >= {level:g}", pad=4, fontsize=10)

    # Zoom around a point on the material interface in the slice, if available.
    solid_vertices = [p[:, planar] for p, m in zip(polygons, labels) if m == 2]
    if solid_vertices:
        solid = np.concatenate(solid_vertices)
        target = np.array([solid[:, 0].max(), np.median(solid[:, 1])])
    else:
        target = (lo[planar] + hi[planar]) / 2
    halfwidth = .13 * min((hi - lo)[planar])
    zoom_lo = np.maximum(lo[planar], target - halfwidth)
    zoom_hi = np.minimum(hi[planar], target + halfwidth)
    for column in (0, 1):
        ax = fig.add_subplot(gs[1, column])
        for material in NAMES:
            flat = [p[:, planar] for p, m in zip(polygons, labels) if m == material]
            ax.add_collection(PolyCollection(flat, facecolors=COLORS[material],
                                             edgecolors=INK, linewidths=.35 if column == 0 else .65))
        ax.set_aspect("equal")
        lower, upper = (lo[planar], hi[planar]) if column == 0 else (zoom_lo, zoom_hi)
        ax.set(xlim=(lower[0], upper[0]), ylim=(lower[1], upper[1]),
               xlabel=f"${'xyz'[planar[0]]}/L_0$", ylabel=f"${'xyz'[planar[1]]}/L_0$")
        ax.set_title(f"(c) Exact plane section: {axis_name} = {level:g}" if column == 0
                     else "(d) Same section: interface detail", pad=10)
        if column == 0:
            ax.add_patch(Rectangle(zoom_lo, *(zoom_hi - zoom_lo), fill=False,
                                   edgecolor="#b32642", linewidth=1.4, linestyle="--"))
        else:
            for spine in ax.spines.values():
                spine.set_edgecolor("#b32642")
    fig.suptitle("Actual Gmsh mesh | " + f"{len(points):,} nodes / {total_cells:,} tetrahedra",
                 fontsize=15, fontweight="bold", y=.98)
    fig.legend(handles=[Patch(facecolor=COLORS[m], edgecolor=INK, label=NAMES[m])
                        for m in NAMES], loc="upper center", bbox_to_anchor=(.5, .95),
               ncol=2, frameon=False)
    fig.text(.5, .025, "Lengths normalized by L0. Cutaway removes whole cells; "
             "plane sections contain triangles and quadrilaterals.\n"
             "Geometry only: no electric field, particles, or adaptive remeshing.",
             ha="center", va="bottom", fontsize=9, linespacing=1.5)
    for suffix in (".png", ".pdf"):
        fig.savefig(prefix.with_suffix(suffix), dpi=220, facecolor="white")
    plt.close(fig)


def interactive_figure(points, interface, cut_faces, cut_material, polygons, labels,
                       axis, level, destination):
    try:
        import plotly.graph_objects as go
    except ImportError as error:
        raise RuntimeError("--html requires the optional plotly package") from error
    fig = go.Figure()
    groups = []

    def lines(polylines):
        return np.array([point for line in polylines
                         for point in [*line, [np.nan] * 3]])

    def add_mesh(polys, material, group):
        if not len(polys):
            return
        vertices, triangles = [], []
        for polygon in polys:
            start = len(vertices)
            vertices.extend(polygon)
            triangles.extend([[start, start + i, start + i + 1]
                              for i in range(1, len(polygon) - 1)])
        xyz, tris = np.array(vertices), np.array(triangles)
        fig.add_trace(go.Mesh3d(x=xyz[:, 0], y=xyz[:, 1], z=xyz[:, 2],
                               i=tris[:, 0], j=tris[:, 1], k=tris[:, 2],
                               color=COLORS[material], flatshading=True, name=NAMES[material],
                               hoverinfo="skip", showlegend=False, visible=group == "cutaway"))
        wire = lines([np.vstack([p, p[0]]) for p in polys])
        fig.add_trace(go.Scatter3d(x=wire[:, 0], y=wire[:, 1], z=wire[:, 2],
                                  mode="lines", line=dict(color=INK, width=2),
                                  name=NAMES[material], hoverinfo="skip",
                                  showlegend=False, visible=group == "cutaway"))
        groups.extend([group, group])

    add_mesh(points[interface], 2, "interface")
    for material in NAMES:
        add_mesh(points[cut_faces[cut_material == material]], material, "cutaway")
        add_mesh([p for p, m in zip(polygons, labels) if m == material], material, "slice")
    wire = lines(box_edges(points.min(axis=0), points.max(axis=0)))
    fig.add_trace(go.Scatter3d(x=wire[:, 0], y=wire[:, 1], z=wire[:, 2],
                              mode="lines", line=dict(color="#6b7981", width=2),
                              hoverinfo="skip", showlegend=False))
    groups.append("all")
    buttons = [dict(label=name, method="update",
                    args=[{"visible": [g in (group, "all") for g in groups]}])
               for group, name in (("interface", "表面の三角形"),
                                   ("cutaway", "四面体の切り開き"),
                                   ("slice", "平面との交差"))]
    eye = {0: dict(x=-1.8, y=-1.2, z=.9), 1: dict(x=1.2, y=-1.8, z=.9),
           2: dict(x=1.2, y=-1.8, z=-.9)}[axis]
    fig.update_layout(
        title=dict(text="実際の Gmsh メッシュ：ドラッグで回転、スクロールで拡大", x=.03),
        scene=dict(aspectmode="data", xaxis_title="x / L0", yaxis_title="y / L0",
                   zaxis_title="z / L0", camera=dict(eye=eye)),
        margin=dict(l=0, r=0, b=75, t=115),
        updatemenus=[dict(type="buttons", direction="right", active=1,
                         x=.03, y=1.08, buttons=buttons)],
        annotations=[dict(x=.5, y=-.09, xref="paper", yref="paper", showarrow=False,
                          text=f"青：プラズマ　橙：誘電体　|　断面 {'xyz'[axis]} = {level:g}"
                               "<br>切り開きは重心で要素を選別。断面は同じ四面体の正確な切り口。"
                               "電場・粒子の計算結果ではありません。")],
        paper_bgcolor="white", uirevision="mesh")
    destination.parent.mkdir(parents=True, exist_ok=True)
    fig.write_html(destination, include_plotlyjs=True, full_html=True,
                   config={"responsive": True, "displaylogo": False, "scrollZoom": True})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mesh", type=Path)
    parser.add_argument("--output", type=Path, required=True,
                        help="output filename prefix for PNG, PDF, JSON")
    parser.add_argument("--slice-axis", choices=list("xyz"), default="y")
    parser.add_argument("--slice-value", type=float, help="default: domain midpoint")
    parser.add_argument("--html", type=Path, help="optional offline rotatable view (needs plotly)")
    args = parser.parse_args()
    points, cells, materials, triangles, boundary_tags = read_mesh(args.mesh)
    axis = "xyz".index(args.slice_axis)
    lo, hi = points[:, axis].min(), points[:, axis].max()
    level = (lo + hi) / 2 if args.slice_value is None else args.slice_value
    if not lo < level < hi:
        parser.error("--slice-value must be strictly inside the mesh bounding box")
    interface = triangles[boundary_tags == 30]
    shared = set(map(tuple, np.sort(interface, axis=1)))
    for material in NAMES:
        boundary, _ = exposed_faces(cells[materials == material], materials[materials == material])
        shared &= set(map(tuple, np.sort(boundary, axis=1)))
    if len(shared) != len(interface):
        raise ValueError("Tag 30 triangles are not shared plasma/dielectric element faces")
    selected = points[cells].mean(axis=1)[:, axis] >= level
    cut_faces, cut_material = exposed_faces(cells[selected], materials[selected])
    polygons, labels, areas = plane_slice(points, cells, materials, axis, level)
    xyz = points[cells]
    volumes = np.abs(np.einsum("ij,ij->i", xyz[:, 1] - xyz[:, 0],
                              np.cross(xyz[:, 2] - xyz[:, 0], xyz[:, 3] - xyz[:, 0]))) / 6
    report = {
        "mesh": str(args.mesh), "mesh_sha256": hashlib.sha256(args.mesh.read_bytes()).hexdigest(),
        "nodes": len(points), "tetrahedra": {NAMES[m]: int(np.count_nonzero(materials == m)) for m in NAMES},
        "volume": {NAMES[m]: float(volumes[materials == m].sum()) for m in NAMES},
        "interface_triangles": len(interface), "shared_interface_triangles": len(shared),
        "cutaway": {"axis": args.slice_axis, "level": level,
                    "selection": "cell centroid >= level; whole tetrahedra, no clipping",
                    "retained_tetrahedra": int(selected.sum()), "exposed_triangles": len(cut_faces)},
        "slice": {"axis": args.slice_axis, "level": level,
                  "polygons_by_vertex_count": dict(sorted(Counter(map(len, polygons)).items())),
                  "area": {NAMES[m]: float(areas[labels == m].sum()) for m in NAMES}},
        "note": "Geometry only. The slice is not a separately generated 2D mesh.",
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    static_figure(points, interface, cut_faces, cut_material, polygons, labels,
                  axis, level, args.output, len(cells))
    if args.html:
        interactive_figure(points, interface, cut_faces, cut_material, polygons, labels,
                           axis, level, args.html)
    args.output.with_suffix(".json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
