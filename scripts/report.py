"""Build standalone figures and a machine-readable verification report from actual outputs.

Run on a compute node. Requires requirements-tools.txt. No simulation is launched.
"""
import argparse
import csv
import json
import re
from pathlib import Path
import xml.etree.ElementTree as ET

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import numpy as np


def csv_data(path):
    with path.open() as stream:
        rows = list(csv.DictReader(stream))
    return {key: np.array([float(row[key]) for row in rows]) for key in rows[0]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", type=Path, default=Path("runs"))
    parser.add_argument("--output", type=Path, default=Path("docs/results"))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    log = (args.runs / "logs/verify1.log").read_text()
    if "ALL VERIFICATIONS PASSED" not in log:
        raise ValueError("verification suite has not passed")
    match = re.search(r"phi_errors=([\d.e+,-]+) E_errors=([\d.e+,-]+) orders=([\d.e+,-]+)", log)
    potential, field, orders = [list(map(float, group.split(","))) for group in match.groups()]
    curved = re.search(r"curved_interface phi_errors=([\d.e+,-]+) surface_E_errors=([\d.e+,-]+)", log)
    curve_phi, curve_e = [list(map(float, group.split(","))) for group in curved.groups()]
    coarse = csv_data(args.runs / "verify1/plasma_oscillation_n8.csv")
    fine = csv_data(args.runs / "verify1/plasma_oscillation_n16.csv")
    sphere = csv_data(args.runs / "sphere/diagnostics.csv")
    report = {
        "poisson": {"n": [4, 8, 16], "potential_l2": potential, "electric_l2": field, "orders": orders},
        "curved_interface": {"n": [4, 8], "potential_l2": curve_phi, "normal_e_rms": curve_e},
        "plasma": {"mode_error_n8": float(max(abs(coarse["charge_mode"]-coarse["cos_time"]))),
                   "mode_error_n16": float(max(abs(fine["charge_mode"]-fine["cos_time"]))),
                   "relative_energy_drift": float(max(abs(fine["energy"]/fine["energy"][0]-1)))},
        "sphere": {"steps": int(sphere["step"][-1]), "final_particles": int(sphere["particles"][-1]),
                   "final_surface_charge": float(sphere["q_surface"][-1]),
                   "max_charge_defect": float(max(abs(sphere["charge_defect"]))),
                   "max_poisson_relative_residual": float(max(sphere["poisson_relative_residual"]))},
    }
    comparison = args.runs / "rank_comparison.json"
    if comparison.exists():
        report["rank_comparison"] = json.loads(comparison.read_text())
    scaling = []
    for ranks in [1, 2, 4, 8, 16]:
        path = args.runs / f"scale{ranks}/summary.txt"
        if path.exists():
            values = {k: float(v) for k, v in (line.split("=", 1) for line in path.read_text().splitlines())}
            d = csv_data(path.parent / "diagnostics.csv")
            values["max_charge_defect"] = float(max(abs(d["charge_defect"])))
            values["final_surface_charge"] = float(d["q_surface"][-1])
            values["initial_particles"] = int(d["particles"][0])
            values["final_particles"] = int(d["particles"][-1])
            scaling.append(values)
    report["scaling"] = scaling
    (args.output / "validation.json").write_text(json.dumps(report, indent=2) + "\n")
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(2, 2, figsize=(11, 8), constrained_layout=True)
    ax = axes[0, 0]
    ax.loglog([4, 8, 16], potential, "o-", label=f"Potential (order {orders[0]:.2f})")
    ax.loglog([4, 8, 16], field, "s-", label=f"Electric field (order {orders[1]:.2f})")
    ax.set(xlabel="Mesh divisions n", ylabel="L2 error", title="Poisson manufactured solution")
    ax.legend()
    ax = axes[0, 1]
    ax.plot(fine["time"], fine["cos_time"], "k--", label="Continuum cos(omega_pe t)")
    ax.plot(coarse["time"], coarse["charge_mode"], label="PIC, n=8")
    ax.plot(fine["time"], fine["charge_mode"], label="PIC, n=16")
    ax.set(xlabel="omega_pe t", ylabel="Normalized charge mode", title="Cold plasma, equal-potential electrodes")
    ax.legend(fontsize=8)
    ax = axes[1, 0]
    for key, label in [("q_plasma", "Plasma"), ("q_surface", "Dielectric"), ("q_electrode", "Electrodes")]:
        ax.plot(sphere["time"], sphere[key], label=label)
    ax.set(xlabel="Normalized time", ylabel="Normalized charge", title="Unstructured sphere: transient charge balance")
    ax.legend()
    ax = axes[1, 1]
    if scaling:
        ranks = [v["ranks"] for v in scaling]
        times = [v["solve_seconds"]+v["drift_seconds"] for v in scaling]
        ax.plot(ranks, times, "o-", label="Deposit + solve + drift")
        ax.plot(ranks, [times[0]/r for r in ranks], "k--", label="Ideal 1/P")
        ax.set(xlabel="MPI ranks", ylabel="Seconds for 10 steps", title="Small strong-scaling sample (I/O excluded)")
        ax.legend(fontsize=8)
    else:
        ax.plot([4, 8], curve_e, "o-")
        ax.set(xlabel="Mesh divisions n", ylabel="Normal E RMS error", title="Curved dielectric manufactured solution")
    fig.savefig(args.output / "verification.png", dpi=160)
    fig.savefig(args.output / "verification.pdf")
    plt.close(fig)

    manifests = sorted((args.runs / "sphere").glob("surface_*.pvtp"))
    triangles, sigma = [], []
    for piece in ET.parse(manifests[-1]).getroot().findall("PPolyData/Piece"):
        root = ET.parse(args.runs / "sphere" / piece.attrib["Source"]).getroot()
        coords = np.fromstring(root.find(".//Points/DataArray").text or "", sep=" ").reshape(-1, 3, 3)
        values = np.fromstring(root.find(".//CellData/DataArray[@Name='sigma_mean']").text or "", sep=" ")
        triangles.extend(coords)
        sigma.extend(values)
    sigma = np.array(sigma)
    fig = plt.figure(figsize=(7, 6), constrained_layout=True)
    ax = fig.add_subplot(projection="3d")
    limit = max(abs(sigma.min()), abs(sigma.max()))
    colors = Normalize(-limit, limit)
    artist = Poly3DCollection(triangles, facecolors=plt.cm.coolwarm(colors(sigma)), edgecolor="#666666", linewidth=.15)
    ax.add_collection3d(artist)
    ax.set(xlim=(.28, .72), ylim=(.28, .72), zlim=(.28, .72), xlabel="x/L0", ylabel="y/L0", zlabel="z/L0", title="Dielectric sphere: accumulated free surface charge")
    ax.set_box_aspect((1, 1, 1))
    fig.colorbar(plt.cm.ScalarMappable(norm=colors, cmap="coolwarm"), ax=ax, shrink=.65, label="sigma_mean / (e n0 L0)")
    fig.savefig(args.output / "sphere_surface.png", dpi=160)
    fig.savefig(args.output / "sphere_surface.pdf")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
