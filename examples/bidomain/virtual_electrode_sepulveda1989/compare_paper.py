#!/usr/bin/env python3
"""Steady state of the three cases against Table 2 of the paper and against the exact Fourier
integral for the infinite sheet. Needs h5py, numpy, scipy and matplotlib."""
import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.tri import Triangulation
from scipy.special import exp1, expi

I0 = 4e-3             # A/mm
G = 200 / 200000      # beta/Rm, S/mm^3
CASES = [("equal", "Equal ratios", (3.43e-4, 5.96e-5, 6.25e-4, 1.09e-4)),
         ("nominal", "Nominal", (2e-4, 2e-5, 8e-4, 2e-4)),
         ("reciprocal", "Reciprocal", (2e-4, 2e-5, 2e-5, 2e-4))]
TABLE2 = [(0.1, 4135.75, 4162.05), (0.3, 1783.48, 1782.41), (0.5, 940.83, 935.63), (1.0, 238.90, 238.72),
          (1.5, 68.45, 68.22), (2.0, 20.66, 20.63), (2.5, 6.42, 6.42), (3.0, 2.03, 2.03)]


def exact(x, y, sigma, n=40000):
    """Vm (mV) of a cathode in an infinite sheet: the Fourier integral, with the radial part in closed form."""
    ix, iy, ex, ey = sigma
    th = (np.arange(n) + 0.5) * np.pi / n
    ai = ix * np.cos(th) ** 2 + iy * np.sin(th) ** 2
    ae = ex * np.cos(th) ** 2 + ey * np.sin(th) ** 2
    m = np.sqrt(G * (ai + ae) / (ai * ae))
    z = m * abs(x * np.cos(th) + y * np.sin(th))
    big = z > 40
    zs = np.where(big, 1.0, z)
    F = np.where(big, -1 / z ** 2 - 6 / z ** 4, 0.5 * (np.exp(zs) * exp1(zs) - np.exp(-zs) * expi(zs)))
    return 1000 * I0 / (2 * np.pi ** 2) * np.sum(F / ae) * np.pi / n


def load(case):
    with h5py.File(f"{case}_output.h5", "r") as f:
        xy = f["geometry/coordinates"][:, :2] / 1000.0      # um -> mm
        vm, ve = f["point_data/vm"][:], f["point_data/ve"][:]
    change = abs(vm[-1] - vm[-2]).max()
    return xy, vm[-1].ravel(), ve[-1].ravel(), change


def axis_values(xy, v, d):
    """Values on the x axis (d = 0) or on the y axis (d = 1)."""
    on = np.where(abs(xy[:, 1 - d]) < 1e-6)[0]
    on = on[np.argsort(xy[on, d])]
    return xy[on, d], v[on]


def crossing(x, v):
    k = np.where((v[:-1] > 0) & (v[1:] <= 0))[0]
    return x[k[0]] + v[k[0]] * (x[k[0] + 1] - x[k[0]]) / (v[k[0]] - v[k[0] + 1]) if len(k) else np.nan


data = {c: load(c) for c, *_ in CASES}
for c in data:
    print(f"{c}: largest change of Vm in the last ms {data[c][3]:.1e} mV")

print("\nEqual ratios, Vm on the x axis (mV), Table 2 of the paper")
print("(the integral uses the conductivities of Table 1, whose two ratios are 5.755 and 5.734, not quite equal)")
print(f"{'x (mm)':>7}{'analytic':>10}{'paper FEM':>11}{'cardiax':>10}{'integral':>10}")
x, v = axis_values(*data["equal"][:2], 0)
for d, an, fem in TABLE2:
    c = np.interp(d, x, v)
    print(f"{d:7.2f}{an:10.2f}{fem:11.2f}{c:10.2f}{exact(d, 0, CASES[0][2]):10.2f}")

print("\nThe other two cases, Vm (mV) against the exact integral")
print(f"{'case':<12}{'axis':>5}" + "".join(f"{d:>18.1f} mm" for d in (0.3, 1.0, 2.0, 3.0)))
for case, _, sigma in CASES[1:]:
    for d in (0, 1):
        x, v = axis_values(*data[case][:2], d)
        cells = [f"{np.interp(r, x, v):9.2f} ({exact(*((r, 0) if d == 0 else (0, r)), sigma):8.2f})" for r in (0.3, 1.0, 2.0, 3.0)]
        print(f"{case:<12}{'xy'[d]:>5}" + "".join(f"{s:>21}" for s in cells))
print("cardiax, with the exact value in brackets\n")
for case, _, sigma in CASES[1:]:
    x, v = axis_values(*data[case][:2], 0)
    r = np.linspace(0.1, 3, 291)
    print(f"{case}: Vm changes sign on the x axis at {crossing(x, v):.2f} mm "
          f"(exact {crossing(r, np.array([exact(q, 0, sigma, 8000) for q in r])):.2f})")

plt.rcParams.update({"font.size": 10, "axes.titlesize": 10, "xtick.labelsize": 9, "ytick.labelsize": 9})
fig, axes = plt.subplots(2, 3, figsize=(9.5, 6.2), layout="constrained", gridspec_kw={"height_ratios": [1.25, 1]})
levels = np.r_[np.arange(-180, 0, 10), np.arange(10, 190, 10)]
for col, (case, title, sigma) in enumerate(CASES):
    xy, vm, ve, _ = data[case]
    keep = np.hypot(*xy.T) < 6
    tri = Triangulation(*xy[keep].T)
    ax = axes[0, col]
    im = ax.tricontourf(tri, vm[keep], levels=np.linspace(-180, 180, 37), cmap="RdBu_r", extend="both")
    ax.tricontour(tri, vm[keep], levels=levels, colors="k", linewidths=0.4, linestyles="solid")
    if vm[keep].min() < -1:
        ax.tricontour(tri, vm[keep], levels=[0], colors="k", linewidths=1.6)
    arc = np.linspace(0, np.pi / 2, 100)
    ax.fill(np.r_[4.2 * np.cos(arc), 0, 4.5, 4.5], np.r_[4.2 * np.sin(arc), 4.5, 4.5, 0], color="w", zorder=3)
    ax.plot(4.2 * np.cos(arc), 4.2 * np.sin(arc), "k", lw=1, zorder=4)
    ax.set(xlim=(0, 4.4), ylim=(0, 4.4), xlabel="x, along the fibres (mm)", aspect="equal")
    ax.set_title(title, loc="left")
    ax.set_xticks(range(5)); ax.set_yticks(range(5))
    ax.spines[["top", "right"]].set_visible(False)

    ax = axes[1, col]
    for d, color, marker in ((0, "#1f5fa8", "o"), (1, "#c0561a", "s")):
        r, v = axis_values(xy, vm, d)
        ax.plot(r[1:], v[1:] / 1000, color=color, label=f"cardiax, {'xy'[d]} axis")
        q = np.array([0.15, 0.2, 0.3, 0.4, 0.6, 0.8, 1.0, 1.5, 2.0, 2.5])
        ax.plot(q, [exact(*((p, 0) if d == 0 else (0, p)), sigma) / 1000 for p in q], marker, color=color,
                mfc="none", ms=5, label=f"exact, {'xy'[d]} axis")
    ax.axhline(0, color="0.6", lw=0.7, zorder=0)
    ax.set(xlim=(0, 2.6), ylim=[(-0.5, 5), (-0.5, 5), (-2, 20)][col], xlabel="Distance from the electrode (mm)")
    ax.spines[["top", "right"]].set_visible(False)
axes[0, 0].set_ylabel("y, across the fibres (mm)")
axes[1, 0].set_ylabel("Vm (V)")
axes[1, 0].legend(frameon=False, fontsize=9)
fig.colorbar(im, ax=axes[0], label="Vm (mV)", ticks=[-180, -90, 0, 90, 180])
fig.savefig("sepulveda1989.png", dpi=160)
print("saved sepulveda1989.png")
