#!/usr/bin/env python3
"""
APD across the wall (x), from the HDF5 output of the three wedge runs.

  python3 plot_apd.py --dt 0.5

--dt is [time] dt_output, in ms (the /time dataset of the HDF5 is i*dt, not
i*dt_output, so it is not used here).

The APD runs from the upstroke (-40 mV) to repolarization at a fixed potential
(--level, -70 mV). A fraction of the amplitude (APD90) would be distorted near
x = 0, where the stimulus current itself raises the peak.
"""
import argparse
import h5py
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

p = argparse.ArgumentParser()
p.add_argument("--dt", type=float, default=0.5)
p.add_argument("--level", type=float, default=-70.0, help="repolarization potential [mV]")
p.add_argument("-o", "--output", default="apd_wedge.png")
a = p.parse_args()

NAMES = {2: "endo", 1: "M", 0: "epi"}


def read(case):
    """Coordinates x [mm], Vm(t, node) and tags on the central line y, z = mid."""
    with h5py.File(f"{case}_output.h5") as f:
        X = f["/geometry/coordinates"][:]
        mid = 0.5 * (X.min(axis=0) + X.max(axis=0))
        line = np.where(np.all(np.abs(X[:, 1:] - mid[1:]) < 1e-6, axis=1))[0]
        line = line[np.argsort(X[line, 0])]
        vm = f["/point_data/vm"][:][:, line]
        tags = f["/point_data/celltype"][:][line].astype(int)
    return X[line, 0] / 1000.0, vm, tags


def crossing(v, level, k):
    """Time (in samples) where v crosses level between samples k and k+1."""
    return k + (level - v[k]) / (v[k + 1] - v[k])


def apd(v):
    """Activation time and APD, both linearly interpolated between samples."""
    up = crossing(v, -40.0, np.where((v[:-1] < -40.0) & (v[1:] >= -40.0))[0][0])
    kmax = int(v.argmax())
    down = np.where((v[kmax:-1] > a.level) & (v[kmax + 1:] <= a.level))[0]
    if len(down) == 0:
        return up * a.dt, np.nan
    return up * a.dt, (crossing(v, a.level, kmax + down[0]) - up) * a.dt


cases = {
    "wedge_uncoupled": ("isolated cells (no coupling)", "#6B6B6B", "--"),
    "wedge_hetero":    ("endo / M / epi", "#0072B2", "-"),
    "wedge_m":         ("all M", "#D55E00", "-."),
}

plt.rcParams.update({"font.size": 10, "axes.spines.top": False,
                     "axes.spines.right": False})
fig, ax = plt.subplots(figsize=(6, 4), layout="constrained")
table = []
for case, (label, color, ls) in cases.items():
    x, vm, tags = read(case)
    res = np.array([apd(vm[:, i]) for i in range(len(x))])
    ax.plot(x, res[:, 1], ls, color=color, lw=2, label=label)
    table += [res[:, 0], res[:, 1]]
    if case == "wedge_hetero":
        edges = np.where(np.diff(tags) != 0)[0]
        bounds = [x[0]] + [0.5 * (x[e] + x[e + 1]) for e in edges] + [x[-1]]
        for b in bounds[1:-1]:
            ax.axvline(b, color="0.8", lw=1, zorder=0)
        names = [NAMES[tags[0]]] + [NAMES[tags[e + 1]] for e in edges]
        for lo, hi, n in zip(bounds[:-1], bounds[1:], names):
            ax.text(0.5 * (lo + hi), 1.01, n, ha="center", va="bottom",
                    transform=ax.get_xaxis_transform())
        for n, t in (("endo", 2), ("M", 1), ("epi", 0)):
            print(f"{n:5s} APD {res[tags == t, 1].min():.1f} - {res[tags == t, 1].max():.1f} ms")
    act = res[:, 0]
    print(f"{case}: APD {np.nanmin(res[:, 1]):.1f} - {np.nanmax(res[:, 1]):.1f} ms, "
          f"activation of the last node {act[-1]:.1f} ms")

ax.set_xlabel("x, from endocardium to epicardium (mm)")
ax.set_ylabel(f"APD at {a.level:.0f} mV (ms)")
ax.margins(x=0.02, y=0.08)
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=3, frameon=False, fontsize=9)
fig.savefig(a.output, dpi=200)
np.savetxt("apd_wedge.csv", np.column_stack([x] + table), delimiter=",", fmt="%.4f",
           header="x_mm,act_uncoupled,apd_uncoupled,act_hetero,apd_hetero,act_m,apd_m",
           comments="")
