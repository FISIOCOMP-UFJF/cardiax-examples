#!/usr/bin/env python3
"""Virtual electrodes: change of Vm during the pulse and activation times. Needs h5py, numpy, matplotlib."""
import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

CASES = [("cathode", "Cathode, unequal anisotropy"),
         ("anode", "Anode, unequal anisotropy"),
         ("cathode_equal", "Cathode, equal anisotropy")]
T_MAP = 1.0       # ms, during the pulse
VMAX = 10.0       # mV, colour range of the top row
V_ACT = -20.0     # mV, activation threshold


def load(case):
    with h5py.File(f"{case}_output.h5", "r") as f:
        xy = f["geometry/coordinates"][:, :2] / 1000.0   # um -> mm
        t = f["time"][:].ravel()
        vm = f["point_data/vm"][:]
        ve = f["point_data/ve"][:]
    order = np.lexsort((xy[:, 0], xy[:, 1]))
    x, y = np.unique(xy[:, 0].round(4)), np.unique(xy[:, 1].round(4))
    shape = (len(t), len(y), len(x))
    return x, y, t, vm[:, order].reshape(shape), ve[:, order].reshape(shape)


def activation(t, vm):
    """First upward crossing of V_ACT, linear in time; NaN where there is none."""
    up = (vm[:-1] < V_ACT) & (vm[1:] >= V_ACT)
    k = up.argmax(axis=0)
    v0 = np.take_along_axis(vm, k[None], 0)[0]
    v1 = np.take_along_axis(vm, k[None] + 1, 0)[0]
    at = t[k] + (V_ACT - v0) / np.where(v1 == v0, 1, v1 - v0) * (t[k + 1] - t[k])
    return np.where(up.any(axis=0), at, np.nan)


plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9,
                     "xtick.labelsize": 8, "ytick.labelsize": 8})
fig, axes = plt.subplots(2, 3, figsize=(9.5, 4.9), layout="constrained",
                         gridspec_kw={"height_ratios": [2, 1]})

print(f"{'case':<15}{'Vm rest':>9}{'centre':>9}{'min x-axis':>12}{'at x':>7}{'max x-axis':>12}{'at x':>7}"
      f"{'first act.':>12}{'at (x, y)':>14}{'act. 3 mm x':>13}{'2 mm y':>9}")
for col, (case, title) in enumerate(CASES):
    x, y, t, vm, ve = load(case)
    k = int(np.argmin(abs(t - T_MAP)))
    j0, i0 = int(np.argmin(abs(y))), int(np.argmin(abs(x)))
    dv = vm[k] - vm[0]
    at = activation(t, vm)

    # numbers: change of Vm along the fibre through the electrode (x >= 0)
    line = dv[j0, i0:]
    lo, hi = int(line.argmin()), int(line.argmax())
    ja, ia = np.unravel_index(np.nanargmin(at), at.shape)
    print(f"{case:<15}{vm[0].mean():9.1f}{vm[k, j0, i0]:9.1f}{line[lo]:12.2f}{x[i0 + lo]:7.1f}{line[hi]:12.2f}{x[i0 + hi]:7.1f}"
          f"{at[ja, ia]:12.2f}{f'({abs(x[ia]):.1f}, {abs(y[ja]):.2f})':>14}"
          f"{at[j0, np.argmin(abs(x - 3))]:13.2f}{at[np.argmin(abs(y - 2)), i0]:9.2f}")

    ax = axes[0, col]
    im = ax.pcolormesh(x, y, dv, cmap="RdBu_r", vmin=-VMAX, vmax=VMAX, shading="gouraud", rasterized=True)
    ax.contour(x, y, dv, levels=[-1, 1], colors="k", linewidths=0.7)
    ax.set_xlim(-3, 3); ax.set_ylim(-3, 3)
    ax.set_title(title, loc="left")

    ax = axes[1, col]
    im2 = ax.pcolormesh(x, y, at, cmap="viridis", vmin=0, vmax=t[-1], shading="nearest", rasterized=True)
    ax.contour(x, y, at, levels=np.arange(2, t[-1], 2), colors="w", linewidths=0.6)
    ax.set_xlim(x[0], x[-1]); ax.set_ylim(y[0], y[-1])
    ax.set_xlabel("x, along the fibres (mm)")
    for a in axes[:, col]:
        a.set_aspect("equal")
        a.add_patch(plt.Rectangle((-0.2, -0.2), 0.4, 0.4, fill=False, ec="k", lw=1))

axes[0, 0].set_ylabel("y, across the fibres (mm)")
axes[1, 0].set_ylabel("y (mm)")
fig.colorbar(im, ax=axes[0], label=f"Change of Vm at {T_MAP:g} ms (mV)", extend="both")
fig.colorbar(im2, ax=axes[1], label="Activation (ms)")
fig.savefig("virtual_electrodes.png", dpi=160)
print("saved virtual_electrodes.png")
