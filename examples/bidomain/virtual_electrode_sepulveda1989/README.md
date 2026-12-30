# Current injection into a passive anisotropic sheet (Sepulveda, Roth and Wikswo, 1989)

A point cathode of 4 mA/mm in the extracellular space of an infinite 2D sheet of passive tissue, fibres along x.
By symmetry only a quarter of a disc is solved, as in the paper. The three cases are the columns of its Table 1:

| Case | sigma_if, sigma_is (S/mm) | sigma_ef, sigma_es (S/mm) | Ratios |
|---|---|---|---|
| `equal` | 3.43e-4, 5.96e-5 | 6.25e-4, 1.09e-4 | 5.75 and 5.73 |
| `nominal` | 2e-4, 2e-5 | 8e-4, 2e-4 | 10 and 4 |
| `reciprocal` | 2e-4, 2e-5 | 2e-5, 2e-4 | 10 and 1/10 |

S/mm and mS/um are the same number, so the values go into the TOML unchanged.

## How to run

With `bidomain` in the PATH, and `h5py`, `numpy`, `scipy` and `matplotlib` installed:

```bash
./run.sh
```

The script writes the mesh, runs the three cases (a few seconds each), prints the tables and saves `sepulveda1989.png`.

## How the setup of the paper is reproduced

- **Steady state.** The solver is transient, so each case runs for 10 ms until nothing changes. With `theta = 1.0`
  the steady state does not depend on `dt`.
- **Passive membrane.** The `SODE` cell model is dv/dt = -2 v, a passive membrane of 2 mS/cm^2 with Cm = 1 uF/cm^2.
  The steady state depends only on beta/Rm, 200 / 200000 S/mm^3 in the paper. The TOML gets the same ratio
  with `surface_to_volume = 0.05`. The time course therefore has no meaning here, only the final state has.
- **Electrode.** One node at the origin receives a quarter of the current. The value in the TOML depends on the mesh
  spacing `h` at the origin, and `make_mesh.py` prints the right one.
- **Return at infinity.** The paper has infinity elements at 4.2 mm. Here the mesh goes on to 20 mm, where ve = 0.
  This changes vi and ve by a constant that depends on the radius, so compare Vm, not ve, with the paper.

## Expected result

![Vm in the quarter of disc and along the axes](sepulveda1989_expected.png)

Top: Vm with contours every 10 mV up to 180 mV, zero in bold (Fig. 3 c, f, i of the paper). Bottom: Vm along the axes (Fig. 2).

Equal ratios, Vm in mV on the x axis, against Table 2 of the paper:

| x (mm) | Paper, analytic | Paper, FEM | cardiax | Integral |
|---|---|---|---|---|
| 0.1 | 4135.75 | 4162.05 | 4151.43 | 4132.61 |
| 0.3 | 1783.48 | 1782.41 | 1781.79 | 1780.83 |
| 0.5 | 940.83 | 935.63 | 938.80 | 938.69 |
| 1.0 | 238.90 | 238.72 | 237.71 | 237.69 |
| 1.5 | 68.45 | 68.22 | 67.81 | 67.75 |
| 2.0 | 20.66 | 20.63 | 20.32 | 20.21 |
| 2.5 | 6.42 | 6.42 | 6.20 | 6.10 |
| 3.0 | 2.03 | 2.03 | 1.89 | 1.79 |

"Integral" is the exact solution for the infinite sheet with the conductivities as printed in Table 1. Their two ratios
are not quite equal (5.755 and 5.734), which explains most of the difference from the paper far from the electrode.

The paper has no table for the other two cases, so the script compares them with the same integral. Vm changes
sign on the x axis at 0.97 mm (`nominal`) and 0.26 mm (`reciprocal`), as in the integral. The text of the paper says
about 1.5 mm and 0.3 mm, but in its own Fig. 3 f the zero contour meets the x axis close to 1 mm.

## Limits

- The potentials reach several volts because the tissue is linear and the source is a point. They are not physiological.
- At the electrode node Vm depends on the mesh, since the exact solution is infinite there.

## Reference

N. G. Sepulveda, B. J. Roth and J. P. Wikswo, "Current injection into a two-dimensional anisotropic bidomain",
Biophysical Journal 55:987-999, 1989. https://pmc.ncbi.nlm.nih.gov/articles/PMC1330535
