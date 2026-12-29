# Virtual electrodes in an anisotropic sheet

Extracellular stimulation of a 2D sheet with a small electrode at the centre and fibres along x (20 x 10 mm, LR1 cell model).
This is the problem studied by Sepulveda, Roth and Wikswo (1989).

When the anisotropy ratios of the intracellular and extracellular spaces differ, a cathode depolarizes a
"dog-bone" region and hyperpolarizes the tissue beside it, along the fibres. These are the virtual anodes.
An anode does the opposite, and the tissue is then excited away from the electrode. With equal ratios the
virtual electrodes vanish, so a monodomain cannot reproduce them.

| Case | Electrode | sigma_if, sigma_is | sigma_ef, sigma_es | Ratios |
|---|---|---|---|---|
| `cathode` | -0.3e6 uA/cm^3 | 0.1863, 0.0179 S/m | 0.1863, 0.0894 S/m | 10.4 and 2.1 |
| `anode` | +2.0e6 uA/cm^3 | same | same | 10.4 and 2.1 |
| `cathode_equal` | -0.3e6 uA/cm^3 | 0.1863, 0.0298 S/m | 0.1863, 0.0298 S/m | 6.25 and 6.25 |

The electrode is a 0.4 x 0.4 mm square and the pulse lasts 5 ms. The two edges parallel to the fibres are the ground (ve = 0).

## How to run

With `bidomain` in the PATH, and `h5py`, `numpy` and `matplotlib` installed (`pip install h5py numpy matplotlib`):

```bash
./run.sh              # about 1 min per case with 4 threads
THREADS=8 ./run.sh    # another number of threads
```

The script writes the mesh, runs the three cases, prints the table below and saves `virtual_electrodes.png`.
Open the `*_output.xmf` files in ParaView to see `vm` and `ve` over time.

## Expected result

![Change of Vm at 1 ms and activation times](virtual_electrodes_expected.png)

Top: change of Vm at 1 ms, with contours at -1 mV (dashed) and +1 mV (solid). Bottom: activation time, in white
where the wave has not arrived by 20 ms.

| Quantity | `cathode` | `anode` | `cathode_equal` |
|---|---|---|---|
| Vm at the electrode, 1 ms (mV) | -53.2 | -243.5 | -27.3 |
| Lowest change of Vm along the fibre (mV) | -2.8 at 0.6 mm | -159.6 at 0 mm | 0.0 |
| Highest change of Vm along the fibre (mV) | 30.6 at 0 mm | 21.1 at 0.6 mm | 56.5 at 0 mm |
| First activation | 1.3 ms, at the electrode | 3.1 ms, at x = +-0.8 mm | 1.1 ms, at the electrode |
| Activation at x = 3 mm (ms) | 9.2 | 7.7 | 8.5 |
| Activation at y = 2 mm (ms) | 13.4 | 15.7 | 13.2 |

Checks: `cathode` must have a negative change of Vm on both sides of the electrode, `anode` must start at two
points on the x axis, and `cathode_equal` must have no hyperpolarized region.

## Limits

- The comparison with the literature is qualitative. The conductivities come from a 3D study with a cylindrical
  electrode and another cell model, so thresholds in mA do not carry over to this sheet.
- With dx = 0.1 mm the activation front is slightly too fast: at 8 ms the front along the fibres is 6% ahead of
  the one on a mesh with half the spacing. The pattern during the pulse does not have this problem.
- Much stronger pulses make the LR1 model diverge. This happened with a -2.0e6 uA/cm^3 cathode lasting 5 ms.

## References

- N. G. Sepulveda, B. J. Roth and J. P. Wikswo, "Current injection into a two-dimensional anisotropic bidomain",
  Biophysical Journal 55:987-999, 1989. https://pmc.ncbi.nlm.nih.gov/articles/PMC1330535
- Conductivities (the equal-ratio case here uses sigma_ef = 0.1863 S/m, the same as sigma_if):
  "Intracellular calcium and the mechanism of the dip in the anodal strength-interval curve in cardiac tissue". https://pmc.ncbi.nlm.nih.gov/articles/PMC4107310
- M. Neunlist and L. Tung, "Spatial distribution of cardiac transmembrane potentials around an extracellular
  electrode: dependence on fiber orientation",
  Biophysical Journal 68:2310-2322, 1995 (experiment). https://pmc.ncbi.nlm.nih.gov/articles/PMC1282141
