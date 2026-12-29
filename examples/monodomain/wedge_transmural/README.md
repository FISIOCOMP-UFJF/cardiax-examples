# Transmural wedge: electrotonic effect on the APD

A 10 mm wall (x = 0 is the endocardium) with the TT2 cell model, stimulated at the endocardium.
The `celltypes` tags are 0 = epi, 1 = M and 2 = endo.

| Case | Cell types | APD at −70 mV (ms) |
|---|---|---|
| `wedge_m` | 100% M | 378 to 382 |
| `wedge_hetero` | endo/M/epi = 20/60/20 | 295 to 369 |
| `wedge_uncoupled` | same as above, no coupling | 282 (endo), 378 (M), 287 (epi) |

Coupling smooths the APD transition between the regions.

![APD as a function of x](apd_wedge_expected.png)

## How to run

With `monodomain` in the PATH, and `h5py` and `matplotlib` installed:

```bash
./run.sh
```

The plot is saved to `apd_wedge.png`.
