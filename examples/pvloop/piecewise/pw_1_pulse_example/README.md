# Phase-based PV loop (`cardiac_cycle -pw 1`) vs fenicsx-pulse

Quasi-static biventricular cardiac cycle, 2 beats of 800 ms, with the
five-phase `-pw` controller (PRELOAD, IVC, EJECTION with a 3-element
Windkessel, IVR, FILLING) and prescribed Ta(t) (`ta_bestel_pulse.dat`, Bestel curve).
The reference is the same problem run in fenicsx-pulse, with the same mesh, the
same fibers (DG0, one per element) and the same reference configuration.

## Run

```bash
./rodar.sh
python3 compara.py
```

## Contents

| file | what it is |
|---|---|
| `malha_descarregada_dg0.xml` | unloaded mesh (pulse's u_pre), pulse DG0 fibers, HO with kappa 5e5, 1e5 Pa/m spring on the epicardium, u_x = 0 at the base |
| `ta_bestel_pulse.dat` | Ta(t) over one period [ms, Pa] (`scripts/gera_ta_curve.py`) |
| `rodar.sh` | the run, with all `-pw` parameters explicit |
| `compara.py` | cardiax vs pulse: PV loops, P(t), V(t) and metrics |
| `referencia/traces_pulse_dg0.npz`, `pulse_dg0.log` | pulse result |
| `referencia/resultado_esperado_piecewise.dat`, `comparacao_esperada.png` | expected cardiax result |
| `pulse/complete_cycle_p1_static_dg0.py` | pulse script that generates the reference |
| `scripts/` | generation of the mesh and Ta from the pulse results |

## Expected result (beat 2; mL, mmHg)

|         | LV EDV | LV ESV | LV Pmax | RV EDV | RV ESV | RV Pmax |
|---------|--------|--------|---------|--------|--------|---------|
| pulse   | 107.63 | 66.52  | 81.5    | 95.56  | 67.17  | 23.0    |
| cardiax | 107.76 | 66.47  | 81.6    | 96.18  | 67.34  | 23.1    |

Phase timings agree within 1 ms. A small passive difference remains in the RV
EDV (~0.6 mL): pulse's epicardial spring acts along the current normal, while
cardiax's acts along the reference normal.

## Regenerating the reference and the mesh (`fenicsx-env` environment)

1. `cd pulse && python complete_cycle_p1_static_dg0.py` (~18 min): uses the geometry from
   `~/Documentos/pulse_examples/results_biv_complete_cycle/geometry`, recomputes the fibers
   in DG0 and the prestress, and writes to `pulse/results_dg0/`.
2. With `R=~/Documentos/pulse_examples/results_biv_complete_cycle`:
   `python scripts/unload_mesh.py --results pulse/results_dg0 --geometry-ref $R/geometry --xml-in $R/malha.xml -o malha_descarregada.xml`
   (`--geometry-ref` matches nodes by coordinate; the rewritten geometry has a different numbering).
3. `python scripts/fibras_pulse.py --results pulse/results_dg0 -i malha_descarregada.xml -o malha_descarregada_dg0.xml`
4. `cp pulse/results_dg0/traces_p1_static_dg0.npz referencia/traces_pulse_dg0.npz`
