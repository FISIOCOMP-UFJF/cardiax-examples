#!/bin/bash
# Ciclo cardiaco (PV loop por fases) na malha biventricular Rodero com valve plugs.
# Malha: LAT por no deslocado em +120 ms (ativacao no fim do preload) e T_ref = 4200.
# Resultado de referencia (1 batimento, 800 ms):
#   VE: EDV 131.5 mL, ESV 77.1 mL, FE 41.4 %, Pmax 15.4 kPa
#   VD: EDV 104.7 mL, ESV 70.2 mL, FE 33.0 %, Pmax  4.1 kPa

set -e
NUM_THREADS="${NUM_THREADS:-6}"
cardiac_cycle -f ./rodero_mesh_valve_plugs_lat120_T4200.xml -num_threads "$NUM_THREADS" \
  -pw 1 \
  -pwfillrate 0.28 -pwfillrate_rv 0.15 \
  > saida_rodero_lat120_T4200_fill 2>&1
echo "Simulacao concluida."
tail -22 saida_rodero_lat120_T4200_fill | head -3
