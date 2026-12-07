#!/bin/bash
#malha descarregada, kappa 5e5, p_ED 1500/800, p_fill 1000/400, vazoes de enchimento 0.3745/0.1934
set -e
NUM_THREADS="${NUM_THREADS:-6}"
cardiac_cycle -f ./rodero_mesh_valve_plugs.xml -num_threads "$NUM_THREADS" \
  -pw 1 \
  -pwpds 750 -pwedplv 1500 -pwpla 1000 -pwpds_rv 400 -pwedprv 800 -pwpra 400 -pwfillrate 0.3745 -pwfillrate_rv 0.1934 \
  > saida.log 2>&1
echo "Simulacao concluida."
