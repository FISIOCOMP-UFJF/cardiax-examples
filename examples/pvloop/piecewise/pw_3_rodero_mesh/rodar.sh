#!/bin/bash
set -e
cd "$(dirname "$0")"
NUM_THREADS="${NUM_THREADS:-6}"

cardiac_cycle -f ./rodero_mesh_valve_plugs.xml -num_threads "$NUM_THREADS" \
  -c ToRORdLand -warmup 1 -warmup_lat 1 -warmup_cache ./warmup.dat \
  -lam 1 -lamrate 1 -lamratemax 0 -lammin 0.5 -lammax 2 -tascale 9 -tm_endo 0.356 -tm_epi 0.355 \
  -pw 1 -beats 2 -ecg ./leads.txt \
  -pwpds 1500 -pwedplv 1500 -pwpla 1000 -pwpds_rv 800 -pwedprv 800 -pwpra 400 -pwfillrate 0.2546 -pwfillrate_rv 0.1308 \
  > saida.log 2>&1 

