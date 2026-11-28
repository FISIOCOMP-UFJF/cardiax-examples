#!/bin/bash
# Caso calibrado da p2 EDV 250.0 mL, ESV 199.6 mL.
#
# Parâmetros:
#   C    = 2110 Pa   (material 0, já dentro de C2110.xml)
#   Cfib = 10550 Pa  (material 1 = 5 x C, já dentro de C2110.xml)
#   Tref = 0.84      (-tascale)
#   EDP  = 1300 Pa   (-pwedplv)
#   R arterial VE = 146655 Pa*ms/mL (-pwrart, igual ao default do -pw)
#   1 batimento, AMGx com configs/CG_DILU.json, 24 threads, 1 GPU.
#

cardiac_cycle -f p2_guccione_calibrated.xml -pw 1 -beats 1 -num_threads 24 \
    -linsolver amgx -amgx $CARDIAX/configs/CG_DILU.json \
    -tascale 0.84 -pwedplv 1300 -pwrart 146655 \
    > log.out 2>&1 < /dev/null
