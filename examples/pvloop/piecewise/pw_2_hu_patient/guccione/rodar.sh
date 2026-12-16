#!/bin/bash
set -e
cd "$(dirname "$0")"
NUM_THREADS="${NUM_THREADS:-6}"
FILL_LV="${FILL_LV:-0.221}"
FILL_RV="${FILL_RV:-0.116}"

cardiac_cycle -f ./p2_guccione_calibrated.xml -num_threads "$NUM_THREADS" \
  -c ToRORdLand -warmup 1 -warmup_lat 1 -warmup_cache ./warmup.dat \
  -lam 1 -lamrate 1 -lamratemax 0 -lammin 0.5 -lammax 2 -tascale 6.7 \
  -pw 1 -beats 2 -ecg ./leads.txt \
  -pwpds 1300 -pwedplv 1300 -pwpla 1100 -pwrart 146655 -pwpds_rv 400 -pwedprv 400 \
  -pwfillrate "$FILL_LV" -pwfillrate_rv "$FILL_RV" \
  > saida.log 2>&1 || STATUS=$?

echo "Simulacao concluida (status $STATUS)."
exit $STATUS
