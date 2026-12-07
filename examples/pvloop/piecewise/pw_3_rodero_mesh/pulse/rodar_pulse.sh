#!/bin/bash
# Ciclo da malha Rodero (../ , caso definitivo) no fenicsx-pulse. Saida em resultados/.
# PULSE_MAX_STEPS=120 ./rodar_pulse.sh  -> so a pre-carga (ate t = 120 ms)
set -e
cd "$(dirname "$0")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
# BLAS em 1 thread: o MUMPS em OpenMP chamando o BLIS multithread trava em barreiras
export BLIS_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
~/miniconda3/envs/fenicsx-env/bin/python ciclo_pulse_rodero.py > "${LOG:-pulse.log}" 2>&1
echo "Simulacao concluida."
