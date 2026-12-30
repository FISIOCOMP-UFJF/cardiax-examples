#!/bin/bash
# Usage: ./run.sh   (bidomain must be in PATH; python3 needs h5py, numpy, scipy and matplotlib)
set -e
cd "$(dirname "$0")"
PY=${PYTHON:-python3}
command -v bidomain > /dev/null || { echo "bidomain is not in PATH"; exit 1; }
$PY -c "import h5py, numpy, scipy, matplotlib" || { echo "missing: pip install h5py numpy scipy matplotlib"; exit 1; }

$PY make_mesh.py -o quarter_disc.xml

for c in equal nominal reciprocal; do
  echo "running $c"
  bidomain -f $c.toml -num_threads "${THREADS:-4}" -linsolver petsc > $c.log
done

$PY compare_paper.py
