#!/bin/bash
# Usage: ./run.sh   (bidomain must be in PATH; python3 needs h5py, numpy and matplotlib)
set -e
cd "$(dirname "$0")"
PY=${PYTHON:-python3}
command -v bidomain > /dev/null || { echo "bidomain is not in PATH"; exit 1; }
$PY -c "import h5py, numpy, matplotlib" || { echo "missing: pip install h5py numpy matplotlib"; exit 1; }

# 20 x 10 mm sheet centred at the origin, 0.1 x 0.05 mm elements, fibres along x.
# One copy of the mesh per case, because the output name comes from the mesh name.
$PY make_mesh.py -o cathode.xml
cp cathode.xml anode.xml
cp cathode.xml cathode_equal.xml

for c in cathode anode cathode_equal; do
  echo "running $c"
  bidomain -f $c.toml -num_threads "${THREADS:-4}" -linsolver petsc > $c.log
done

$PY plot_virtual_electrodes.py
