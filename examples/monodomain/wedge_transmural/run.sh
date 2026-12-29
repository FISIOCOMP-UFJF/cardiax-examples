#!/bin/bash
# Usage: ./run.sh   (monodomain must be in PATH)
set -e
cd "$(dirname "$0")"
PY=${PYTHON:-python3}

SOLVER=$(command -v monodomain) || { echo "monodomain is not in PATH"; exit 1; }
# The solver is in <cardiax>/build/app, the mesh script in <cardiax>/scripts/mesh
MESH="$(dirname "$(readlink -f "$SOLVER")")/../../scripts/mesh/cuboid_mesh.py"
[ -f "$MESH" ] || { echo "not found: $MESH"; exit 1; }

# 10 mm wall along x (x = 0 is the endocardium), 0.1 mm elements, fibres along y.
# One copy of the mesh per case, because the output name comes from the mesh name.
$PY "$MESH" --lx 10000 --ly 200 --lz 200 \
    --nx 100 --ny 2 --nz 2 --fiber 0,1,0 -o wedge_m.xml
cp wedge_m.xml wedge_hetero.xml
cp wedge_m.xml wedge_uncoupled.xml

$PY make_celltypes.py wedge_m.xml celltypes_m.txt      --fractions 0 100 0
$PY make_celltypes.py wedge_m.xml celltypes_hetero.txt --fractions 20 60 20

for c in wedge_m wedge_hetero wedge_uncoupled; do
  monodomain -f $c.toml -num_threads "${THREADS:-2}" -linsolver petsc > $c.log
done

$PY plot_apd.py --dt 0.5