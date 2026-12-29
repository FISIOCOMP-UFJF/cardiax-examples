#!/usr/bin/env python3
"""Rectangular sheet of quadrilaterals centred at the origin, fibres along x (um)."""
import argparse

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("--lx", type=float, default=20000.0, help="length along the fibres")
p.add_argument("--ly", type=float, default=10000.0, help="length across the fibres")
p.add_argument("--dx", type=float, default=100.0)
p.add_argument("--dy", type=float, default=50.0)
p.add_argument("-o", "--output", required=True)
a = p.parse_args()

nx, ny = round(a.lx / a.dx), round(a.ly / a.dy)
node = lambda i, j: i + j * (nx + 1)

with open(a.output, "w") as f:
    f.write('<?xml version="1.0"?>\n<mesh celltype="quadrilateral" dim="2">\n')
    f.write(f'  <nodes size="{(nx + 1) * (ny + 1)}">\n')
    for j in range(ny + 1):
        for i in range(nx + 1):
            x, y = -a.lx / 2 + i * a.lx / nx, -a.ly / 2 + j * a.ly / ny
            f.write(f'    <node id="{node(i, j)}" x="{x:.6g}" y="{y:.6g}" z="0"/>\n')
    f.write(f'  </nodes>\n  <elements size="{nx * ny}">\n')
    for j in range(ny):
        for i in range(nx):
            v = node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1)
            f.write(f'    <element id="{i + j * nx}" ' + " ".join(f'v{k}="{n}"' for k, n in enumerate(v)) + '/>\n')
    f.write('  </elements>\n  <element_data type="fiber_transversely_isotropic">\n')
    for e in range(nx * ny):
        f.write(f'    <element id="{e}"><fiber>1,0,0</fiber></element>\n')
    f.write('  </element_data>\n</mesh>\n')

print(f"{a.output}: {(nx + 1) * (ny + 1)} nodes, {nx * ny} quadrilaterals")
