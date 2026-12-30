#!/usr/bin/env python3
"""Quarter of a disc made of quadrilaterals, electrode at the origin, fibres along x (um).

A square core with uniform spacing h sits at the origin. Around it, 2n rays go from the edge of
the square to the arc, with radial spacing that grows geometrically from h."""
import argparse
import numpy as np

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("--radius", type=float, default=20000.0, help="radius of the arc, where ve = 0")
p.add_argument("--core", type=float, default=1500.0, help="side of the square core")
p.add_argument("--h", type=float, default=25.0, help="spacing in the core")
p.add_argument("--growth", type=float, default=1.04, help="ratio between consecutive radial spacings")
p.add_argument("-o", "--output", required=True)
a = p.parse_args()

n = round(a.core / a.h)
h = a.core / n
pts = [(i * h, j * h) for j in range(n + 1) for i in range(n + 1)]
core = lambda i, j: i + j * (n + 1)
quads = [(core(i, j), core(i + 1, j), core(i + 1, j + 1), core(i, j + 1)) for j in range(n) for i in range(n)]

# edge of the core from the x axis to the y axis, and the matching points of the arc
edge = [core(n, j) for j in range(n + 1)] + [core(i, n) for i in range(n - 1, -1, -1)]
ang = np.linspace(0, np.pi / 2, 2 * n + 1)
P0 = np.array([pts[k] for k in edge])
P1 = a.radius * np.c_[np.cos(ang), np.sin(ang)]
P1[0, 1] = P1[-1, 0] = 0.0

s = [0.0]
step = h / (a.radius - a.core)
while s[-1] < 1.0:
    s.append(s[-1] + step)
    step *= a.growth
s = np.array(s) / s[-1]

prev = edge
for t in s[1:]:
    ring = list(range(len(pts), len(pts) + len(edge)))
    pts += [tuple(q) for q in (1 - t) * P0 + t * P1]
    quads += [(prev[k], ring[k], ring[k + 1], prev[k + 1]) for k in range(2 * n)]
    prev = ring

with open(a.output, "w") as f:
    f.write('<?xml version="1.0"?>\n<mesh celltype="quadrilateral" dim="2">\n')
    f.write(f'  <nodes size="{len(pts)}">\n')
    for k, (x, y) in enumerate(pts):
        f.write(f'    <node id="{k}" x="{x:.8g}" y="{y:.8g}" z="0"/>\n')
    f.write(f'  </nodes>\n  <elements size="{len(quads)}">\n')
    for e, v in enumerate(quads):
        f.write(f'    <element id="{e}" ' + " ".join(f'v{k}="{m}"' for k, m in enumerate(v)) + '/>\n')
    f.write('  </elements>\n  <element_data type="fiber_transversely_isotropic">\n')
    for e in range(len(quads)):
        f.write(f'    <element id="{e}"><fiber>1,0,0</fiber></element>\n')
    f.write('  </element_data>\n</mesh>\n')

# I0 = 4 mA/mm = 4 uA/um, a quarter of it in this quadrant; the node at the origin owns h^2/4
print(f"{a.output}: {len(pts)} nodes, {len(quads)} quadrilaterals, "
      f"value for 4 mA/mm = {-1e12 / (h * h / 4):.4g} uA/cm^3")
