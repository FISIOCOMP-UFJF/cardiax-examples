#!/usr/bin/env python3
"""
Write a cell types file for a transmural wedge, from the mesh node coordinates.

Format: number of nodes, then one tag per node, in mesh node order.
Tags (CellType enum in src/odes/cellmodel.hpp): 0 = EPI, 1 = MCELL, 2 = ENDO

  python3 make_celltypes.py wedge_m.xml celltypes_m.txt      --fractions 0 100 0
  python3 make_celltypes.py wedge_m.xml celltypes_hetero.txt --fractions 20 60 20

The three fractions are endo, M and epi, from the smallest to the largest
coordinate along --axis.
"""
import argparse
import xml.etree.ElementTree as ET

EPI, MCELL, ENDO = 0, 1, 2

p = argparse.ArgumentParser(description=__doc__,
                            formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("mesh")
p.add_argument("output")
p.add_argument("--fractions", type=float, nargs=3, default=[20, 60, 20],
               metavar=("ENDO", "M", "EPI"))
p.add_argument("--axis", choices="xyz", default="x")
a = p.parse_args()

if min(a.fractions) < 0 or abs(sum(a.fractions) - 100) > 1e-6:
    p.error("the fractions must be >= 0 and add up to 100")

nodes = ET.parse(a.mesh).getroot().find("nodes").findall("node")
x = [float(n.get(a.axis)) for n in nodes]
lo, width = min(x), max(x) - min(x)
f_endo, f_m = a.fractions[0] / 100, a.fractions[1] / 100


def tag(xi):
    s = (xi - lo) / width
    if f_endo > 0 and s <= f_endo + 1e-9:
        return ENDO
    if a.fractions[2] == 0 or s < f_endo + f_m - 1e-9:
        return MCELL
    return EPI


tags = [tag(xi) for xi in x]
with open(a.output, "w") as f:
    f.write(f"{len(tags)}\n")
    f.write("\n".join(map(str, tags)) + "\n")
print(f"{a.output}: {tags.count(ENDO)} endo, {tags.count(MCELL)} M, {tags.count(EPI)} epi")
