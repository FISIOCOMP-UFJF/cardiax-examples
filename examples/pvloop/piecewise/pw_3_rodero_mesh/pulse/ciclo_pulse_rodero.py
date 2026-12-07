# Ciclo cardiaco por fases da malha Rodero (pasta ../definitiva, "Rodada 3") no fenicsx-pulse,
# reproduzindo o problema que o cardiac_cycle -pw 1 resolve:
#
#   malha     : a mesma malha descarregada do XML do cardiax (sem prestress no pulse), P1, quase-estatico
#   fibras    : as do XML, uma por elemento (DG0)
#   material  : Holzapfel-Ogden, miocardio (regioes 0, 1) a=2280, a_f=1685 Pa; plugs (regiao 2) a=6840,
#               a_f=5055 Pa; b=9.726, b_f=15.779; kappa = KAPPA em toda a malha (o cardiax cria UM
#               modulo volumetrico so, o do material 0: "Bulk modulus: 500000" no saida.log)
#   mola      : 5e6 Pa/m no epicardio (marcador 40), na normal de REFERENCIA (como o "normal" do cardiax)
#   pressao   : cavidade VE = marcador 30, VD = marcador 20 (CavityControl)
#   Ta        : a mesma do cardiax: Kerckhoffs por no, 276137 Pa * tanh^2(tau/0.075) tanh^2((0.483-tau)/0.075),
#               tau = t - LAT(no); por elemento = media dos 4 nos x ta_scale (0 nos plugs)
#   ciclo     : parametros da Rodada 3 (definitiva/rodar.sh) e defaults do -pw do cardiax
#
# Rodar no fenicsx-env, de dentro desta pasta:   ./rodar_pulse.sh
# Variaveis: PULSE_MAX_STEPS (0 = ciclo inteiro), KAPPA (Pa, default 5e5), OUTDIR.
import logging
import os
import re
import time
from pathlib import Path

import basix.ufl
import dolfinx
import numpy as np
from mpi4py import MPI

import pulse
from pulse import cycle
from pulse.circulation import mL, mmHg

comm = MPI.COMM_WORLD
assert comm.size == 1, "rodar em serial (os mapas de celulas/nos assumem um processo)"
logging.basicConfig(level=logging.INFO, format="%(asctime)s %(name)s %(message)s", datefmt="%H:%M:%S")
logger = logging.getLogger("rodero")
for name in ("scifem", "matplotlib", "pulse.problem"):
    logging.getLogger(name).setLevel(logging.WARNING)

HERE = Path(__file__).resolve().parent
XML = HERE.parent / "rodero_mesh_valve_plugs.xml"
OUTDIR = Path(os.getenv("OUTDIR", HERE / "resultados"))
OUTDIR.mkdir(parents=True, exist_ok=True)

PERIOD, DT = 0.8, 1e-3
MAX_STEPS = int(os.getenv("PULSE_MAX_STEPS", "0")) or int(round(PERIOD / DT))
KAPPA = float(os.getenv("KAPPA", "5e5"))

# ---------------------------------------------------------------- leitura do XML do cardiax
logger.info(f"Lendo {XML}")
txt = XML.read_text()
nodes = np.array(re.findall(r'<node id="\d+" x="([^"]*)" y="([^"]*)" z="([^"]*)"', txt), dtype=float)
mesh_blk = txt[txt.index("<elements size"):txt.index("</elements>")]
cells_in = re.findall(r'<element id="\d+" marker="(\d+)"(?: aha="\d+")? v0="(\d+)" v1="(\d+)" v2="(\d+)" v3="(\d+)"', mesh_blk)
cells_in = np.array(cells_in, dtype=np.int64)
region_in, tets_in = cells_in[:, 0], cells_in[:, 1:]
ed = txt[txt.index("<element_data"):txt.index("</element_data>")]
fib_in = np.array([[float(c) for c in s.split(",")] for s in re.findall(r"<fiber>([^<]*)</fiber>", ed)])
sheet_in = np.array([[float(c) for c in s.split(",")] for s in re.findall(r"<sheet>([^<]*)</sheet>", ed)])
bnd = txt[txt.index('<boundary celltype="triangle"'):]
bnd = bnd[:bnd.index("</boundary>")]
tris_in = np.array(re.findall(r'<element id="\d+" marker="(\d+)" v0="(\d+)" v1="(\d+)" v2="(\d+)"', bnd), dtype=np.int64)
# LAT: o primeiro bloco <eikonal> (os outros dois estao comentados no XML)
eik = txt[txt.index("<eikonal size"):]
eik = eik[:eik.index("</eikonal>")]
lat_in = np.array(re.findall(r'lat="([^"]*)"', eik), dtype=float) / 1000.0   # s
assert len(lat_in) == len(nodes) and len(fib_in) == len(tets_in) == len(sheet_in)
logger.info(f"{len(nodes)} nos, {len(tets_in)} tetraedros, {len(tris_in)} triangulos de contorno, "
            f"LAT {lat_in.min()*1e3:.1f}-{lat_in.max()*1e3:.1f} ms")

# a, a_f e ta_scale por regiao (regions do XML: marker 0,1 -> material 0; 2 -> material 1)
A_REG = {0: 2280.0, 1: 2280.0, 2: 6840.0}
AF_REG = {0: 1685.0, 1: 1685.0, 2: 5055.0}
TS_REG = {0: 1.0, 1: 1.0, 2: 0.0}

# ---------------------------------------------------------------- malha dolfinx
coord_el = basix.ufl.element("Lagrange", "tetrahedron", 1, shape=(3,))
mesh = dolfinx.mesh.create_mesh(comm, tets_in, coord_el, nodes)
tdim = mesh.topology.dim
cell_orig = np.asarray(mesh.topology.original_cell_index)          # celula local -> indice no XML
geom_orig = np.asarray(mesh.geometry.input_global_indices)        # no de geometria -> no do XML
num_cells = mesh.topology.index_map(tdim).size_local
# vertice da topologia -> no do XML (P1: mesma ordem local em cada celula)
mesh.topology.create_connectivity(tdim, 0)
c2v = mesh.topology.connectivity(tdim, 0)
vert_orig = np.empty(mesh.topology.index_map(0).size_local + mesh.topology.index_map(0).num_ghosts, dtype=np.int64)
gdm = mesh.geometry.dofmap
for c in range(num_cells):
    vert_orig[c2v.links(c)] = geom_orig[gdm[c]]

# facetas marcadas: casa os triangulos do XML pelas 3 vertices
mesh.topology.create_connectivity(tdim - 1, 0)
mesh.topology.create_connectivity(tdim - 1, tdim)
f2v = mesh.topology.connectivity(tdim - 1, 0)
bfacets = dolfinx.mesh.exterior_facet_indices(mesh.topology)
key2facet = {tuple(sorted(vert_orig[f2v.links(f)])): f for f in bfacets}
fidx, fval = [], []
for m, a, b, c in tris_in:
    f = key2facet.get(tuple(sorted((a, b, c))))
    if f is None:
        raise RuntimeError(f"triangulo ({a},{b},{c}) marcador {m} nao e faceta de contorno")
    fidx.append(f); fval.append(m)
fidx, fval = np.array(fidx, dtype=np.int32), np.array(fval, dtype=np.int32)
order = np.argsort(fidx)
facet_tags = dolfinx.mesh.meshtags(mesh, tdim - 1, fidx[order], fval[order])
markers = {"BASE": (10, 2), "RV": (20, 2), "LV": (30, 2), "EPI": (40, 2)}
for name, (mk, _) in markers.items():
    logger.info(f"marcador {name}={mk}: {np.sum(fval == mk)} facetas")

# ---------------------------------------------------------------- campos por celula (DG0)
V0v = dolfinx.fem.functionspace(mesh, ("DG", 0, (3,)))
V0 = dolfinx.fem.functionspace(mesh, ("DG", 0))
dof_v = V0v.dofmap.list[:num_cells, 0]
dof_s = V0.dofmap.list[:num_cells, 0]


def cell_vector(vals, name):
    fn = dolfinx.fem.Function(V0v, name=name)
    arr = fn.x.array.reshape(-1, 3)
    arr[dof_v] = vals[cell_orig[:num_cells]]
    fn.x.scatter_forward()
    return fn


def cell_scalar(vals, name):
    fn = dolfinx.fem.Function(V0, name=name)
    fn.x.array[dof_s] = vals[cell_orig[:num_cells]]
    fn.x.scatter_forward()
    return fn


f0 = cell_vector(fib_in, "f0")
s0 = cell_vector(sheet_in, "s0")
a_fn = cell_scalar(np.vectorize(A_REG.get)(region_in).astype(float), "a")
af_fn = cell_scalar(np.vectorize(AF_REG.get)(region_in).astype(float), "a_f")
ts_cell = np.vectorize(TS_REG.get)(region_in).astype(float)[cell_orig[:num_cells]]   # por celula local
Ta_fn = dolfinx.fem.Function(V0, name="Ta")

# Ta do cardiax (Kerckhoffs, sem dependencia do estiramento): amplitude T_ref * T0 tanh^2(a6 (lc-a7)) (ls0-lc) Ea
# com lc no regime (ls0 - 1/Ea = 1.85): 4200 * 180 * tanh(0.7)^2 * 1
TA_AMP = 4200.0 * 180.0 * np.tanh(2.0 * (1.85 - 1.5)) ** 2 * ((1.9 - 1.85) * 20.0)
TR = TD = 0.075
TMAX = 0.21 * (1.9 + 0.4)
tets_local_orig = tets_in[cell_orig[:num_cells]]          # nos do XML de cada celula local


def set_Ta(t):
    tau = t - lat_in
    h = np.where((tau < 0) | (tau > TMAX), 0.0, np.tanh(tau / TR) ** 2 * np.tanh((TMAX - tau) / TD) ** 2)
    Ta_fn.x.array[dof_s] = ts_cell * TA_AMP * h[tets_local_orig].mean(axis=1)
    Ta_fn.x.scatter_forward()
    return Ta_fn.x.array.max()


# ---------------------------------------------------------------- modelo
geometry = pulse.HeartGeometry(mesh=mesh, facet_tags=facet_tags, markers=markers,
                               metadata={"quadrature_degree": 2})
logger.info(f"V0 (malha descarregada): VE {geometry.volume('LV') / mL:.2f} mL, VD {geometry.volume('RV') / mL:.2f} mL"
            f"  (cardiax: VE 104, VD 92.6 mL)")
for nm in ("LV", "RV"):
    if geometry._opening(markers[nm][0]) is not None:
        logger.warning(f"cavidade {nm} nao e fechada: o pulse fecha com uma tampa plana")

material = pulse.HolzapfelOgden(
    f0=f0, s0=s0,
    a=pulse.Variable(a_fn, "Pa"), b=pulse.Variable(9.726, "dimensionless"),
    a_f=pulse.Variable(af_fn, "Pa"), b_f=pulse.Variable(15.779, "dimensionless"),
    a_s=pulse.Variable(0.0, "Pa"), b_s=pulse.Variable(0.0, "dimensionless"),
    a_fs=pulse.Variable(0.0, "Pa"), b_fs=pulse.Variable(0.0, "dimensionless"),
)
active = pulse.ActiveStress(f0, activation=pulse.Variable(Ta_fn, "Pa"))
model = pulse.CardiacModel(material=material, active=active,
                           compressibility=pulse.Compressible(kappa=pulse.Variable(KAPPA, "Pa")))
robin_epi = pulse.RobinBC(value=pulse.Variable(dolfinx.fem.Constant(mesh, 5e6), "Pa / m"),
                          marker=markers["EPI"][0], normal=pulse.boundary_conditions.RobinNormal.reference)
bcs = pulse.BoundaryConditions(robin=(robin_epi,))

problem = pulse.problem.StaticProblem(
    model=model, geometry=geometry, bcs=bcs,
    cavities=[pulse.problem.Cavity(marker=nm, control=pulse.problem.CavityControl(mesh)) for nm in ("LV", "RV")],
    parameters={"mesh_unit": "m", "u_space": "P_1"},
)

# ---------------------------------------------------------------- ciclo (Rodada 3 + defaults do -pw)
lv = cycle.CycleParams(
    t_zero=0.05, preload_pressure=750.0, t_end_diastole=0.12, p_end_diastole=1500.0, p_fill=1000.0,
    period=PERIOD,
    windkessel=cycle.Windkessel(p_init=9000.0, compliance=0.0112509 * mL, resistance=146655.0 * 1e-3 / mL,
                                characteristic_impedance=3999.67 * 1e-3 / mL),
    filling=cycle.PrescribedInflow(rate=0.3745 * mL / 1e-3),
)
rv = cycle.CycleParams(
    t_zero=0.05, preload_pressure=400.0, t_end_diastole=0.12, p_end_diastole=800.0, p_fill=400.0,
    period=PERIOD,
    windkessel=cycle.Windkessel(p_init=2500.0, compliance=0.0300025 * mL, resistance=66661.2 * 1e-3 / mL,
                                characteristic_impedance=1333.22 * 1e-3 / mL),
    filling=cycle.PrescribedInflow(rate=0.1934 * mL / 1e-3),
)
params = {"LV": lv, "RV": rv}
controller = cycle.CycleController(problem, params)
controller.initialize(t0=0.0)

# ---------------------------------------------------------------- passos
cols = ["t", "fase_VE", "P_VE", "V_VE", "Q_VE", "Pc_VE", "fase_VD", "P_VD", "V_VD", "Q_VD", "Pc_VD"]
rows = []
dat = OUTDIR / "pulse_piecewise.dat"       # mesmas colunas do *_piecewise.dat do cardiax (ms, Pa, mL, mL/ms)
vtx = dolfinx.io.VTXWriter(comm, OUTDIR / "deslocamento.bp", [problem.u, Ta_fn], engine="BP4")
logger.info(f"{MAX_STEPS} passos de {DT*1e3:.0f} ms, kappa = {KAPPA:g} Pa -> {OUTDIR}")
t0 = time.time()
for step in range(1, MAX_STEPS + 1):
    t = step * DT
    tamax = set_Ta(t)
    phase = {nm: int(controller.cycles[nm].phase) for nm in params}
    if not controller.step(t, DT):
        np.savetxt(dat, np.array(rows), header=" ".join(cols), fmt="%.10e")
        raise RuntimeError(f"passo t={t*1e3:.0f} ms nao convergiu (fases {phase}); parcial salvo em {dat}")
    r = controller.records
    rows.append([t * 1e3,
                 phase["LV"], r["LV"].P, r["LV"].V / mL, r["LV"].Q / mL * 1e-3, r["LV"].P_c,
                 phase["RV"], r["RV"].P, r["RV"].V / mL, r["RV"].Q / mL * 1e-3, r["RV"].P_c])
    if step % 10 == 0 or step == 1:
        logger.info(f"t={t*1e3:4.0f} ms  fases {phase['LV']}/{phase['RV']}  "
                    f"VE {r['LV'].V/mL:6.2f} mL {r['LV'].P/mmHg:7.2f} mmHg | VD {r['RV'].V/mL:6.2f} mL "
                    f"{r['RV'].P/mmHg:6.2f} mmHg | Ta max {tamax:.3g} Pa | {time.time()-t0:.0f} s")
        np.savetxt(dat, np.array(rows), header=" ".join(cols), fmt="%.10e")
    if step % 8 == 1:
        vtx.write(t)
vtx.close()
np.savetxt(dat, np.array(rows), header=" ".join(cols), fmt="%.10e")
logger.info(f"fim: {dat}  ({time.time()-t0:.0f} s)")
