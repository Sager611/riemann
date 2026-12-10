"""Vertex lists of the weight-box polytopes P (see pbox.py), written as JSON for remote runs (agent p7cert).
Usage: pbox_verts.py R0 R1 OUT.json  (boxes V, VF, F, FR, R as in STATUS)"""
import sys, json, numpy as np, cdd
R0, R1, OUT = float(sys.argv[1]), float(sys.argv[2]), sys.argv[3]
PR = [(0,1),(0,2),(0,3),(0,4),(1,2),(1,3),(1,4),(2,3),(2,4),(3,4)]; K = {pr: k for k, pr in enumerate(PR)}
def kk(i, j): return K[(min(i, j), max(i, j))]
lmax = 1 - 2 * R0; cs = 13 / 256; D5 = (2 - 5 * R0) / (3 * R0 - 1)
BOX = {'V': (0.0915, 0.12, 0.17, lmax), 'VF': (0.0915, 0.12, 0.0915, 0.17), 'F': (0.12, 0.17, 0.12, 0.17), 'FR': (0.12, 0.17, 0.17, lmax), 'R': (0.17, lmax, 0.17, lmax)}
out = {}
for name, (A0, B0, A1, B1) in BOX.items():
    lo = np.array([A0, A1, A1, A1, A1]); hi = np.array([B0, B1, lmax, lmax, lmax]); rows = []
    def ge(coef, rhs): rows.append([-rhs] + list(coef))
    for k in range(10):
        e = np.zeros(10); e[k] = 1; ge(e, 0); i, j = PR[k]; ge(-e, -(1 - (cs / min(hi[i], hi[j])) ** 2))
    ge(-np.ones(10), -D5)
    for i in range(5):
        cl = np.zeros(10); ch = np.zeros(10)
        for j in range(5):
            if j != i: cl[kk(i, j)] = lo[j]; ch[kk(i, j)] = hi[j]
        ge(-cl, -(1 - 2 * R0 - lo[i])); ge(ch, 1 - 2 * R1 - hi[i])
    poly = cdd.polyhedron_from_matrix(cdd.matrix_from_array(rows, rep_type=cdd.RepType.INEQUALITY))
    V = [list(map(float, g[1:])) for g in cdd.copy_generators(poly).array if g[0] == 1]
    out[name] = V; print(name, len(V))
json.dump({'r0': R0, 'r1': R1, 'boxes': out}, open(OUT, 'w'))
