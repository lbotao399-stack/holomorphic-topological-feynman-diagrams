"""Check the 52-row minor independently in the raw-jet basis."""
from pathlib import Path
import runpy
import json
from flint import fmpq_mat

L = runpy.run_path(str(Path(__file__).with_name('2026-12-13-d4lift.py')))
sectors = L['basis']()


def old(m):
    order = {0: 0, 5: 1, 1: 2, 2: 3, 3: 4, 4: 5}
    tag = tuple(sorted((order[k], j) for k, j in m))
    return tag, (-1) ** (sum(k == 5 for k, d in m) * sum(k in (3, 4) for k, d in m))


src = sorted(sectors[2, 2], key=old)
tgt = sorted(sectors[3, 2], key=old)


def matrix(z):
    a = fmpq_mat(len(tgt), len(src))
    for j, m in enumerate(src):
        for v, w in L['classical'](m, (1, z)).items():
            a[tgt.index(v), j] = w * old(v)[1] * old(m)[1]
    return a


def piv(A):
    rows, rank = A.rref()
    return [next(j for j in range(A.ncols()) if rows[i, j]) for i in range(rank)]


M = matrix(2)
cols = piv(M)
rows = piv(fmpq_mat(len(cols), M.nrows(), [M[i, j] for j in cols for i in range(M.nrows())]))
assert len(cols) == len(rows) == 52
for z in range(-26, 27):
    M = matrix(z)
    minor = fmpq_mat(52, 52, [M[i, j] for i in rows for j in cols])
    assert minor.det() == -1492992 * z**30 * (z - 1) * (z + 1)**2
print(json.dumps(dict(rows=rows, columns=cols, nodes=53, degree_bound=52)))
