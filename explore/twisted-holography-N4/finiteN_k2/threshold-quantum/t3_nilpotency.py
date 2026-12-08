"""Nilpotency of Q = Q_0 + sum nu_n Q_n on SU(2) invariant cochains (exact over Q), with nu_1 = 1:
  order 1: {Q_0,Q_1} = 0 (inputs with derivatives);
  order 2: Q_1^2 + nu_2 {Q_0,Q_2} = 0  (nu_2 fitted on the first nonzero case, then checked on all);
  order 3: nu_3 {Q_0,Q_3} + nu_2 {Q_1,Q_2} = 0.
"""
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import su2lib as S  # noqa: E402
import qn  # noqa: E402

t0 = time.time()
out = {}


def lin(bx, *terms):
    r = {}
    for c, p in terms:
        bx.add(r, p, c)
    return r


def fit(target, other):
    """scalar nu with target + nu*other = 0, or None if other = 0."""
    if not other:
        return None
    k = next(iter(other))
    return -Fraction(target.get(k, 0)) / Fraction(other[k])


def cochains(sector, ells):
    small = S.Box(sector)
    for ell in ells:
        b, _ = S.invariant_basis(small, ell)
        for ws, _v in b:
            yield ell, ws


SKIP = set(sys.argv[1:])
# order 1
res1 = {}
for sector, ells in [] if "1" in SKIP else [((2, 2, 2, 1, 1), range(2, 8)), ((3, 2, 2, 1, 0), range(2, 8)),
                     ((1, 1, 1, 2, 2), range(2, 7)), ((3, 3, 2, 1, 1), range(3, 6)),
                     ((2, 2, 2, 2, 0), range(2, 6))]:
    box = sector[:3] + (sector[3] + 1, sector[4] + 1)
    bx = S.Box(box)
    n_test = n_nz = 0
    for ell, ws in cochains(sector, ells):
        v = bx.product(ws)
        q1 = qn.Qn(bx, v, 1)
        r = lin(bx, (1, S.Q0_poly(bx, q1)), (1, qn.Qn(bx, S.Q0_poly(bx, v), 1)))
        assert not r, ("order1", sector, ell, ws)
        n_test += 1
        n_nz += bool(q1)
    res1[str(sector)] = {"tested": n_test, "Q1_nonzero": n_nz}
    print("order1", sector, res1[str(sector)], round(time.time() - t0, 1), flush=True)
out["order1"] = res1

# order 2
nu2 = None
res2 = {}
for sector, ells in [((3, 3, 3, 0, 0), range(3, 9)), ((2, 2, 2, 1, 0), range(2, 7)),
                     ((3, 3, 2, 0, 1), range(3, 7)), ((3, 3, 3, 1, 1), range(3, 6))]:
    box = sector[:3] + (sector[3] + 2, sector[4] + 2)
    bx = S.Box(box)
    n_test = n_nz = 0
    for ell, ws in cochains(sector, ells):
        v = bx.product(ws)
        a = qn.Qn(bx, qn.Qn(bx, v, 1), 1)
        b = lin(bx, (1, S.Q0_poly(bx, qn.Qn(bx, v, 2))), (1, qn.Qn(bx, S.Q0_poly(bx, v), 2)))
        if nu2 is None:
            nu2 = fit(a, b)
            if nu2 is not None:
                print("nu2 =", nu2, flush=True)
        if nu2 is not None:
            assert not lin(bx, (1, a), (nu2, b)), ("order2", sector, ell, ws)
        else:
            assert not a and not b
        n_test += 1
        n_nz += bool(a)
    res2[str(sector)] = {"tested": n_test, "Q1sq_nonzero": n_nz}
    print("order2", sector, res2[str(sector)], round(time.time() - t0, 1), flush=True)
out["nu2"] = str(nu2)
out["order2"] = res2

# order 3
nu3 = None
res3 = {}
for sector, ells in [((3, 3, 3, 0, 0), range(3, 8)), ((4, 3, 3, 0, 0), range(4, 8)),
                     ((3, 3, 3, 1, 0), range(3, 6))]:
    box = sector[:3] + (sector[3] + 3, sector[4] + 3)
    bx = S.Box(box)
    n_test = n_nz = 0
    for ell, ws in cochains(sector, ells):
        v = bx.product(ws)
        b = lin(bx, (1, S.Q0_poly(bx, qn.Qn(bx, v, 3))), (1, qn.Qn(bx, S.Q0_poly(bx, v), 3)))
        a = lin(bx, (nu2, qn.Qn(bx, qn.Qn(bx, v, 1), 2)), (nu2, qn.Qn(bx, qn.Qn(bx, v, 2), 1)))
        if nu3 is None:
            nu3 = fit(a, b)
            if nu3 is not None:
                print("nu3 =", nu3, flush=True)
        if nu3 is not None:
            assert not lin(bx, (1, a), (nu3, b)), ("order3", sector, ell, ws)
        else:
            assert not a and not b
        n_test += 1
        n_nz += bool(b)
    res3[str(sector)] = {"tested": n_test, "Q0Q3_nonzero": n_nz}
    print("order3", sector, res3[str(sector)], round(time.time() - t0, 1), flush=True)
out["nu3"] = str(nu3)
out["order3"] = res3
out["seconds"] = round(time.time() - t0, 1)
Path(__file__).with_suffix(".json").write_text(json.dumps(out, indent=1))
