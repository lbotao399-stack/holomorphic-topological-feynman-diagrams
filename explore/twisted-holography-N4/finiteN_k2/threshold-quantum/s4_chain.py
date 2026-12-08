"""Quantum completion of O_0:  O = O_0 + h O_1 + h^2 O_2 + h^3 O_3 + h^4 O_4,
    Q_0 O_m = -R_m,   R_m = sum_{j=1}^{m} nu_j Q_j O_{m-j},   nu = (1, -2, nu_3)  (t3_nilpotency.json),
in SU(2), mod p.  Sector m: (4-m,4-m,4-m; m,m), O_m at l = 7-m, R_m at l = 8-m; packing box (4,4,4,m,m).
d_m[O_0] = 0 iff R_m in im Q_0 (for some choice of the lower O_j); at m=1,3 this is automatic (H=0).
Q_4 O_0 = 0 by input spin (2J_L = 5 < 7), checked directly.

Usage:
  python3 s4_chain.py P images j msrc i0 i1   # cache Q_j(b_i), b_i basis of C^{(msrc)}_{7-msrc}, restricted to
                                              # the witness columns of C^{(msrc+j)}_{8-msrc-j}
  python3 s4_chain.py P solve m               # assemble R_m, solve Q_0 O_m = -R_m (needs cached images)
Cache: scratchpad pickles (CACHE dir below).  Coordinates: O_m as coefficient vector on the trace-product basis.
"""
import json
import os
import pickle
import sys
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, "/Users/libotao/Library/Python/3.13/lib/python/site-packages")
import flint  # noqa: E402
import su2lib as S  # noqa: E402
import qn  # noqa: E402

CACHE = Path(os.environ.get("CHAIN_CACHE", "/private/tmp/claude-501/s/967021505960/scratchpad/chain"))
CACHE.mkdir(parents=True, exist_ok=True)
NU = {1: Fraction(1), 2: Fraction(-2)}
nil = HERE / "t3_nilpotency.json"
if nil.exists():
    d = json.loads(nil.read_text())
    if d.get("nu3") not in (None, "None"):
        NU[3] = Fraction(d["nu3"])
    assert Fraction(d["nu2"]) == NU[2]


def sector(m):
    return (4 - m, 4 - m, 4 - m, m, m)


_boxes = {}


def box(m):
    if m not in _boxes:
        _boxes[m] = S.Box((4, 4, 4, m, m))
    return _boxes[m]


def basis(m, ell, p):
    f = CACHE / f"basis_m{m}_l{ell}_p{p}.pkl"
    if f.exists():
        return pickle.loads(f.read_bytes())
    b, span = S.invariant_basis(box(m), ell, p, sector(m))
    words = [ws for ws, _ in b]
    wit = S.witness_columns(span)
    f.write_bytes(pickle.dumps((words, wit)))
    return words, wit


def modp(poly, p):
    out = {}
    for k, v in poly.items():
        if isinstance(v, Fraction):
            v = v.numerator * pow(v.denominator, -1, p)
        v %= p
        if v:
            out[k] = v
    return out


def restrict(poly, wit_index):
    return {wit_index[k]: v for k, v in poly.items() if k in wit_index}


def O0_poly(bx):
    sys.path.insert(0, str(S.ROOT / "explore/twisted-holography-N4/finiteN_k2/threshold"))
    import boundary as B
    v = {}
    for c, words in B.threshold_words():
        bx.add(v, bx.product(words), c)
    return v


def images(p, j, msrc, i0, i1):
    mt = msrc + j
    words, _ = basis(msrc, 7 - msrc, p)
    _, wit = basis(mt, 8 - mt, p)
    widx = {k: i for i, k in enumerate(wit)}
    bx = box(mt)
    out = {}
    t0 = time.time()
    for i in range(i0, min(i1, len(words))):
        v = bx.product(words[i])
        out[i] = restrict(modp(qn.Qn(bx, v, j), p), widx)
    f = CACHE / f"img_j{j}_m{msrc}_{i0}_{i1}_p{p}.pkl"
    f.write_bytes(pickle.dumps(out))
    print(f"images j={j} msrc={msrc} [{i0},{min(i1, len(words))}) {time.time() - t0:.1f}s", flush=True)


def load_images(p, j, msrc, n):
    got = {}
    for f in CACHE.glob(f"img_j{j}_m{msrc}_*_p{p}.pkl"):
        got.update(pickle.loads(f.read_bytes()))
    missing = [i for i in range(n) if i not in got]
    return got, missing


def solve_row(rows, ncols, target, p):
    """find x with sum_i x_i rows[i] = target (sparse dict rows on ncols columns); None if inconsistent."""
    k = len(rows)
    M = flint.nmod_mat(ncols, k + 1, p)   # transpose, augmented
    for i, r in enumerate(rows):
        for c, v in r.items():
            M[c, i] = v
    for c, v in target.items():
        M[c, k] = v % p
    R, rank = M.rref()
    x = [0] * k
    col = 0
    for row in range(rank):
        while R[row, col] == 0:
            col += 1
        if col == k:
            return None, rank
        x[col] = int(R[row, k])
    return x, rank


def solve(p, m):
    t0 = time.time()
    res = {"m": m, "prime": p, "nu": {k: str(v) for k, v in NU.items()}}
    words_t, wit_t = basis(m, 8 - m, p)
    widx = {k: i for i, k in enumerate(wit_t)}
    bx = box(m)
    # R_m
    R = {}

    def addvec(vec, c):
        for k, v in vec.items():
            R[k] = (R.get(k, 0) + c * v) % p

    # j = m term: Q_m O_0
    if m in NU or m == 4:
        qO0 = modp(qn.Qn(bx, O0_poly(bx), m), p)
        res[f"Q{m}O0_terms"] = len(qO0)
        if m == 4:
            assert not qO0
        else:
            addvec(restrict(qO0, widx), NU[m].numerator * pow(NU[m].denominator, -1, p))
    for j in range(1, m):
        msrc = m - j
        x = pickle.loads((CACHE / f"O{msrc}_p{p}.pkl").read_bytes())
        n = len(x)
        imgs, missing = load_images(p, j, msrc, n)
        need = [i for i in missing if x[i]]
        assert not need, f"missing images j={j} msrc={msrc}: {len(need)}"
        nu = NU[j].numerator * pow(NU[j].denominator, -1, p)
        for i, xi in enumerate(x):
            if xi:
                addvec(imgs[i], nu * xi)
    R = {k: v for k, v in R.items() if v}
    res["R_nonzero_coords"] = len(R)
    # Q_0 on C^{(m)}_{7-m}
    words_u, _ = basis(m, 7 - m, p)
    rows = [restrict(modp(bx.Q0(ws), p), widx) for ws in words_u]
    neg = {k: (-v) % p for k, v in R.items()}
    x, rank = solve_row(rows, len(wit_t), neg, p)
    res["dim_unknowns"] = len(words_u)
    res["dim_target"] = len(words_t)
    res["rank_Q0"] = rank
    res["solvable"] = x is not None
    if x is not None:
        res["support"] = sum(1 for v in x if v)
        (CACHE / f"O{m}_p{p}.pkl").write_bytes(pickle.dumps(x))
        # verify: Q_0 O_m + R_m = 0 on witness coordinates
        chk = dict(R)
        for i, xi in enumerate(x):
            if xi:
                for k, v in rows[i].items():
                    chk[k] = (chk.get(k, 0) + xi * v) % p
        assert not any(chk.values())
    res["seconds"] = round(time.time() - t0, 1)
    print(json.dumps(res), flush=True)
    (HERE / f"s4_chain_m{m}_p{p}.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    p = int(sys.argv[1])
    if sys.argv[2] == "images":
        images(p, *map(int, sys.argv[3:7]))
    elif sys.argv[2] == "solve":
        solve(p, int(sys.argv[3]))
