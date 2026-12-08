"""Multi-prime solve of the completion chain of s4_chain.py, for rational reconstruction of O_1..O_4.
Exact data (computed once, Fractions): Q_j(b_i) and Q_0(b_i) for the basis b_i of C^{(m)}_{7-m}, and Q_m O_0,
all restricted to the witness columns (prime P1) of C^{(m)}_{8-m}; P1-pivot columns are independent over Q, so the
restriction is injective over Q.  Per prime q: the chain mod q (canonical rref solution, free variables 0).
Correctness does not rest on this file: s6_exact_lift.py verifies the reconstructed O_m over Q on full polynomials.
Usage:  python3 s7_multiprime.py exact J MSRC     # Q_J images of C^{(MSRC)} (J=0: Q_0 rows; MSRC=0: Q_J O_0)
        python3 s7_multiprime.py solve q1 q2 ...  # chain mod each q, pickles O{m}_p{q}.pkl in the s4 cache"""
import pickle
import sys
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import s4_chain as C  # noqa: E402
import qn  # noqa: E402

P1 = 2147483647
EX = C.CACHE / "exact"
EX.mkdir(exist_ok=True)


def exact(j, msrc):
    t0 = time.time()
    mt = msrc + j
    _, wit = C.basis(mt, 8 - mt, P1)
    widx = {k: i for i, k in enumerate(wit)}
    bx = C.box(mt)
    out = {}
    if msrc == 0:
        out[0] = C.restrict(qn.Qn(bx, C.O0_poly(bx), j), widx)
    else:
        words, _ = C.basis(msrc, 7 - msrc, P1)
        for i, ws in enumerate(words):
            poly = bx.Q0(ws) if j == 0 else qn.Qn(bx, bx.product(ws), j)
            out[i] = {k: v for k, v in C.restrict(poly, widx).items() if v}
    (EX / f"j{j}_m{msrc}.pkl").write_bytes(pickle.dumps(out))
    print(f"exact j={j} msrc={msrc} n={len(out)} nnz={sum(map(len, out.values()))} {time.time() - t0:.1f}s",
          flush=True)


def red(d, q):
    o = {}
    for k, v in d.items():
        v = Fraction(v)
        v = v.numerator * pow(v.denominator, -1, q) % q
        if v:
            o[k] = v
    return o


def solve(q):
    t0 = time.time()
    x = {}
    for m in range(1, 5):
        _, wit = C.basis(m, 8 - m, P1)
        R = {}

        def addvec(vec, c):
            for k, v in vec.items():
                R[k] = (R.get(k, 0) + c * v) % q
        if m <= 3:
            e = pickle.loads((EX / f"j{m}_m0.pkl").read_bytes())[0]
            addvec(red(e, q), C.NU[m].numerator * pow(C.NU[m].denominator, -1, q))
        for j in range(1, m):
            imgs = pickle.loads((EX / f"j{j}_m{m - j}.pkl").read_bytes())
            nu = C.NU[j].numerator * pow(C.NU[j].denominator, -1, q)
            for i, xi in enumerate(x[m - j]):
                if xi:
                    addvec(red(imgs[i], q), nu * xi)
        rows0 = pickle.loads((EX / f"j0_m{m}.pkl").read_bytes())
        rows = [red(rows0[i], q) for i in range(len(rows0))]
        sol, rank = C.solve_row(rows, len(wit), {k: (-v) % q for k, v in R.items() if v}, q)
        assert sol is not None, (q, m)
        x[m] = sol
        (C.CACHE / f"O{m}_p{q}.pkl").write_bytes(pickle.dumps(sol))
        print(f"q={q} m={m} rank={rank} support={sum(1 for v in sol if v)} {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "exact":
        exact(int(sys.argv[2]), int(sys.argv[3]))
    else:
        for q in map(int, sys.argv[2:]):
            solve(q)
