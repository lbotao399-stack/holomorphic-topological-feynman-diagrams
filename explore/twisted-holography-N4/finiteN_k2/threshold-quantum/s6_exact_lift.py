"""Exact (rational) lift of the mod-p chain of s4_chain.py and exact verification over Q:
    x_m (mod p1), x_m (mod p2)  --CRT + rational reconstruction-->  O_m in Q^{dim C^{(m)}_{7-m}},
    check over Q, on full component polynomials (no witness restriction):
    Q_0 O_m + sum_{j=1}^{m} nu_j Q_j O_{m-j} = 0,   m = 1..4,   and  Q_0 O_0 = 0.
Primes: argv (default the two s4 primes); solutions mod q from s4_chain.py or s7_multiprime.py, all on the
P1 basis (bases cached for other primes asserted equal).  Writes s6_exact_lift.json and s6_O_exact.json.
Usage: python3 s6_exact_lift.py [q1 q2 ...]"""
import json
import pickle
import sys
import time
from fractions import Fraction
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import s4_chain as C  # noqa: E402
import qn  # noqa: E402

P1 = 2147483647
PR = [int(a) for a in sys.argv[1:]] or [P1, 2147483629]
M = 1
for q in PR:
    M *= q
BOUND = isqrt(M // 2)


def ratrec(a):
    """rational reconstruction of a mod M with |num|, den <= BOUND."""
    r0, r1, s0, s1 = M, a % M, 0, 1
    while r1 > BOUND:
        q = r0 // r1
        r0, r1, s0, s1 = r1, r0 - q * r1, s1, s0 - q * s1
    if s1 == 0 or abs(s1) > BOUND:
        raise ValueError("ratrec")
    f = Fraction(r1, s1)
    assert (f.numerator - a * f.denominator) % M == 0
    return f


def crt(res):
    a, mod = 0, 1
    for r, q in zip(res, PR):
        a += mod * ((r - a) * pow(mod, -1, q) % q)
        mod *= q
    return a % M


t0 = time.time()
res = {"primes": PR, "nu": {k: str(v) for k, v in C.NU.items()}}
O = {}
words = {}
for m in range(1, 5):
    w1, _ = C.basis(m, 7 - m, P1)
    for q in PR:
        if (C.CACHE / f"basis_m{m}_l{7 - m}_p{q}.pkl").exists():
            assert C.basis(m, 7 - m, q)[0] == w1, (m, q)
    words[m] = w1
    xs = [pickle.loads((C.CACHE / f"O{m}_p{q}.pkl").read_bytes()) for q in PR]
    assert all(len(x) == len(w1) for x in xs)
    assert all([bool(a) for a in x] == [bool(a) for a in xs[0]] for x in xs), m
    O[m] = {i: ratrec(crt(t)) for i, t in enumerate(zip(*xs)) if t[0]}
    dens = {f.denominator for f in O[m].values()}
    res[f"O{m}"] = {"support": len(O[m]), "max_num": max(abs(f.numerator) for f in O[m].values()),
                    "max_den": max(dens)}
    print("lift", m, res[f"O{m}"], round(time.time() - t0, 1), flush=True)


def poly_of(bx, m):
    assert m == 0
    return C.O0_poly(bx)


for m in range(0, 5):
    bx = C.box(m)
    tot = {}
    if m == 0:
        bx.add(tot, C.S.Q0_poly(bx, poly_of(bx, 0)))
    else:
        for i, c in O[m].items():
            bx.add(tot, bx.Q0(words[m][i]), c)
        for j in range(1, m + 1):
            if m - j == 0:
                img = qn.Qn(bx, poly_of(bx, 0), j)
                if j == 4:
                    assert not img
                    continue
                bx.add(tot, img, C.NU[j])
                continue
            for i, c in O[m - j].items():
                bx.add(tot, qn.Qn(bx, bx.product(words[m - j][i]), j), C.NU[j] * c)
    tot = {k: v for k, v in tot.items() if v}
    res[f"check_m{m}"] = {"residual_terms": len(tot)}
    print("check", m, len(tot), round(time.time() - t0, 1), flush=True)
    assert not tot, m

res["seconds"] = round(time.time() - t0, 1)
print(json.dumps(res), flush=True)
(HERE / "s6_exact_lift.json").write_text(json.dumps(res, indent=1))
(HERE / "s6_O_exact.json").write_text(json.dumps(
    {f"O{m}": [[list(map(list, words[m][i])), str(c)] for i, c in sorted(O[m].items())] for m in O}))
