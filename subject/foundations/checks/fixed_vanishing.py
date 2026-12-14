"""Corollary cor:fixedvanish by direct position-space fiber integration (posspace.fiber_exact, no formula).

Cases (random connected graphs, random t, random holomorphic directions with sources and fixed values):
  A: two real directions, same fixed set, fixed values 0, no real sources          -> form == 0
  B: one real direction with m_a odd, fixed values 0, no real sources             -> form == 0
controls:
  A1: two real directions, different fixed sets of size >= 2                      -> nonzero possible
  A2: as A with generic real momenta kappa^a != kappa^a'                           -> nonzero possible
  B1: one real direction with m_a even                                             -> nonzero possible
(controls show the fiber integral detects nonzero forms; two-direction forms vanish often for other reasons)
dX_F set to 0 (spectators=False): fixed positions are constants.
Only cases with total dt-degree sum_a m_a <= N are counted (otherwise every form vanishes by degree).
Run from the repo root: PYTHONPATH=subject/foundations/defects python3 subject/foundations/checks/fixed_vanishing.py
"""
import random
import sys
import time
from fractions import Fraction as Fr

from posspace import QI, fiber_exact


def connected(nv, edges):
    par = list(range(nv))

    def f(x):
        while par[x] != x:
            x = par[x]
        return x
    for a, b in edges:
        par[f(a)] = f(b)
    return len({f(v) for v in range(nv)}) == 1


def rgraph(rng):
    while True:
        nv = rng.randint(4, 6)
        N = rng.randint(nv, nv + 3)
        edges = [tuple(rng.sample(range(nv), 2)) for _ in range(N)]
        if connected(nv, edges):
            return nv, edges


def rq(rng):
    return Fr(rng.randint(-4, 4), rng.randint(1, 3))


def hol_dir(rng, nv):
    F = rng.sample(range(nv), rng.randint(1, nv - 1))
    fixed = {}
    for v in F:
        z = QI(rq(rng), rq(rng))
        fixed[v] = (z, QI(z.re, -z.im))
    src = {v: QI(rq(rng), rq(rng)) for v in range(nv) if v not in F and rng.random() < 0.7}
    anti = {v: QI(rq(rng), rq(rng)) for v in range(nv) if v not in F and rng.random() < 0.5}
    return ("hol", fixed, src, anti)


def nonzero(form):
    return any(bool(v) for v in form.values())


def m_of(nv, N, F):
    return N - (nv - len(F))


def deg_ok(nv, N, dirs):
    return sum(m_of(nv, N, list(d[1].keys())) for d in dirs) <= N


def run(ntr, rng):
    stats = {k: [0, 0] for k in ("A", "B", "A1", "A2", "B1")}
    tries = 0
    while min(stats["A"][1], stats["B"][1]) < ntr and tries < 200 * ntr:
        tries += 1
        nv, E = rgraph(rng)
        N = len(E)
        t = [Fr(rng.randint(1, 9), rng.randint(1, 4)) for _ in range(N)]
        hols = [hol_dir(rng, nv) for _ in range(rng.choice([0, 0, 1]))]
        k = rng.randint(1, min(3, nv - 1))
        F = rng.sample(range(nv), k)
        zero = {v: Fr(0) for v in F}
        dirs = [("real", dict(zero), {}), ("real", dict(zero), {})] + hols
        if deg_ok(nv, N, dirs) and m_of(nv, N, F) % 2 == 0:
            stats["A"][0] += not nonzero(fiber_exact(nv, E, t, dirs, spectators=False)["form"])
            stats["A"][1] += 1
            F2 = rng.sample(range(nv), k)
            if k >= 2 and sorted(F2) != sorted(F) and m_of(nv, N, F2) % 2 == 0:
                d1 = [("real", dict(zero), {}), ("real", {v: Fr(0) for v in F2}, {})] + hols
                if deg_ok(nv, N, d1):
                    stats["A1"][0] += nonzero(fiber_exact(nv, E, t, d1, spectators=False)["form"])
                    stats["A1"][1] += 1
            kap = lambda: {v: Fr(rng.randint(-3, 3)) for v in range(nv) if v not in F}
            d2 = [("real", dict(zero), kap()), ("real", dict(zero), kap())] + hols
            stats["A2"][0] += nonzero(fiber_exact(nv, E, t, d2, spectators=False)["form"])
            stats["A2"][1] += 1
        dirs = [("real", dict(zero), {})] + hols
        if deg_ok(nv, N, dirs):
            form = fiber_exact(nv, E, t, dirs, spectators=False)["form"]
            if m_of(nv, N, F) % 2 == 1:
                stats["B"][0] += not nonzero(form)
                stats["B"][1] += 1
            else:
                stats["B1"][0] += nonzero(form)
                stats["B1"][1] += 1
    return stats


def main():
    t0 = time.time()
    ntr = int(sys.argv[1]) if len(sys.argv) > 1 else 60
    stats = run(ntr, random.Random(20261214))
    for k, (a, b) in stats.items():
        tag = "vanishing" if k in ("A", "B") else "control nonzero"
        print("%-3s %-16s %d/%d" % (k, tag, a, b))
    ok = stats["A"][0] == stats["A"][1] and stats["B"][0] == stats["B"][1]
    print("corollary %s; %.1fs" % ("PASS" if ok else "FAIL", time.time() - t0))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
