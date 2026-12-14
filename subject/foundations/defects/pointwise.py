r"""Exact pointwise identity at rational Schwinger times, the 17 control graphs:

    D_pos(t) = varsigma_ext * D_htk(t)     (fiber integral of posspace.py vs htk density)

T=0,1 (kappa = 0): htk.brute.density;  T=2 (kappa != 0): htk.bulk_momentum.FourierBulkKernel
(numerator / U^power, energy_numerator / U), compared as rationals, radicands and exponents.

usage: python3 pointwise.py [npoints]
"""
import os
import random
import sys
import time
from fractions import Fraction as Fr
from math import comb

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from posspace import bulk_density_exact  # noqa: E402

ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "code"))
import htk  # noqa: E402
from htk import brute  # noqa: E402
from htk.bulk_momentum import FourierBulkKernel  # noqa: E402
from htk.topological_polynomial import _q, rational  # noqa: E402

PAIRS = [(H, T) for T in (0, 1, 2) for H in range(0, 7 - T) if H + T >= 1]


def sext(N, D, n, nv):
    s = comb(N, 2) * comb(D, 2) + n * D + (nv - 1) * n * comb(D, 2)
    return -1 if s & 1 else 1


def graph(H, T):
    D = H + T
    if T == 1:
        return htk.theta(1, D, D)[0]
    return htk.polygon(D + 1)


def main(argv):
    npts = int(argv[1]) if len(argv) > 1 else 3
    rng = random.Random(42)
    ok_all = True
    for H, T in PAIRS:
        G = graph(H, T)
        nv, E = G.nv, G.edges
        N = len(E)
        n = N - nv + 1
        D = H + T
        s = sext(N, D, n, nv)
        lam = [[Fr(rng.randint(-5, 5), rng.randint(1, 3)) for _ in range(H)] for _ in range(nv - 1)] if H else None
        kap = [[Fr(rng.randint(-3, 3), 8) for _ in range(T)] for _ in range(nv - 1)] if T == 2 else None
        FK = FourierBulkKernel(G, lam, kap, H=H, T=2) if T == 2 else None
        t0 = time.time()
        ok = True
        for _ in range(npts):
            t = [Fr(rng.randint(1, 9), rng.randint(1, 5)) for _ in range(N)]
            c, U, p, ex = bulk_density_exact(nv, E, t, H, T, lam, kap)
            if T < 2:
                d = brute.density(G, t, lam, T)
                ok &= (not c.im) and ex == 0 and c.re / U ** H == s * d.coeff and (T == 0 or d.radicand == U)
            else:
                poly, power = FK.inserted(())
                tq = tuple(map(_q, t))
                Uh = rational(FK.U(*tq))
                num = rational(poly(*tq))
                Pf = rational(FK.energy_numerator(*tq)) / Uh
                # actual value = i^{nT} * num / U^power * e^{-P};  i^{nT} = i^2 = -1 at n = 1
                ok &= (Uh == U) and (not c.im) and (ex.re == -Pf) and not ex.im
                ok &= power.denominator == 1 and p.denominator == 1
                ok &= c.re * Uh ** (int(power) - int(p)) == s * (-num)
        ok_all &= ok
        print("(H,T)=(%d,%d) %-14s N=%2d n=%d  sign %+d  %d points  %s  [%.1fs]"
              % (H, T, G.name, N, n, s, npts, "identical" if ok else "FAIL", time.time() - t0), flush=True)
    print("all identical" if ok_all else "FAILURES")
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
