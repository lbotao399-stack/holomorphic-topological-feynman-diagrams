"""All-loop fan Q_n (LLC Thm b-00088 / eq. (sum-N4-taylor), (sum-N4-coeff), (sum-N4-letters)) on SU(2)
component polynomials of su2lib, with all input-derivative moments.  Normalization: lambda^n-type factors
dropped; the relative weights nu_n of Q = Q_0 + sum_n nu_n hbar^n Q_n are fixed by nilpotency (t3_nilpotency.py).

Conversions used (x = ordinary coordinates, letters X_{p,q,S} = coefficient of z1^p z2^q theta^S):
  (1/2) z_b d^b  = z . grad_x  (paper's statement below (sum-N4-taylor));
  int d^4z z1^p z2^q  delta/delta C(x+z,theta)  =  delta/delta C_{p,q}(theta)  := sum_S theta^{S^c} sigma(S) d/dX_{p,q,S};
  d_x^{(P,Q)} C(0,theta) = P! Q! C_{P,Q}(theta),  C_{P,Q}(theta) = sum_S theta^S X_{P,Q,S};
  outputs d_{+a1..an} C^D d_+^{a1..an} C^E -> sum_a binom(n,a) (-1)^(n-a) d_x^{(a,n-a)}C^D d_x^{(n-a,a)}C^E  (eps^{12}=1);
  colour chain C_{A1 D R1} C_{A2 R1 R2} ... C_{A_{n+1} R_n E} -> tr([e^{a_{n+1}},[...,[e^{a_1}, u]...]] v),
  u = sum_A out1_A e_A, v = sum_B out2_B e_B, spoke derivative d/dx_{a_j} paired with dual basis e^{a_j}.
"""
import sys
from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import product as iproduct
from math import comb, factorial
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import su2lib as S  # noqa: E402


# ---------------- moment coefficients c^{(n)}
def c_coeff(n, r, s):
    """r: dict (i,k)->r_ik (1<=i<=k<=n), s: list s_1..s_n.  eq. (sum-N4-coeff)."""
    def R(i, k):
        return r.get((i, k), 0)
    rn = sum(R(i, n) for i in range(1, n + 1))
    ss = sum(s)
    val = Fraction(factorial(rn) * factorial(n - 1 + ss), factorial(n + 1 + rn + ss))
    for j in range(1, n):
        val /= (n - j + 1 + sum(R(i, k) for k in range(j, n + 1) for i in range(1, k + 1)))
    for j in range(1, n):
        a = 1 + sum(R(i, j) for i in range(1, j + 1))
        b = j - 1 + sum(s[i - 1] + sum(R(i, k) for k in range(j + 1, n + 1)) for i in range(1, j + 1))
        c = j + 1 + sum(s[i - 1] + sum(R(i, k) for k in range(j, n + 1)) for i in range(1, j + 1))
        val *= Fraction(factorial(a) * factorial(b), factorial(c))
    return val


def compositions(total, parts):
    if parts == 0:
        if total == 0:
            yield ()
        return
    for x in range(total + 1):
        for rest in compositions(total - x, parts - 1):
            yield (x,) + rest


# polynomial in variables: z_j^1, z_j^2 (j=1..n+1), G1^1, G1^2, G2^1, G2^2 ; exponent tuple
def poly_mul(A, B):
    out = defaultdict(Fraction)
    for ka, va in A.items():
        for kb, vb in B.items():
            out[tuple(x + y for x, y in zip(ka, kb))] += va * vb
    return {k: v for k, v in out.items() if v}


def linear_power(n, coeffs, out, power):
    """((sum_j coeffs_j z_j) . grad_out)^power / power!  as polynomial; out in {1,2}."""
    nv = 2 * (n + 1) + 4
    base = {}
    for j, c in coeffs.items():
        for d in (0, 1):
            e = [0] * nv
            e[2 * (j - 1) + d] = 1
            e[2 * (n + 1) + 2 * (out - 1) + d] = 1
            base[tuple(e)] = base.get(tuple(e), 0) + Fraction(c)
    res = {tuple([0] * nv): Fraction(1)}
    for _ in range(power):
        res = poly_mul(res, base)
    return {k: v / factorial(power) for k, v in res.items()}


@cache
def displacement(n, m):
    """Sum over moment partitions of total order m of c * displacement factors.
    Returns dict exponent-tuple -> Fraction."""
    pairs = [(i, k) for k in range(1, n + 1) for i in range(1, k + 1)]
    nvar = 2 + len(pairs) + n
    out = defaultdict(Fraction)
    for comp in compositions(m, nvar):
        r0, s0 = comp[0], comp[1]
        r = {pairs[t]: comp[2 + t] for t in range(len(pairs)) if comp[2 + t]}
        s = list(comp[2 + len(pairs):])
        c = c_coeff(n, r, s)
        poly = linear_power(n, {1: 1}, 1, r0)
        poly = poly_mul(poly, linear_power(n, {n + 1: 1}, 2, s0))
        for (i, k), v in r.items():
            poly = poly_mul(poly, linear_power(n, {i + 1: 1, i: -1}, 1, v))
        for i in range(1, n + 1):
            if s[i - 1]:
                poly = poly_mul(poly, linear_power(n, {i: 1, i + 1: -1}, 2, s[i - 1]))
        for k, v in poly.items():
            out[k] += c * v
    return {k: v for k, v in out.items() if v}


@cache
def spoke_table(n, m):
    """dict spoke-jet tuple ((p1,q1),...,(p_{n+1},q_{n+1})) -> list of (coeff, out1jet, out2jet)."""
    tab = defaultdict(lambda: defaultdict(Fraction))
    for e, c in displacement(n, m).items():
        jets = tuple((e[2 * j], e[2 * j + 1]) for j in range(n + 1))
        g1 = (e[2 * (n + 1)], e[2 * (n + 1) + 1])
        g2 = (e[2 * (n + 1) + 2], e[2 * (n + 1) + 3])
        for a in range(n + 1):
            j1 = (a + g1[0], n - a + g1[1])
            j2 = (n - a + g2[0], a + g2[1])
            coef = c * comb(n, a) * (-1) ** (n - a) * factorial(j1[0]) * factorial(j1[1]) \
                * factorial(j2[0]) * factorial(j2[1])
            tab[jets][(j1, j2)] += coef
    return {k: [(v, j1, j2) for (j1, j2), v in d.items() if v] for k, d in tab.items()}


# ---------------- colour tensor
def mcomm(A, B):
    return S.msub(S.mm(A, B), S.mm(B, A))


@cache
def colour(n):
    """T[(a_1..a_{n+1}, A, B)] = tr([e^{a_{n+1}},[...,[e^{a_1}, e_A]...]] e_B)."""
    T = {}
    for avec in iproduct(range(3), repeat=n + 1):
        for A in range(3):
            w = S.BASIS[A]
            for a in avec:
                w = mcomm(S.DUAL[a], w)
            for B in range(3):
                v = S.tr(S.mm(w, S.BASIS[B]))
                if v:
                    T[avec + (A, B)] = Fraction(v)
    return T


# ---------------- functional derivatives with jets
def func_deriv_jet(bx, poly, a, jet):
    out = {}
    for Sset in S.SUBSETS:
        key = jet + (Sset,)
        if key not in S.KEYIDX:
            continue
        x = S.KEYIDX[key]
        if x not in bx.letters:
            continue
        d = bx.deriv(poly, x, a)
        if not d:
            continue
        Sc = tuple(i for i in (1, 2, 3) if i not in Sset)
        bx.add(out, bx.mul(S.theta_poly(Sc), d), S.sigma(Sset))
    return out


def letter_jets(bx, poly):
    """jets (p,q) of letters present in poly."""
    present = set()
    for key in poly:
        present |= {k for k in range(bx.NODD) if key >> k & 1}
    jets = set()
    inv_odd = {v: k for k, v in bx.odd.items()}
    for b in present:
        if b >= 3:
            x, _ = inv_odd[b]
            jets.add(S.KEYS[x][:2])
    inv_even = {v: k for k, v in bx.even.items()}
    for key in poly:
        e = key >> bx.NODD
        k = 0
        while e:
            if e & ((1 << bx.BITS) - 1):
                x, _ = inv_even[k]
                jets.add(S.KEYS[x][:2])
            e >>= bx.BITS
            k += 1
    return jets


def poly_degree(bx, poly):
    """total z-derivative order of the (charge-homogeneous) polynomial: n_+ + n_- of one monomial."""
    key = next(iter(poly))
    inv_odd = {v: k for k, v in bx.odd.items()}
    inv_even = {v: k for k, v in bx.even.items()}
    tot = 0
    for b in range(3, bx.NODD):
        if key >> b & 1:
            x, _ = inv_odd[b]
            tot += S.KEYS[x][0] + S.KEYS[x][1]
    e = key >> bx.NODD
    k = 0
    while e:
        ex = e & ((1 << bx.BITS) - 1)
        if ex:
            x, _ = inv_even[k]
            tot += ex * (S.KEYS[x][0] + S.KEYS[x][1])
        e >>= bx.BITS
        k += 1
    return tot


def Qn(bx, poly, n, maxm=None):
    """n-loop fan on a component polynomial (Fractions allowed in output)."""
    if not poly:
        return {}
    jets = sorted(letter_jets(bx, poly))
    dcache = {}

    def D(spokes):
        """iterated functional derivative for a sorted tuple of (a, jet)."""
        if spokes in dcache:
            return dcache[spokes]
        if not spokes:
            return poly
        prev = D(spokes[1:])
        val = func_deriv_jet(bx, prev, spokes[0][0], spokes[0][1]) if prev else {}
        dcache[spokes] = val
        return val

    T = colour(n)
    outc = {}

    def outcomp(jet, A):
        k = (jet, A)
        if k not in outc:
            outc[k] = S.superfield_comp(bx, jet, A)
        return outc[k]

    total = {}
    maxdeg = poly_degree(bx, poly) if maxm is None else maxm
    for m in range(0, maxdeg + 1):
        tab = spoke_table(n, m)
        for sj, outs in tab.items():
            if any(j not in jets for j in sj):
                continue
            for avec in iproduct(range(3), repeat=n + 1):
                spokes = tuple(sorted(zip(avec, sj)))
                d = D(spokes)
                if not d:
                    continue
                pref = {}
                for coef, j1, j2 in outs:
                    for A in range(3):
                        for B in range(3):
                            t = T.get(avec + (A, B))
                            if not t:
                                continue
                            o1, o2 = outcomp(j1, A), outcomp(j2, B)
                            if o1 and o2:
                                bx.add(pref, bx.mul(o1, o2), coef * t)
                if pref:
                    bx.add(total, S.berezin(bx, bx.mul(pref, d)))
    return {k: v for k, v in total.items() if v}
