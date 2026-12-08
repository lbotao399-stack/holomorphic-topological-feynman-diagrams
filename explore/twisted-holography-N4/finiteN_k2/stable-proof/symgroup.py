"""Exact group-algebra tools for S_n: Jucys-Murphy elements, contents, characters (Murnaghan-Nakayama)."""
from fractions import Fraction
from functools import lru_cache
from itertools import permutations
from math import factorial


def compose(p, q):
    """(p q)(i) = p(q(i)); acting on the right of a diagram sigma means sigma -> sigma o q."""
    return tuple(p[i] for i in q)


def ga_mul(a, b):
    out = {}
    for p, x in a.items():
        for q, y in b.items():
            r = compose(p, q)
            v = out.get(r, 0) + x * y
            if v:
                out[r] = v
            else:
                out.pop(r, None)
    return out


def ga_add(a, b, s=1):
    out = dict(a)
    for p, y in b.items():
        v = out.get(p, 0) + s * y
        if v:
            out[p] = v
        else:
            out.pop(p, None)
    return out


def unit(n):
    return {tuple(range(n)): 1}


def scalar(n, t):
    return {tuple(range(n)): t} if t else {}


def transposition(n, i, j):
    p = list(range(n))
    p[i], p[j] = p[j], p[i]
    return tuple(p)


def star(n, i, active):
    """J_i^A = sum_{j in A} (ij)."""
    return {transposition(n, i, j): 1 for j in active}


def cycles(p):
    seen, out = set(), []
    for i in range(len(p)):
        if i not in seen:
            c, j = [], i
            while j not in seen:
                seen.add(j)
                c.append(j)
                j = p[j]
            out.append(tuple(c))
    return out


def sign(p):
    return (-1) ** (len(p) - len(cycles(p)))


def G(n, t, eps, support=None):
    """G^+_A(t) (eps=+1) or G^-_A(t) (eps=-1) on the label set A = support (default all)."""
    A = list(range(n)) if support is None else sorted(support)
    out = {}
    for q in permutations(A):
        p = list(range(n))
        for a, b in zip(A, q):
            p[a] = b
        p = tuple(p)
        c = len(cycles(q_restricted(p, A)))
        v = (sign(p) if eps < 0 else 1) * Fraction(t) ** c
        if v:
            out[p] = v
    return out


def q_restricted(p, A):
    idx = {a: i for i, a in enumerate(A)}
    return tuple(idx[p[a]] for a in A)


def partitions(n, mx=None):
    mx = n if mx is None else mx
    if n == 0:
        yield ()
        return
    for a in range(min(n, mx), 0, -1):
        for rest in partitions(n - a, a):
            yield (a,) + rest


def contents(lam):
    return [j - i for i, r in enumerate(lam) for j in range(r)]


def hook_dim(lam):
    n = sum(lam)
    conj = [sum(1 for x in lam if x > j) for j in range(lam[0])] if lam else []
    h = 1
    for i, r in enumerate(lam):
        for j in range(r):
            h *= r - j + conj[j] - i - 1
    return factorial(n) // h


@lru_cache(maxsize=None)
def mn_char(lam, mu):
    """Murnaghan-Nakayama: chi^lam(mu), mu a cycle type (tuple)."""
    if not mu:
        return 1 if sum(lam) == 0 else 0
    r, rest = mu[0], mu[1:]
    # beta-numbers
    L = len(lam)
    beta = [lam[i] + (L - 1 - i) for i in range(L)]
    total = 0
    bs = set(beta)
    for b in beta:
        if b - r >= 0 and (b - r) not in bs:
            nb = sorted([x for x in beta if x != b] + [b - r], reverse=True)
            ht = sum(1 for x in beta if b - r < x < b)
            new = tuple(x - (L - 1 - i) for i, x in enumerate(nb))
            new = tuple(x for x in new if x > 0)
            total += (-1) ** ht * mn_char(new, rest)
    return total


def cycle_type(p):
    return tuple(sorted((len(c) for c in cycles(p)), reverse=True))
