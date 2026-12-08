"""One-sided subcomplex (traces, M, P; no MM, R) of the Budzik-Gaiotto complex on s distinct letters, Q = 0.
Semi-invariant part computed as coinvariants of the off-diagonal gl_k + gl_k actions rho(P0_xy), rho(MM0_xy).
Output: dim H^a(Delta) by antifield number a = #P, versus the physical multilinear dimension.
usage: python3 onesided.py k N s"""
import sys, time
from itertools import permutations
import paths  # noqa: F401
from holography.bg_complex_k import BGk, T, M, P, MM, R
from holography.rank_mod import SpanP
from multilinear_bg import letters, sector


def physical_dim(s, N):
    """sum of f_lambda^2 over partitions of s with at most N rows (hook length formula)."""
    from math import factorial

    def parts(n, mx):
        if n == 0:
            yield ()
            return
        for a in range(min(n, mx), 0, -1):
            for rest in parts(n - a, a):
                yield (a,) + rest

    tot = 0
    for lam in parts(s, s):
        if len(lam) > N:
            continue
        conj = [sum(1 for x in lam if x > j) for j in range(lam[0])] if lam else []
        hook = 1
        for i, li in enumerate(lam):
            for j in range(li):
                hook *= li - j + conj[j] - i - 1
        tot += (factorial(s) // hook) ** 2
    return tot


def run(k, N, s, p=2147483647):
    alg = letters("0" * s)
    bg = BGk(alg, k)
    ch = bg.chains(sector(s), (k * N,))
    Tch = tuple([N] * k + [N] * k)
    one = lambda m: all(g[0] in (T, M, P) for g in m)
    V = {}
    for (c, g), monos in ch.items():
        for m in monos:
            if one(m):
                V.setdefault(c, {}).setdefault(-g, []).append(m)
    ops = []
    for x in range(k):
        for y in range(k):
            if x != y:
                for t in (P, MM):
                    beta = (t, (), x, y)
                    ops.append((beta, bg.charge(beta)))
    VT = V.get(Tch, {})
    out = {}
    spans = {}
    for a in sorted(VT):
        sp = SpanP(p)
        for beta, cb in ops:
            src = tuple(t - c for t, c in zip(Tch, cb))
            for m in V.get(src, {}).get(a, []):
                v = bg.rho(beta, m)
                assert all(all(gg[0] in (T, M, P) for gg in kk) for kk in v), "left the one-sided algebra"
                if v:
                    sp.add(v)
        spans[a] = sp
    rankd = {}
    for a in sorted(VT):
        if a == 0:
            continue
        base = SpanP(p)
        for row in spans.get(a - 1, SpanP(p)).piv.values():
            base.add(row)
        r0 = base.dim()
        for m in VT[a]:
            v = bg.Delta(list(m), N)
            if v:
                base.add(v)
        rankd[a] = base.dim() - r0
    for a in sorted(VT):
        h = len(VT[a]) - spans[a].dim() - rankd.get(a, 0) - rankd.get(a + 1, 0)
        out[a] = (len(VT[a]), spans[a].dim(), h)
    return out


if __name__ == "__main__":
    k, N, s = map(int, sys.argv[1:4])
    t0 = time.time()
    out = run(k, N, s)
    H = {a: v[2] for a, v in out.items() if v[2]}
    print(f"one-sided k={k} N={N} s={s}: H^a={H} phys={physical_dim(s, N)} dims={ {a: (v[0], v[0]-v[1]) for a, v in out.items()} } ({time.time()-t0:.1f}s)", flush=True)
