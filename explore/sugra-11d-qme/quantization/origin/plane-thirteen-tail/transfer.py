"""Positive Witt contraction of the differential adding one singleton."""

import os
import shlex
import subprocess
from functools import cache
from itertools import combinations
from math import comb
from pathlib import Path
from runpy import run_path

src = Path(__file__).resolve().parents[1]
old = run_path(str(src / "plane-thirteen-five" / "singletons.py"))
base = old["base"]
add = base["insert"]
sub = base["sub"]
pbw = base["pbw"]
retract = base["retract"]
ins = old["ins"]
prof = old["prof"]
exps = old["exps"]
rank = old["rank"]


@cache
def source(q, r):
    """Bracket lift of a degree-q representative of Witt weight r, before inserting."""
    pre = {r: {(): base["hom"](q, r)[0]}}
    for m in range(r, -1, -1):
        if m not in pre:
            continue
        for w, rows in pre[m].items():
            for alpha, c in rows.items():
                for i, j in enumerate(alpha):
                    f = retract(alpha[:i] + alpha[i + 1 :])
                    for word, b in pbw((j,) + w).items():
                        z = -b * c * (-1) ** i
                        out = pre.setdefault(m - j, {}).setdefault(word, {})
                        for u, a in f.items():
                            if u is not None:
                                add(out, u, a * z)
    return pre


@cache
def cross(j, w):
    """Move coefficient actions to the left of the insertion component L_j."""
    if j <= 0:
        return {}
    if not w:
        return {(): 1}
    i = w[0]
    out = {}
    for v, c in cross(j, w[1:]).items():
        sub(out, pbw((i,) + v), c)
    sub(out, cross(j - i, w[1:]), j - 2 * i)
    return out


def universal(q, r, D):
    """Transfer from degree q-1, weight r to degree q, coefficient parameter D."""
    h = source(q - 1, r)
    tgt = base["gon"](q)
    lo = tgt[0]
    result = {k: {} for k in tgt if k <= D}
    pre = {}
    for m, pairs in h.items():
        for w, rows in pairs.items():
            for alpha, c in rows.items():
                for j in range(1, D - m + 1):
                    v, s = ins(j, alpha)
                    if not s or j + m < lo:
                        continue
                    for word, b in cross(j, w).items():
                        if m + j + sum(word) <= D and m + j - r + sum(word) > 0:
                            add(
                                pre.setdefault(m + j, {}).setdefault(word, {}),
                                v,
                                c * s * b,
                            )
    for m in range(D, lo - 1, -1):
        if m not in pre:
            continue
        for w, rows in pre.pop(m).items():
            vec = {}
            for alpha, c in rows.items():
                sub(vec, retract(alpha), c)
            if None in vec:
                add(result[m], w, vec.pop(None))
            for v, c in vec.items():
                for i, j in enumerate(v):
                    if m - j < lo:
                        continue
                    alpha = v[:i] + v[i + 1 :]
                    for u, b in pbw((j,) + w).items():
                        add(
                            pre.setdefault(m - j, {}).setdefault(u, {}),
                            alpha,
                            -c * b * (-1) ** i,
                        )
    return result


@cache
def tree(q, r, D):
    # Negative D selects the vertical differential.
    matrix = universal(q, r, D) if D >= 0 else base["operators"](q, r)
    T = {}
    for k, pol in matrix.items():
        root = T.setdefault(k, {})
        for w, c in pol.items():
            t = root
            for x in w:
                t = t.setdefault(x, {})
            t[0] = c
    return T


def apply(A, t, j, coeff):
    out = {}
    for k, u in t.items():
        if not k:
            sub(out, coeff(j), u)
        else:
            for v, c in apply(A, u, j + k, coeff).items():
                sub(out, A.action(v, k), c)
    return out


def project(A, B, vec):
    ans = {}
    for r in base["gon"](B.q):
        raw = {((), v): a for (x, v), a in vec.items() if x == r}
        if not raw:
            continue
        L = {}
        for ((j0,), v), a in B.insertion(raw).items():
            L.setdefault(j0, {})[v] = a
        for k, T in tree(A.q, r, A.D).items():
            for v, a in apply(A, T, k - r, lambda j, L=L: L.get(j, {})).items():
                add(ans, (k, v), a)
    return ans


def vertical(A, w, q):
    if q >= 5:
        return A.lift(w, q)[1]
    ans = {}
    for r in base["gon"](q):
        pol = {v: a for (x, v), a in w.items() if x == r}
        if not pol:
            continue
        for k, T in tree(q, r, -1).items():
            for v, a in apply(A, T, k - r, lambda j, pol=pol: pol).items():
                add(ans, (k, v), a)
    return ans


def sorted_sign(x):
    if len(set(x)) < len(x):
        return (), 0
    return tuple(sorted(x)), (-1) ** sum(i > j for i, j in combinations(x, 2))


class Block(old["Block"]):
    def __init__(self, n, k, s, d, j, v=0):
        # n is the size of the central block. v>0 gives a second block,
        # a pair of moment degree v. There are k free singleton positions.
        self.n, self.k, self.s = n, k, s
        extra = int(bool(v))
        self.extra = extra
        self.profile = prof(
            (n,) + (2,) * extra + (1,) * k,
            (37 + s - v,) + (v,) * extra + (0,) * k,
            (d,) + (0,) * (k + extra),
            s,
            j,
            0,
        )
        self.q, self.D = self.profile.q, self.profile.D
        A = self.profile.a[1:]
        c = dict(zip(combinations(range(len(A) + 1), 2), self.profile.c, strict=True))
        B = tuple(
            sum(c[min(i, j), max(i, j)] for j in range(len(A) + 1) if i != j)
            for i in range(1, len(A) + 1)
        )

        @cache
        def action(v, j):
            out = {}

            def unit(u, z):
                x, b = sorted_sign(u[extra : k + extra])
                y, e = sorted_sign(u[k + extra :])
                if b * e:
                    add(out, tuple(u[:extra]) + x + y, b * e * z)

            for i in range(len(v)):
                x = list(v)
                x[i] += j
                unit(x, v[i] + B[i] + (1 - A[i]) * (j + 1))
                for l0 in range(i + 1, len(v)):
                    if not c[i + 1, l0 + 1]:
                        continue
                    for a in range(1, j):
                        y = list(v)
                        y[i] += a
                        y[l0] += j - a
                        unit(y, c[i + 1, l0 + 1])
            return out

        self.action = action

    def terms(self, q):
        for t in base["gon"](q):
            for b in range(self.D - t + 1 if self.extra else 1):
                for w in range(self.D - t - b + 1):
                    for x in exps(self.k, w):
                        for y in exps(self.s, self.D - t - b - w):
                            yield t, (b,) * self.extra + x + y

    def insertion(self, row):
        out = {}
        n = self.n
        k = self.k - 1
        s = self.s
        e = self.extra
        for (w, v), c in row.items():
            for i in range(k + 1):
                x = v[i + e]
                u = v[e : i + e] + v[i + e + 1 :]
                for mask in range(1 << (k + s)):
                    ex = n - 1 + x + mask.bit_count()
                    b = tuple(ui + 1 - (mask >> r & 1) for r, ui in enumerate(u))
                    if len(set(b[:k])) != k or len(set(b[k:])) != s:
                        continue
                    for r in range(2 * e + 1):
                        y, a = ins(ex + 2 * e - r, w)
                        if a:
                            add(
                                out,
                                (y, (v[0] + r,) * e + b),
                                c
                                * a
                                * (-1) ** (i + k + mask.bit_count() + r)
                                * comb(2 * e, r),
                            )
        return out

    def cycles(self, exe, prefix, rep):
        p = self.profile
        raw = sorted(self.terms(self.q))
        if p.q == 0:
            for v in raw:
                yield {v: 1}
            return
        assert 1 <= p.q <= 4 and p.D <= 40
        data = (
            prefix
            + " ".join(map(str, [len(p.a) - 1, p.s, p.q, rep, p.D, *p.a, *p.c]))
            + "\n"
        )
        lines = subprocess.check_output([exe], input=data, text=True).splitlines()
        assert int(lines[0].split()[0]) == len(raw)
        for line in lines[1:]:
            yield {w: c for w, c in zip(raw, map(int, line.split()), strict=True) if c}


def selector(path, k, extra):
    """Add singleton alternation to the existing reduced cycle selector."""
    core = (src / "plane-witt.cpp").read_text().split("int main()")[0]
    a = "i > R - T ?"
    b = "for (int i = R - T; i < R; ++i)"
    assert core.count(a) == core.count(b) == 1
    core = core.replace(
        a, f"((i > {extra} && i < {extra + k}) || i > R - T) ?"
    ).replace(
        b,
        f"""
          for (int i = {extra}; i < {extra + k}; ++i)
            for (int j = i; j > {extra}; --j) {{
              if (b[j] == b[j - 1]) return;
              if (b[j] > b[j - 1]) break;
              swap(b[j], b[j - 1]);
              w = -w;
            }}
          """
        + b,
    )
    cpp = path / f"cycle{k}_{extra}.cpp"
    exe = cpp.with_suffix("")
    if not exe.exists():
        cpp.write_text(core + (src / "plane-witt-pair.cpp").read_text())
        subprocess.run(
            [
                *shlex.split(os.environ.get("CXX", "c++")),
                "-O3",
                "-std=c++20",
                str(cpp),
                "-o",
                str(exe),
            ],
            check=True,
        )
    return exe


def check(n, k, s, d, v, path, prefix, need=None, crosscheck=False):
    j = n + 2 * int(bool(v)) + k + 8
    A = Block(n, k, s, d, j, v)
    B = Block(n, k + 1, s, d, j + 1, v)
    assert A.D - B.D == A.profile.m - 1 + s
    raw = list(A.terms(A.q))
    N = len(raw)
    inc = [vertical(A, {w: 1}, A.q + 1) for w in A.terms(A.q + 1)]
    ri = rank([x.copy() for x in inc])
    ro = rank(vertical(A, {w: 1}, A.q) for w in raw)
    r = N - ri - ro
    assert r >= 0
    images = []
    if need is None:
        need = r
    if need:
        assert 0 < need <= r
        exe = selector(path, B.k, B.extra)
        for w in B.cycles(exe, prefix, need + 2):
            x, bd = B.lift(w, B.q)
            assert not bd
            B.check(x)
            f = project(A, B, w)
            if crosscheck and not images:
                y = B.insertion(x)
                A.check(y)
                assert f == A.project(y)
            assert not vertical(A, f, A.q)
            images.append(f)
    gain = rank(inc + images) - ri
    assert 0 <= gain <= r
    print(n, k, s, d, v, A.q, A.D, N, ri, ro, gain, r - gain, flush=True)
    return r, gain
