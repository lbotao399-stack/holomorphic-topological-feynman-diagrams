"""All neutral relative ranks, spins seven and eight, in the abelian charge ratio."""

from collections import defaultdict, Counter
from math import comb
import json
from derivatives import letters, q0, q2, X, Y, Q1, append, lin, accumulate, ZERO
from level_six import code
from derivatives import jet, starting_pair


class Rank:
    def __init__(self, columns):
        self.bad = set()
        self.cols = columns

    def exceptional(self, p):
        if not p.is_constant():
            self.bad.add(tuple(p / p.leading_coefficient()))

    def gauss(self, f=None):
        def normalize(v):
            w = clear(v)
            if not w:
                return {}
            c = next(iter(w.values())).leading_coefficient()
            if c == 1:
                return w
            return {i: p / c for i, p in w.items()}

        def clear(v):
            if f is None:
                g = ZERO
                for p in v.values():
                    g = p.gcd(g)
                    if g.degree() == 0:
                        return v
                if not g:
                    return {}
                self.exceptional(g)
                return {i: p // g for i, p in v.items()}
            return {i: (p % f) for i, p in v.items() if p % f}

        left = [normalize(dict(v)) for v in self.cols]
        rank = 0
        while True:
            left = [v for v in left if v]
            if not left:
                return rank
            nc = Counter(a for v in left for a in v)
            _, _, i, j = min(
                (p.degree(), (len(v) - 1) * (nc[j] - 1), i, j)
                for i, v in enumerate(left)
                for j, p in v.items()
            )
            v = left.pop(i)
            p = v[j]
            if f is None:
                self.exceptional(p)
            else:
                g, c, _ = p.xgcd(f)
                assert g == 1
                v = {k: (a * c) % f for k, a in v.items()}
            for h, w in enumerate(left):
                if j not in w:
                    continue
                q = w[j]
                if f is not None:
                    accumulate(w, v, -q)
                    left[h] = clear(w)
                    continue
                g = p.gcd(q)
                scale = p // g
                x = {i: a * scale for i, a in w.items()}
                accumulate(x, v, -(q // g))
                left[h] = normalize(x)
            rank += 1

    def report(self):
        generic = self.gauss()
        factors = {}
        bad = self.bad
        if len(bad) > 4:
            self.bad = set()
            self.cols.reverse()
            assert self.gauss() == generic
            other = type(ZERO)([1])
            for row in self.bad:
                other *= type(ZERO)(list(row))
            bad = {tuple(other.gcd(type(ZERO)(list(row)))) for row in bad}
        for row in bad:
            p = type(ZERO)(list(row))
            for f, _ in p.factor()[1]:
                f = f / f.leading_coefficient()
                factors[code(f)] = f
        losses = {a: generic - self.gauss(f) for a, f in sorted(factors.items())}
        return [generic, {k: v for k, v in losses.items() if v}, sorted(factors)]


def quotient(m):
    out = {}
    for w, c in q0(m).items():
        assert w[0][0] == "c" and w[0][2] > 0
        d = w[0][2] - 1
        for i in (0, 1):
            for j in range(d + 1):
                append(out, (X(i, j), Y(i, d - j)) + w[1:], c * Q1[i] * comb(d, j))
    return out


def replay(J):
    sec = letters(J)
    K = defaultdict(list)
    for (r, k), mon in sec.items():
        for m in mon:
            if all(w[0][0] in "ps" for w in m):
                K[r].append(m)
    ranks = {}
    factors = set()

    def record(name, columns):
        result = Rank(columns).report()
        ranks[name] = result
        factors.update(result[1])

    for r, ms in sorted(K.items()):
        for m in ms:
            assert not lin(quotient, quotient(m))
        record(f"K{r}", [quotient(m) for m in ms])
    for (r, k), ms in sorted(sec.items()):
        for m in ms:
            assert not lin(q0, q0(m))
            test = lin(q0, q2(m))
            accumulate(test, lin(q2, q0(m)))
            assert not test
        record(f"D{r}{k}", [q0(m) for m in ms])
        if k >= 2:
            record(
                f"T{r}{k}",
                [q0(m) | q2(m) for m in ms] + [q0(m) for m in sec.get((r, k - 2), [])],
            )
        if k >= 4:
            record(
                f"S{r}{k}",
                [q0(m) | lin(q2, q2(m)) for m in ms]
                + [q0(m) for m in sec.get((r + 1, k - 4), [])],
            )
    source, target = starting_pair()
    for _ in range(J - 6):
        source, target = lin(jet, source), lin(jet, target)
    assert not lin(q0, source)
    assert set(target) <= set(sec[3, 0]) and target
    record("X", [q0(m) for m in sec[1, 4]] + [source])
    record("L", [q0(m) for m in sec[2, 2]] + [lin(q2, source)])
    assert factors == {"0,1", "-1,1", "1,1", "1,0,1"}

    def at(f):
        def rank(name):
            r, d, _ = ranks.get(name, (0, {}, []))
            return r - d.get(f, 0)

        def d(r, k):
            return rank(f"D{r}{k}")

        def t(r, k):
            if k < 2 or (r, k) not in sec:
                return 0
            return rank(f"T{r}{k}") - d(r, k) - d(r, k - 2)

        def kappa(r):
            return rank(f"K{r}")

        h = {}
        e = {}
        arrows = {}
        for (r, k), ms in sorted(sec.items()):
            h[r, k] = len(ms) - d(r, k) - d(r - 1, k)
            e[r, k] = h[r, k] - t(r, k) - t(r - 1, k + 2)
            assert min(h[r, k], e[r, k], t(r, k)) >= 0
            if t(r, k):
                arrows[f"{r},{k}"] = t(r, k)
            if k >= 4:
                assert rank(f"S{r}{k}") == d(r, k) + d(r + 1, k - 4)
        top = max(r for r, k in sec)

        def series(a):
            return [sum(n for (j, k), n in a.items() if j == r) for r in range(top + 1)]

        cl = [len(K.get(r, [])) - kappa(r) - kappa(r - 1) for r in range(top + 1)]
        high = {f"{r},{k}": n for (r, k), n in e.items() if k >= 4 and n}
        third = series(e)
        if f == "0,1":
            assert all(
                k < 4
                or not e[r, k]
                or not any(e.get((r + 1, b), 0) for b in range(k - 3))
                for r, k in e
            )
            assert cl == third
            lower, upper = 0, 0
        else:
            assert rank("X") == 1 + d(1, 4) and rank("L") == d(2, 2)
            assert t(1, 6) == t(2, 2) == 0 and h[3, 0] == len(sec[3, 0])
            assert all(
                not e[r, k] or r in (1, 2, 3) and (k < 4 or r >= 2) for r, k in e
            )
            diff = [j - u for j, u in zip(third, cl)]
            assert diff == [0, 0, diff[2], diff[2], 0, 0]
            rooms = sum(n for (r, k), n in e.items() if r == 2 and k >= 4)
            if f == "generic":
                assert rooms == 1 and diff[2] == 1
                lower, upper = 0, 0  # nonzero fourth arrow
            else:
                lower, upper = diff[2] - rooms + 1, diff[2]
                assert lower > 0
        return dict(
            factor=f,
            H=series(h),
            d2=arrows,
            E3=third,
            high=high,
            K=cl,
            defect_bounds=[lower, upper],
        )

    cases = [at(f) for f in ["generic"] + sorted(factors)]
    # The two-loop matrices do not see this additional zero of the fourth arrow.
    cyclo = dict(cases[0])
    cyclo.update(factor="1,-1,1", defect_bounds=[1, 1])
    cases.append(cyclo)
    return dict(
        J=J,
        cases=cases,
        ranks=ranks,
        dimensions={f"{r},{k}": len(m) for (r, k), m in sorted(sec.items())},
        quotient_dimensions=[len(K[j]) for j in range(max(K) + 1)],
    )


if __name__ == "__main__":
    print(json.dumps([replay(j) for j in (7, 8)], indent=2))
