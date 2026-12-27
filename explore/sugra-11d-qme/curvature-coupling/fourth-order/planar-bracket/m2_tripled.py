"""Three species on two sheets. Fixed-level rational current and Calogero checks."""

from functools import cache
from itertools import product
from math import prod

from flint import fmpq as Q
from flint import fmpq_mpoly_ctx


def check(a, b, n1, n2, n3, top):
    c = -a - b
    sigma = a * b * c
    base = n1 + n2
    N = base + n3
    h = [a] * n1 + [b] * n2 + [c] * n3
    pos = [2, 7, 15, 29, 37, 52, 81, 90, 94][:N]
    idx = range(N)
    sites = range(base)
    third = tuple(range(base, N))
    level = list(range(1, top + 1)) * 2 + [0]
    ctx = fmpq_mpoly_ctx.get(
        [f"{s}{k}" for s in "AB" for k in range(1, top + 1)] + ["t"]
    )
    v = ctx.gens()
    t = v[-1]
    one = ctx.constant(1)
    zero = ctx.constant(0)
    kappa = Q(-1, a * b), Q(-1, a * c)
    charge = Q(n1, a) + Q(n2, b), Q(n3, c)

    @cache
    def weight(e):
        return sum(i * k for i, k in zip(e, level, strict=True))

    def cut(f, n=top):
        return ctx.from_dict(
            {e: r for e, r in f.to_dict().items() if e[-1] <= 2 and weight(e) <= n}
        )

    def origin(f):
        return f.subs({2 * top: 0})

    def mode(f, sheet, k):
        if k == 0:
            return charge[sheet] * f
        j = top * sheet + abs(k) - 1
        return k * kappa[sheet] * f.derivative(j) if k > 0 else v[j] * f

    def osc(sheet, u):
        return sum(v[top * sheet + j - 1] * u ** (j - 1) for j in range(1, top + 1))

    def make(move):
        # Vary one position to second order. Strip the zeroth value of Phi.
        z = [ctx.constant(val) + int(i == move) * t for i, val in enumerate(pos)]

        def pole(i, j):
            d = pos[i] - pos[j]
            l = int(i == move) - int(j == move)
            return Q(1, d) - t * Q(l, d**2) + t**2 * Q(l * l, d**3)

        creation = {r: cut(a * c * osc(1, z[r]) - a * b * osc(0, z[r])) for r in third}
        singles = {
            r: creation[r]
            - sum(Q(a * b, h[i]) * pole(r, i) for i in sites)
            + sum(a * pole(r, s) for s in third if s != r)
            for r in third
        }

        @cache
        def wick(labels):
            if not labels:
                return one
            r, *tail = labels
            out = singles[r] * wick(tuple(tail))
            for s in tail:
                out += a * a * pole(r, s) ** 2 * wick(tuple(j for j in tail if j != s))
            return cut(out)

        W = wick(third)
        if move < 0:
            # Explicit partial assignments. Do not use the Wick recurrence.
            @cache
            def minor(rows, cols, dressed):
                if not cols:
                    return one
                r = rows[0]
                x = pos[r]
                f = creation[r]
                if dressed:
                    f = f - sum(Q(a * b, h[i]) * pole(r, i) for i in sites)
                return cut(
                    sum(
                        (-1) ** k
                        * (f * x**j + (a * j * x ** (j - 1) if j else 0))
                        * minor(rows[1:], cols[:k] + cols[k + 1 :], dressed)
                        for k, j in enumerate(cols)
                    )
                )

            @cache
            def det(rows, dressed=False):
                vm = prod(pos[j] - pos[i] for i in rows for j in rows if j > i)
                return minor(rows, tuple(range(len(rows))), dressed) / vm

            assert det(third, True) == W
            U = zero
            for assignment in product(range(-1, base), repeat=n3):
                value = prod(
                    Q(-a * b, h[i]) + a * k
                    for i in sites
                    for k in range(assignment.count(i))
                )
                if value:
                    term = (
                        det(
                            tuple(
                                r
                                for i, r in zip(assignment, third, strict=True)
                                if i < 0
                            )
                        )
                        * value
                    )
                    for i, r in zip(assignment, third, strict=True):
                        if i >= 0:
                            term = cut(term * pole(r, i))
                    U = U + term
            assert U == W
            det.cache_clear()
            minor.cache_clear()
        wick.cache_clear()
        # Coherent exponential by the weighted Euler recursion.
        D = [zero]
        for k in range(1, top + 1):
            D.append(
                cut(
                    -v[k - 1] * sum(Q(a * b, h[i]) * z[i] ** k for i in sites)
                    - a * v[top + k - 1] * sum(z[r] ** k for r in third)
                )
            )
        parts = [one]
        for n in range(1, top + 1):
            parts.append(cut(sum(D[j] * parts[n - j] for j in range(1, n + 1)) / n))
        return cut(W * sum(parts))

    state = make(-1)
    assert state
    low = min(weight(e) for e in state.to_dict())
    predicted = (
        max(0, n3 - n2)
        if not n1
        else (max(0, n3 - n2 - n1 * (b // a)) if b % a == 0 and b // a > 0 else 0)
    )
    assert low == predicted
    for n in range(top + 1):
        f = mode(state, 0, n) + mode(state, 1, n)
        assert f == cut(state, top - n) * sum(Q(pos[i] ** n, h[i]) for i in idx)
    # Right differential action, including the two independent pair powers.
    line = zero
    for i in idx:
        drift = Q(0)
        diff = Q(0)
        for j in idx:
            if i == j:
                continue
            d = pos[i] - pos[j]
            if i < j:
                line += Q(2 * sigma, h[i] * h[j] * d**2) * state
            exponent = (
                Q(-a * b, h[i] * h[j])
                if i < base and j < base
                else (Q(-a, c) if i >= base and j >= base else Q(0))
            )
            drift += exponent / d
            diff -= exponent / d**2
        g = make(i)
        assert origin(g) == state
        dg = g.derivative(2 * top)
        line += h[i] * (
            origin(dg.derivative(2 * top))
            + 2 * drift * origin(dg)
            + (diff + drift**2) * state
        )

    # Surface action directly from the two single-sheet Hamiltonians
    # and the ordered mixed term, without the local residue argument.
    src = cut(state, top - 2)
    surface = zero
    for sheet in range(2):
        for k in range(-top, top - 1):
            for j in range(-top, top - 1):
                l = -2 - k - j
                if not -top <= l <= top - 2:
                    continue
                f = src
                for n in sorted((j, k, l), reverse=True):
                    f = mode(f, sheet, n)
                surface += f / (3 * kappa[sheet] ** 2)
        for n in range(1, top):
            surface += sigma * n * mode(mode(src, sheet, n - 1), sheet, -n - 1)
    mix = sum(
        2 * sigma * n * mode(mode(src, 1, n - 1), 0, -n - 1) for n in range(1, top)
    )
    assert surface + mix == line
    reverse = sum(
        2 * sigma * n * mode(mode(src, 0, n - 1), 1, -n - 1) for n in range(1, top)
    )
    assert mix != reverse
    if (n1, n2, n3) == (1, 1, 1):
        x, y, z = pos
        val = state(*([0] * len(v)))
        assert val == Q(a * x + b * y + c * z, (x - z) * (y - z))
    print(
        "sheets",
        a,
        b,
        c,
        "stacks",
        n1,
        n2,
        n3,
        "through level",
        top,
        "first",
        low,
        "terms",
        len(state),
        "opposite order fails",
    )


if __name__ == "__main__":
    assert __debug__
    check(2, 3, 1, 1, 1, 6)
    check(2, 3, 2, 1, 3, 5)
    check(3, -1, 1, 2, 2, 5)
    check(1, 2, 1, 1, 3, 5)
    check(1, 2, 1, 1, 4, 5)
    check(1, 2, 1, 1, 5, 5)
    check(2, 2, 1, 1, 3, 4)
    check(2, 3, 0, 1, 3, 5)
    check(2, 3, 0, 0, 3, 5)
    check(2, 3, 2, 1, 0, 5)
    check(2, 1, 2, 0, 2, 5)
    check(2, 1, 0, 1, 2, 5)
