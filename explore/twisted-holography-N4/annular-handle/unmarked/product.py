"""Exact spin, signs, cuts and color for the extremal product in product.md."""

import json
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product
from math import factorial, prod


def sign(word):
    return (-1) ** sum(x > y for i, x in enumerate(word) for y in word[i+1:])


def wick(n):
    """Act from the last pair through the first, differentiating odd letters."""
    count = 0
    for order in permutations(range(n)):
        odd = [("c", j) for j in range(n)]
        odd = [v for j in range(n) for v in (odd[j], ("b", j))]
        odd += [("p", j) for j in order]
        result = 1
        for j in reversed(range(n)):
            for hit in [("p", j), ("b", j)]:
                pos = odd.index(hit)
                result *= (-1) ** pos
                odd.pop(pos)
        assert result == (-1) ** n * sign(order)
        assert odd == [("c", j) for j in range(n)]
        count += 1
    return count


def det(rows):
    rows = [row[:] for row in rows]
    ans = Q(1)
    for i in range(len(rows)):
        k = next(k for k in range(i, len(rows)) if rows[k][i])
        if k != i:
            ans *= -1
            rows[k], rows[i] = rows[i], rows[k]
        ans *= rows[i][i]
        for r in rows[i+1:]:
            ratio = r[i] / rows[i][i]
            for j, entry in enumerate(rows[i]):
                r[j] -= ratio * entry
    return ans


def times(n):
    """Compute all 2n+1 oriented time minors before changing coordinates."""
    # End A, end B, ... , marked.
    t = [Q(2*i+1, 3*i+2) for i in range(2*n+1)]
    R = [t[2*i] + t[2*i+1] for i in range(n)]
    r = [t[2*i+1]/R[i] for i in range(n)]
    u = [1/s for s in R + t[-1:]]
    a = [s/sum(u) for s in u]
    p = [(Q(j*j+1), Q(j-2)) for j in range(n)]
    load = [w + sum(r[j]*p[j][d] for j in range(n)) for d, w in enumerate((2, 7))]
    current = []
    chart = []
    for h in range(len(t)):
        dR = [Q(h//2 == i) for i in range(n)]
        dr = [(Q(h == 2*i+1)-r[i]*dR[i])/R[i] for i in range(n)]
        du = [-v*w*w for v, w in zip(dR+[Q(h == 2*n)], u)]
        da = [(v-z*sum(du))/sum(u) for v, z in zip(du, a)]
        dload = [sum(p[j][d]*dr[j] for j in range(n)) for d in range(2)]
        current.append([da[i]*load[d]+a[i]*dload[d]-dr[i]*p[i][d]
                        for i in range(n) for d in range(2)])
        chart.append([v for i in range(n) for v in (da[i], dr[i])])
    value = a[-1] * prod(x*load[1]-y*load[0] for x, y in p)
    assert value
    for h in range(len(t)):
        j = det(chart[:h]+chart[h+1:])
        assert j*(-1)**(h+n) > 0
        assert det(current[:h]+current[h+1:]) == j*value
    # Integral of 1-sum(a_i) over the n-simplex.
    volume = Q(1, factorial(n)) - Q(n, factorial(n+1))
    assert volume == Q(1, factorial(n+1))
    return len(t), str(volume)


def contract(words, j):
    i = next(i for i, w in enumerate(words) if j in w)
    u = words.pop(i)
    k = u.index(j)
    u = u[k+1:]+u[:k]
    if j in u:
        k = u.index(j)
        words.extend([u[k+1:], u[:k]])
    else:
        i = next(i for i, w in enumerate(words) if j in w)
        v = words.pop(i)
        k = v.index(j)
        words.append(u + v[k+1:] + v[:k])


def rims(n):
    # j is the t_j in the dual contraction, j+n its odd output, Y=2n, Z=2n+1.
    y, z = 2*n, 2*n+1
    C = Counter()
    nterms = 0
    for seq in permutations(range(n)):
        for flips in product((1, -1), repeat=n):
            u = [v for i in seq for v in (i, i+n)[::flips[i]]] + [y]
            words = [u, list(range(n))+[z]]
            for j in range(n):
                contract(words, j)
            if words.count([]) != len(words)-1:
                continue
            b = len(words)-1
            assert 2*b <= n and (n-1-b) % 2 == 0
            w = next(w for w in words if w)
            h = w.index(y)
            w = w[h:] + w[:h]
            C[b, w.index(z)-1] += sign([v for v in w if v < y])*prod(flips)
            nterms += 1
    return {b: [C[b, k] for k in range(n+1)] for b in range(n-1, -1, -2)}, nterms


def literal(N, k):
    """Matrix units. Sum both assignments with all dual labels on the second trace."""
    # Y=E_01; Z=E_{k+1,k+2 mod 6}; other four consecutive letters are odd.
    pos = k+1
    labels = tuple((i, (i+1) % 6) for i in range(1, 6) if i != pos)
    ans = 0
    for v in product(range(N), repeat=3):
        chain = ((pos+1) % 6,) + v + (pos,)
        for perm in permutations(labels):
            ops = []
            for (j, i), (a, b) in zip(zip(chain, chain[1:]), perm):
                # [E_ij,E_ab]
                ops.append(([(i, b, 1)] if j == a else [])
                           + ([(a, j, -1)] if b == i else []))
            if not all(ops):
                continue
            for entries in product(*ops):
                coeff = prod(x[2] for x in entries)*sign(perm)
                for w in permutations(entries):
                    if w[0][0] == 1 and w[-1][1] == 0 and all(
                            x[1] == y[0] for x, y in zip(w, w[1:])):
                        ans += coeff
    return ans


def main():
    out = {"orders": {}, "matrix_units": {}}
    for n in range(1, 7):
        r, terms = rims(n)
        cuts, simplex = times(n)
        out["orders"][n] = dict(cuts=cuts, simplex=simplex, wick=wick(n),
                                 orientations=2**n*factorial(n),
                                 one_nonempty=terms, coefficients_by_empty=r)
    r = out["orders"][4]["coefficients_by_empty"]
    for N in (6, 7, 9):
        row = [literal(N, k) for k in range(5)]
        assert row == [N*r[1][k]+N**3*r[3][k] for k in range(5)]
        out["matrix_units"][N] = row
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
