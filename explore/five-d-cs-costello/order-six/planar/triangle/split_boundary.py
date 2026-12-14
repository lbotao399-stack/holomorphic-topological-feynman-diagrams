"""Differentiate the proposed projective primitive and compare the integrated split form."""

from itertools import permutations
from math import prod
import json
from flint import fmpq_series as Jet
from split_tail import setup, Q, add, scale, ratio, det, chord, sign


def test(h, mode, offset):
    disk, Y, w, dw = setup(h)
    adj = {t[(t.index(3) + 1) % 3]: t[(t.index(3) + 2) % 3] for t in disk if 3 in t}
    I = [0]
    while adj[I[-1]] != 0:
        I.append(adj[I[-1]])
    rows = list(range(4, h + 2))
    n = {i: 0 if i < 3 else 1 + 2 * int(i == 4 and mode > 0) for i in I}
    N = sum(n.values())
    power = N // 2 + 2

    def forms(weights):
        T = sum(weights[e] for e in weights if 3 in e)
        dT = add(*(dw[e] for e in weights if 3 in e))
        tau = ratio(T, dT)
        p = {i: weights[chord((3, i))] / T for i in I}
        b = {
            i: add(ratio(weights[chord((3, i))], dw[chord((3, i))]), scale(-1, tau))
            for i in I
        }
        area = 0
        da = scale(0, tau)
        for k, i in enumerate(I):
            for j in I[k + 1 :]:
                z = (
                    p[i]
                    * p[j]
                    * det(add(Y[i], scale(-1, Y[3])), add(Y[j], scale(-1, Y[3])))
                )
                area += z
                da = add(da, scale(z, add(b[i], b[j])))
        R = []
        # Square of the positive monomial stripped from the forms.
        F2 = prod(p[i] ** n[i] for i in rows)
        for i in rows:
            support = {(3, i): n[i]}
            if mode == 2 and i in (4, 5):
                support[4, 5] = 2
            m = Q(i) + sum(t for e, t in weights.items() if i in e)
            dm = add(*(v for e, v in dw.items() if i in e))
            R.append(
                scale(
                    Q(1, 2),
                    add(
                        scale(-sum(support.values()), ratio(m, dm)),
                        *(
                            scale(k, ratio(weights[e], dw[e]))
                            for e, k in support.items()
                        )
                    ),
                )
            )
            F2 *= prod((weights[e] / m) ** k for e, k in support.items())
        return T / (T + offset), tau, area, da, b, R, F2

    r, tau, a, da, b, R, _ = forms(w)
    # Original split integrand, in d log g last, divided by l^2.
    dg = [Q(0)] * (h - 1) + [Q(1)]
    B = {i: add(b[i], tau, scale(-1, dg)) for i in I}
    dA = add(da, scale(2 * a, add(tau, scale(-1, dg))))

    def polynomial(l):
        dc = scale(-l * (1 / r - 1), dg)
        dl = scale(l, add(tau, scale(-1, dg)))
        S = scale(
            Q(1, 2), add(scale(-1, dc), scale(-1, dl), *(scale(n[i], B[i]) for i in I))
        )
        out = det(S, add(scale(a, dc), scale(N - l, dA)), *R) / 2
        for j, i in enumerate(rows):
            tmp = R[:]
            tmp[j] = dA
            out += Q(n[i], 4) * (det(dA, B[i], *R) + det(S, B[i], *tmp))
        return out

    c0, c1, c2, c3 = map(polynomial, range(4))
    c2 = (c2 - 2 * c1 + c0) / 2
    c1 -= c0 + c2
    assert c3 == c0 + 3 * c1 + 9 * c2
    avg = c0 + 2 * power * r * c1 + 4 * power * (power + 1) * r * r * c2

    derivative = Q(0)
    for slot in range(h - 1):
        weights = {e: Jet([w[e], v[slot]], prec=2) for e, v in dw.items()}
        r0, _, a0, y0, b0, R0, F2 = forms(weights)

        def minor(L):
            indices = [i for i in range(h - 1) if i != slot]
            return sum(
                sign(f) * prod(row[j] for row, j in zip(L, f, strict=True))
                for f in permutations(indices)
            )

        form = (6 - 3 * power * (1 - r0)) * a0 * minor(R0)
        for j, i in enumerate(rows):
            temp = R0[:]
            temp[j] = add(scale(2 * a0, b0[i]), scale(-1, y0))
            form += Q(n[i], 4) * minor(temp)
        F2 *= r0 ** (2 * power)
        derivative += (-1) ** slot * (form[1] + form[0] * F2[1] / (2 * F2[0]))
    assert avg == derivative and avg
    return str(avg)


if __name__ == "__main__":
    print(
        json.dumps(
            {
                h: [
                    [test(h, m, d) for d in (1, 4, 17)]
                    for m in range(1 if h == 2 else 3)
                ]
                for h in (2, 4, 6)
            },
            indent=2,
        )
    )
