"""Count the invariant coefficients after the two Hessian residues."""

from collections import Counter, defaultdict


def forms(cap):
    # Effective weight, excess, half torus weight.
    out = Counter({(0, 0, 0): 1})
    for n in range(3, (cap + 4) // 2 + 1):
        for i in range(n + 1):
            a, b, c = 2 * n - 6, 2 * n - 4, 4 * i - 2 * n - 1
            for (x, y, z), v in list(out.items()):
                for j in range(1, (cap - y) // b + 1):
                    out[x + j * a, y + j * b, z + j * c] += v
    return out


def gauge_letters(cap):
    for r in range(cap + 1):
        for p in range(cap + 1):
            if (r == 0 and p < 3) or (r > 0 and p + 2 * r < 4):
                continue
            a, b, c = 4 * p + 6 * r - 13, 2 * p + 4 * r - 7, r - p
            if a <= cap:
                yield a, b, c
    for j in range(cap + 1):
        for ell in range(cap + 1):
            if (j, ell) != (0, 0):
                a, b, c = 6 * j + 2 * ell - 5, 4 * j + 2 * ell - 3, j + 2 * ell + 2
                if a <= cap:
                    yield a, b, c


def gauges(cap):
    slots = list(gauge_letters(cap))
    one = Counter(slots)
    two = Counter()
    for i, (a, b, c) in enumerate(slots):
        for x, y, z in slots[:i]:
            if a + x <= cap - 3:
                two[a + x, b + y, c + z] += 1
    return [Counter({(0, 0, 0): 1}), one, two]


def hessian(cap):
    # Derived from the two forbidden leading products. Compare the
    # numerator obtained from the two actual linear relations.
    normal, koszul = Counter(), Counter()
    for k in range(cap // 2 + 1):
        for i in range(k + 1):
            for j in range(k - i + 1):
                ell = k - i - j
                m = -3 * i + j + 5 * ell
                for u in range(2):
                    for v in range(2):
                        sign = (-1) ** (u + v)
                        normal[2 * k + 6, 2 * (u + v), m + 3 + 5 * u - 7 * v] += (
                            sign if i >= u and ell >= v else 0
                        )
                        koszul[
                            2 * (k + u + v) + 6, 2 * (u + v), m + 3 + 2 * u - 2 * v
                        ] += sign
    assert all(
        normal[x] == koszul[x] for x in normal.keys() | koszul.keys() if x[0] <= cap
    )
    return {key: v for key, v in normal.items() if v and key[0] <= cap}


def run(T, k, forms, gauge, hess):
    d = T + 5 + k
    E, e = 7 * T - 3 * (d - 11), 5 * T - (d - 11)
    # Remove the y,t translations, (-10,-6,0).
    E, e = E + 10, e + 6
    # f and gamma both have at least a simple pole.
    tail = defaultdict(Counter)
    for (a, b, c), value in hess.items():
        for u in range(1, (E + 4 - a - 4) // 6 + 1):
            for r in range(1, (E + 4 - a - 6 * u) // 4 + 1):
                tail[u][a + 6 * u + 4 * r, b + 2 * (r + u), c + 3 * r] += value
    ans = Counter()
    for u, targets in tail.items():
        for (a, b, c), v in targets.items():
            for (x, y, z), w in gauge[k - 2].items():
                if a + x <= E and b + y <= e:
                    ans[u] += v * w * forms[E - a - x, e - b - y, -c - z]
    assert all(n >= 0 for n in ans.values())
    print(T, k, d, sum(ans.values()), ans[1] + ans[2], sorted((+ans).items()))


if __name__ == "__main__":
    cap = 64
    F = forms(cap)
    G = gauges(cap)
    H = hessian(cap)
    for T in (7, 9, 11):
        for k in (2, 3, 4):
            run(T, k, F, G, H)
