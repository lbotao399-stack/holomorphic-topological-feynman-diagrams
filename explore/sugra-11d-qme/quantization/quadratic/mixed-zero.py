"""Leading h=0 cochains after translation and shear reduction."""

from collections import Counter, defaultdict
from functools import cache


def potentials():
    # eta = sum(n-3), k = number of regular potential coefficients.
    out = Counter({(0, 0, 0): 1})
    for n in range(3, 25):
        for i in range(n + 1):
            for (eta, k, w), m in list(out.items()):
                for h in range(1, 24 - k):
                    if eta + h * (n - 3) > 21:
                        break
                    out[eta + h * (n - 3), k + h, w + h * (2 * i - n)] += m
    return out


@cache
def hessian(s):
    # l = number of cubic coefficients removed in the numerator.
    koszul, initial = Counter(), Counter()
    for i in range(2):
        for j in range(2):
            l = i + j
            for a in range(s - l + 1):
                for c in range(s - l - a + 1):
                    w = 2 * (c - a)
                    koszul[l, w + i - j] += (-1) ** l
            for a in range(i, s + 1):
                for c in range(j, s - a + 1):
                    w = 2 * (c - a)
                    initial[l, w + 3 * i - 3 * j] += (-1) ** l
    assert koszul == initial
    return koszul


def blocks(T, delta, forms):
    @cache
    def dim(k, eta, s, w):
        if eta < 0:
            return 0
        assert eta <= 21 and k <= 23
        x = sum(m * forms[eta, k - l, w - v] for (l, v), m in hessian(s).items())
        assert x >= 0
        return x

    out = defaultdict(Counter)
    cap = 2 * T + 4 - 3 * delta // 2
    for r in range(1, (cap + 1) // 2 + 1):
        for s in range(cap + 2 - 2 * r):
            k = r + s - 1 + delta
            eta = cap - 2 * r - s
            w = -r - 3 + delta // 2
            p = r + s + 3
            v = out[p]
            v["all"] += dim(k, eta, s, w)
            v["shear"] += dim(k, eta, s, w) - dim(k, eta, s, w - 4)
            v["incoming"] += dim(k, eta + 1, s, w + 1) - dim(k, eta + 1, s, w - 1)
            for j in range(2, eta // 2 + 2):
                e = eta - 2 * j + 2
                z = w - 2 * j - 2
                v["adjacent"] += dim(k, e, s, z) - dim(k, e, s, z - 2)
    assert all(min(v.values()) >= 0 for v in out.values())
    for v in out.values():
        v["lower"] = max(0, v["shear"] - v["incoming"] - v["adjacent"])
    return out


if __name__ == "__main__":
    forms = potentials()
    print("T delta all shear incoming adjacent pole_bound length_bound")
    for T, delta in [(7, 0), (9, 0), (11, 4)]:
        out = blocks(T, delta, forms)
        keys = "all shear incoming adjacent lower".split()
        totals = [sum(v[k] for v in out.values()) for k in keys]
        print(T, delta, *totals, totals[1] - totals[2] - totals[3])
        print("P:lower", *(f"{p}:{v['lower']}" for p, v in out.items() if v["lower"]))
