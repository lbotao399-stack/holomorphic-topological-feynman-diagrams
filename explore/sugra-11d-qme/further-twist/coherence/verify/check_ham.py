"""Direct planar Hamiltonian chain complexes, including translations and linear fields."""

from collections import defaultdict


def words(r):
    slots = [(a, h - a) for h in range(1, r + 5) for a in range(h + 1)]

    def rec(k, w, h, t):
        if not h and not t:
            yield w
        for i in range(k, len(slots)):
            a, b = slots[i]
            c = a + b - 2
            if c > max(0, h):
                break
            yield from rec(i + 1, w + ((a, b),), h - c, t - a + b)

    yield from rec(0, (), r, 0)


def boundary(w):
    out = defaultdict(int)
    for i, (a, b) in enumerate(w):
        for j, (c, d) in enumerate(w[i + 1 :], i + 1):
            v = a * d - b * c
            if not v:
                continue
            z = (a + c - 1, b + d - 1)
            y = w[:i] + w[i + 1 : j] + w[j + 1 :]
            if z == (0, 0) or z in y:
                continue
            k = sum((p + q, p) < (sum(z), z[0]) for p, q in y)
            out[y[:k] + (z,) + y[k:]] += (-1) ** (i + j + k) * v
    return {i: c for i, c in out.items() if c}


def rank(rows, cols, p):
    alg = {}
    for x in cols:
        col = {rows[y]: a % p for y, a in boundary(x).items() if a % p}
        while col:
            k = max(col)
            if k not in alg:
                t = pow(col[k], -1, p)
                alg[k] = {i: t * a % p for i, a in col.items()}
                break
            v = col[k]
            for i, a in alg[k].items():
                u = (col.get(i, 0) - v * a) % p
                if u:
                    col[i] = u
                else:
                    col.pop(i, None)
    return len(alg)


def main():
    for r in (-2, 2, 6):
        C = defaultdict(dict)
        for w in words(r):
            M = C[len(w)]
            assert w not in M
            M[w] = len(M)
        print("weight", r, "chain count", sum(map(len, C.values())), flush=True)
        n = max(C)
        for p in (251, 1009):
            b = [rank(C[k - 1], C[k], p) for k in range(n + 2)]
            h = [len(C[k]) - b[k] - b[k + 1] for k in range(n + 1)]
            print(p, "ranks", b, "homology", h, flush=True)
            if r > 0:
                assert not any(h)
            else:
                assert [(k, i) for k, i in enumerate(h) if i] == [(2, 1), (5, 1)]


if __name__ == "__main__":
    main()
