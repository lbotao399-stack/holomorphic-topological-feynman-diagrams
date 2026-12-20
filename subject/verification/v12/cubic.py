"""Cubic contractions in the ordered bracket. No imported graph routines."""

from collections import Counter
from itertools import combinations_with_replacement, permutations, product
from math import factorial

from bv import derivative, inversions, sign


def wick():
    trials = 0
    for d in range(1, 16, 2):
        for lengths in combinations_with_replacement(range(1, d + 1), 3):
            if sum(lengths) != 2 * d + 1:
                continue
            junction1, junction2, inputs, operators = [], [], [], []
            for k, length in enumerate(lengths):
                junction1.append((k, 0, "tail"))
                junction2.append((k, length - 1, "head"))
                for j in range(length):
                    operators.extend(((k, j, "tail"), (k, j, "head")))
                    if j + 1 < length:
                        inputs.extend(
                            ((k, j, "head"), (k, j, "leg"), (k, j + 1, "tail"))
                        )
            inputs += junction1 + junction2
            coefficient, rest = derivative(inputs, operators, {v: 1 for v in inputs})
            assert coefficient == 1 and rest == [v for v in inputs if v[-1] == "leg"]
            aut = 2
            for amount in Counter(lengths).values():
                aut *= factorial(amount)
            # Multiplicity of the two internal junction orders, divided by path symmetries.
            assert (factorial(2 * d) * factorial(2 * d + 1)) % aut == 0
            trials += 1
    print("ordinary odd cubic at D=1,3,...,15: positive ordered sign", trials)


def adjoint(path, letter):
    # Noncommuting letters 0..3 are external, negative letters mark the dual pairs.
    terms = {(letter,): 1}
    for x in reversed(path):
        terms = {
            k: v for w, c in terms.items() for k, v in (((x,) + w, c), (w + (x,), -c))
        }
    return terms


def join(traces, token):
    first, second = [i for i, word in enumerate(traces) for x in word if x == token]
    if first == second:
        w = traces.pop(first)
        start, end = [i for i, x in enumerate(w) if x == token]
        traces += [w[start + 1 : end], w[end + 1 :] + w[:start]]
    else:
        v = traces.pop(second)
        u = traces.pop(first)
        i, j = u.index(token), v.index(token)
        traces.append(u[i + 1 :] + u[:i] + v[j + 1 :] + v[:j])


def color(paths):
    """Contract the two ordered commutator tensors over the trace metric."""
    words = [adjoint(path, -1 - i) for i, path in enumerate(paths)]
    result = Counter()
    for a, b, c in product(*words):
        coeff = words[0][a] * words[1][b] * words[2][c]
        for x, y in product((0, 1), repeat=2):
            traces = [((-1, -2, -3), (-1, -3, -2))[x], (a + b + c, a + c + b)[y]]
            for key in (-1, -2, -3):
                join(traces, key)
            if any(len(w) == 1 for w in traces):
                continue
            key = tuple(
                sorted(
                    "".join(map(str, min(w[i:] + w[:i] for i in range(len(w)))))
                    if w
                    else "N"
                    for w in traces
                )
            )
            result[key] += sign(x + y) * coeff
    return {k: v for k, v in result.items() if v}


def compare():
    words = ["0" + "".join(t) for t in permutations("123")]
    for paths, entries, extra in (
        (
            ((), (0, 1), (2, 3)),
            (2, 2, -4, 2, -4, 2),
            {("0132", "N", "N"): 1, ("0231", "N", "N"): 1, ("01", "23", "N"): 6},
        ),
        (
            ((0,), (1,), (2, 3)),
            (-2, -2, 4, -2, 4, -2),
            {("01", "23", "N"): -4, ("02", "13", "N"): 2, ("03", "12", "N"): 2},
        ),
    ):
        # Independent target from Paper II, eq:complete-theta-colors.
        predicted = {(k,): v for k, v in zip(words, entries)} | extra
        actual = color(paths)
        assert actual == {k: -v for k, v in predicted.items()}
        print(
            f"paths {tuple(len(p) + 1 for p in paths)}: f=-W, {len(actual)} trace coefficients"
        )


def alt(a, b, c):
    p = ((1, 0), (0, 1), (-1, 0), (0, -1))

    def area(i, j):
        return p[i][0] * p[j][1] - p[i][1] * p[j][0]

    return sum(
        sign(inversions(order))
        * area(i, j)
        * area(k, l)
        * a[i // 2]
        * b[j // 2]
        * c[k // 2]
        * c[l // 2]
        for order in permutations(range(4))
        for i, j, k, l in [order]
    )


def cartan():
    checked = positive = 0
    for a, b in product(product(range(-2, 3), repeat=2), repeat=2):
        c = tuple(-i - j for i, j in zip(a, b))
        area2 = (a[0] * b[1] - a[1] * b[0]) ** 2
        assert (alt(b, b, c), alt(a, b, c)) == (4 * area2, -4 * area2)
        checked += 1
        positive += area2 != 0
    print(f"ordered root triples: {checked} alternating tests, {positive} nonzero")
    # sl3 with trace metric. Direct matrix-unit multiplication.
    x, y = (1, -1, 0), (0, 1, -1)
    roots = list(permutations(range(3), 2))

    def trace(i, j, k):
        return int(i[1] == j[0] and j[1] == k[0] and k[1] == i[0])

    def junction(i, j, k):
        return trace(i, j, k) - trace(i, k, j)

    value = triples = 0
    for i, j, k in product(roots, repeat=3):
        coeff = junction(i, j, k) * junction(i[::-1], j[::-1], k[::-1])
        if not coeff:
            continue
        triples += 1
        a, b, c = [(x[u] - x[v], y[u] - y[v]) for u, v in (i, j, k)]
        value += coeff * (2 * alt(a, b, c) - 3 * alt(b, b, c))
    assert triples == 12 and value == 240 * 9
    print(
        f"sl3 Cartan test: {triples} nonzero junctions, omega2/(pi N2^(1))={value // 240}"
    )


if __name__ == "__main__":
    wick()
    compare()
    cartan()
