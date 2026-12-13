"""Solve all five contacts directly in the defining trace algebra."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, permutations, product
from math import factorial, prod
from pathlib import Path
from flint import fmpq as Q, fmpq_mat as Matrix, fmpq_mpoly_ctx
import json

ROOT = Path(__file__).resolve().parents[2]
GAUGE = ROOT / "explore/twistor-type-i/twistor/gauge"
CTX = fmpq_mpoly_ctx.get(tuple("abcr") + tuple("h" + str(i) for i in range(6)))
a, b, c, rank, *h = CTX.gens()
e = (a, b, c)
ORDERS = tuple(permutations(range(4)))
BASIS = ((1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, -1, -1))
ZERO = CTX.constant(0)


def require(ok, key):
    if not ok:
        raise ArithmeticError(key)


def sign(p):
    return (-1) ** sum(i > j for i, j in combinations(p, 2))


def add(*vectors):
    return tuple(map(sum, zip(*vectors)))


def scale(n, x):
    return tuple(n * t for t in x)


def det(x, y, z):
    return sum(sign(p) * x[p[0]] * y[p[1]] * z[p[2]] for p in permutations(range(3)))


def restored(P, powers):
    total = ZERO
    for key, coef in P.terms():
        u, v, w, r, *exponents = map(int, key)
        require(sum(exponents) <= 2 and u + v + w <= 2, "normal degree")
        for k, t in enumerate(exponents):
            if t:
                coef *= prod(powers[k] - j for j in range(t))
        total += coef * a**u * b**v * c**w * rank**r
    return total


def waves(order, count):
    return [add(BASIS[j], scale(-sum(h[:count]) if j == 3 else 0, e)) for j in order]


def theta_edges(code):
    paths = []
    slots = iter(range(1, 5))
    edges = []
    for k in map(int, code):
        p = [0] + [next(slots) for _ in range(k - 1)] + [5]
        edges.extend(zip(p, p[1:]))
        paths.append(p[1:-1])
    return edges, paths


def schedule(paths):
    # Orientation of projective time coordinates w0,w1,s1,s2,s3,s4.
    jac = []
    for i, path in enumerate(paths):
        # Evaluate at w0=w1=w2=1/3, equally spaced site fractions.
        n = len(path) + 1
        for k in range(n):
            gradient = [-Q(9, n) * (int(i == j) - int(i == 2)) for j in range(2)]
            before, after = ([0] + path + [0])[k : k + 2]
            gradient.extend(3 * (int(before == j) - int(after == j)) for j in range(1, 5))
            jac.append([Q(3, n), *gradient])
    vol = Matrix(jac).det()
    require(vol, "Jacobian")
    return 1 if vol > 0 else -1


@cache
def expansion(code):
    """Products of source determinants integrated by all ordered path and share moments."""
    edges, paths = theta_edges(code)
    B = [[int(a == i) - int(b == i) for a, b in edges] for i in range(5)]
    C = [
        [int(i == j) - int(j == 2) for j, p in enumerate(paths) for _ in range(1 + len(p))]
        for i in range(2)
    ]
    orientation_matrix = Matrix(B + C).det()
    require(orientation_matrix, "Cycle basis")
    basis = 1 if orientation_matrix > 0 else -1
    orientation = -basis * schedule(paths)
    path_of = {v: i for i, p in enumerate(paths) for v in p}

    def fraction_moment(t, u):
        z = Q(1)
        for path in paths:
            degree = 0
            for label in reversed(path):
                degree += 1 + (label == t) + (label == u)
                z /= degree
        return z

    out = []
    for I in combinations(range(1, 5), 2):
        J = tuple(t for t in range(1, 5) if t not in I)
        # Split the two current triples. There are two crossings in moving dw_1.
        z = Q(0)
        for mask in range(16):
            x = y = 0
            value = orientation * sign(I + J)
            for pos, label in enumerate(I + J):
                if mask >> pos & 1:
                    x += pos < 2
                    y += pos >= 2
                elif path_of[label] != pos // 2:
                    value = 0
                else:
                    value = -value
            z += value * Q(factorial(x) * factorial(y), factorial(x + y + 2))
        if z:
            for t, u in product(range(5), repeat=2):
                if t not in I and u not in J:
                    out.append(((t, *I), (u, *J), z * fraction_moment(t, u)))
    return out


def theta(order, code):
    sources = [scale(h[0], e)]
    sources.extend(add(p, scale(h[j], e)) for j, p in enumerate(waves(order, 6), 1))

    def minor(I):
        return det(*(sources[j] for j in I))

    value = sum(q * minor(I) * minor(J) for I, J, q in expansion(code))
    return restored(value, (1,) * 6)


def box(order):
    physical = waves(order, 4)
    A, B, C, D = [add(x, scale(h[i], e)) for i, x in enumerate(physical)]
    require(not any(add(A, B, C, D)), "Box balance")
    # Current on 0 -> 1 at each vertex of the normalized time simplex.
    end = [(0, 0, 0), scale(-1, B), scale(-1, add(B, C)), A]
    incoming = add(scale(-1, A), scale(-1, physical[0]))
    outgoing = add(scale(-1, B), scale(-1, physical[1]))
    v = ZERO
    for i, j, k in product(range(4), repeat=3):
        moment = Q(prod(factorial(n) for n in Counter((i, j, k)).values()), factorial(6))
        v += moment * det(add(incoming, end[i]), add(outgoing, scale(-1, end[j])), end[k])
    return restored(-det(A, B, C) * v, (2, 2, 1, 1))


def trees(order):
    p, q, r, s = waves(order, 2)
    y = add(p, q, scale(h[0], e))
    corrected = det(e, scale(-1, y), p)
    ordinary = add(s, scale(-1, r))
    disk = corrected * det(e, ordinary, y)
    return restored(disk, (2, 2)), restored(det(e, p, q) ** 2, (3, 1))


def canonical(words):
    return tuple(sorted(min(z[j:] + z[:j] for z in (w, w[::-1]) for j in range(len(w))) for w in words))


@cache
def trace_column(code):
    """Expand every inverse metric as two index identifications and read closed traces."""
    hubs = code in ("133", "223")
    if hubs:
        edges, _ = theta_edges(code)
        external = [1, 2, 3, 4]
    elif code == "box":
        edges = [(0, 1), (1, 2), (2, 3), (3, 0)]
        external = [0, 1, 2, 3]
    else:
        edges = [(0, 1)]
        external = [0, 0, 1, 1]
    closed = {4, 5} if code in ("box", "disk") else set()
    order = []
    links = {}
    factor = Q(1)
    count = 0
    for v in range(len(edges) + 1 - (2 if hubs else int(code == "box"))):
        slots = [i for i, x in enumerate(external) if x == v]
        slots.extend(4 + 2 * j + edge.index(v) for j, edge in enumerate(edges) if v in edge)
        require(len(slots) == 3, "vertex order")
        order.extend(sorted(slots, key=lambda i: i not in closed))
        word = [i for i in slots if i not in closed]
        if len(word) == 3:
            factor *= 2
        for j, label in enumerate(word):
            links[label] = (count + j, count + (j + 1) % len(word))
        count += len(word)
    # Each unoriented line can be joined in both ways by the inverse trace metric.
    internal = [4 + 2 * j for j in range(len(edges)) if 4 + 2 * j not in closed]
    factor *= Q(sign(order) * (-1 if hubs else 1), 2 ** len(internal))
    heat = 2 ** (2 if hubs else int(code == "box"))
    choices = dict(box=4, gauge=2, disk=2).get(code, 1)
    divisor = 4 if hubs else 8
    coupling = dict(box=Q(1, 4), disk=Q(1, 4)).get(code, 1)
    factor *= Q(heat * choices, divisor) * coupling
    output = defaultdict(lambda: ZERO)
    for choices in product((0, 1), repeat=len(internal)):
        graph = defaultdict(list)

        def connect(i, j, k=None):
            graph[i].append((j, k, 1))
            graph[j].append((i, k, 1 if k is None else -1))

        for i in range(4):
            connect(*links[i], i)
        scalar = factor
        for u, t in zip(internal, choices):
            x, y = links[u]
            a1, b1 = links[u + 1]
            if t:
                scalar = -scalar
                a1, b1 = b1, a1
            connect(x, b1)
            connect(y, a1)
        words = []
        loops = 0
        for start in range(count):
            if not graph[start]:
                continue
            v = start
            word = []
            while graph[v]:
                j, label, sign1 = graph[v].pop()
                if label is not None:
                    scalar *= sign1
                    word.append(label)
                graph[j].remove((v, label, 1 if label is None else -sign1))
                v = j
            if v != start:
                raise ArithmeticError("Open trace")
            if word:
                words.append(tuple(word))
            else:
                loops += 1
        if any(len(w) == 1 for w in words):
            continue
        output[canonical(words)] += scalar * rank**loops
    return {k: v for k, v in output.items() if v}


def total():
    tensor = defaultdict(lambda: [ZERO] * 5)
    for order in ORDERS:
        columns = (theta(order, "133"), theta(order, "223"), box(order), *trees(order))
        for k, code in enumerate(("133", "223", "box", "disk", "gauge")):
            for words, r in trace_column(code).items():
                key = canonical(tuple(tuple(order[j] for j in w) for w in words))
                tensor[key][k] += sign(order) * r * columns[k]
    return tensor


def trace_word(word, colors):
    def generator(i, j):
        return Matrix(
            [[int(a == i and b == j) - int(a == j and b == i) for b in range(8)] for a in range(8)]
        )

    M = prod(generator(*colors[i]) for i in word)
    return sum(M[k, k] for k in range(8))


def evaluate(poly, normal):
    return poly(*normal, 8, *([0] * 6))


def verify():
    tensor = total()
    require(len(tensor) == 6, "Trace coverage")
    coefficients = {}
    for words, (first, second, loop, disk, gauge) in sorted(tensor.items()):
        require(
            864 * first == -108 * (rank - 4) * disk + (4 * rank**2 - 43 * rank + 232) * gauge, "133"
        )
        require(32 * second == -4 * (rank - 4) * disk - (rank - 8) * gauge, "223")
        require(3 * loop == -gauge, "box")
        residual = first + second + loop + disk + Q(1, 6) * gauge
        require(432 * residual == (rank - 8) * (-108 * disk + (2 * rank - 19) * gauge), "residual")
        key = " ".join("".join(map(str, w)) for w in words)
        coefficients[key] = dict(disk=str(disk), gauge=str(gauge), residual=str(residual))
    ref = json.loads((GAUGE / "gauge.json").read_text())
    tests = 0
    for code in ("133", "223"):
        for anchor in range(4):
            order = list(range(3))
            order.insert(anchor, 3)
            poly = theta(order, code)
            for row in ref["probes"]:
                require(str(evaluate(poly, row["normal"])) == row["theta_" + code][anchor], "probe")
                tests += 1
    ratios = set()
    for row in ref["nonzero"]:
        out = [Q(0)] * 5
        for words, entries in tensor.items():
            factor = prod(trace_word(w, row["colors"]) for w in words)
            for k, x in enumerate(entries):
                out[k] += factor * evaluate(x, row["normal"])
        require(list(map(str, out)) == row["terms"], "color probe")
        if out[-1]:
            ratios.add(-sum(out[:-1]) / out[-1])
    require(ratios == {Q(1, 6)}, "Uniqueness")
    return dict(
        theta_moments={name: len(expansion(name)) for name in ("133", "223")},
        contact_checks=tests,
        nonzero_terms=len(ref["nonzero"]),
        trace_tensors=coefficients,
        gauge_coefficient_in_N2_units=str(ratios.pop()),
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
