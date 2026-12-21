"""Compare direct component signs to the all-orders path heat determinant."""

from functools import cache
from itertools import combinations, permutations
from math import comb, prod

from flint import fmpq as Q
from flint import fmpq_mat as Mat


def sign(seq):
    return (-1) ** sum(i > j for i, j in combinations(seq, 2))


def det(x, y):
    return x[0] * y[1] - x[1] * y[0]


def geometry(r):
    h = r - 1
    # Positive coordinates on a generic chamber slice at [p,q]=1.
    x = [Q((r - i) ** 2, sum(n**2 for n in range(1, r + 1))) for i in range(r)]
    y = [Q(i + 1, comb(r + 1, 2)) for i in range(r)]
    k = list(zip(x, y))
    path = [(1 - sum(x[:i]), -sum(y[:i])) for i in range(1, r)]
    area = [det(a, b) for a, b in zip([(1, 0)] + path, k)]
    t = [1 / a for a in area]
    s = [det(k[i], k[i + 1]) * t[i] * t[i + 1] for i in range(h)]
    assert min(t + s) > 0
    C = Mat(h, 2 * r - 1)
    for i in range(h):
        C[i, i] = 1
        C[i, h + i] = -1
        C[i, h + i + 1] = 1
    R = Mat(2 * r - 1, 2 * r - 1)
    for i, value in enumerate(s + t):
        R[i, i] = value
    Y = Mat(path + k)
    assert C * R * Y == Mat(h, 2)
    M = C * R * C.transpose()
    return C.transpose() * M.inv(), path + k, prod(area) / 2


def geometric(order, flows):
    r = len(order)
    h = r - 1
    edges = 2 * r - 1
    size = 3 * edges
    response, currents, target = flows
    times = [Q(order.index(i), h) for i in range(r)]
    b = Mat(h, 1, [times[i] - times[i + 1] for i in range(h)])
    real = response * b / 2
    vectors = [(real[e, 0], *currents[e]) for e in range(edges)]
    matrix = Mat(size, size)
    for e, vec in enumerate(vectors):
        for j, v in enumerate(vec):
            row = 3 * e + j
            matrix[row, e] = v
            if e < h:
                matrix[row, edges + 3 * e + j] = 1
                matrix[row, edges + 3 * (e + 1) + j] = -1
            else:
                matrix[row, edges + 3 * (e - h) + j] = 1
                if j == 0 and e - h in order[1:-1]:
                    matrix[row, edges + 3 * r + order.index(e - h) - 1] = -1
    value = matrix.det()
    orientation = (-1) ** comb(r + 1, 2) * sign(
        (order[-1],) + order[1:-1] + (order[0],)
    )
    assert value == orientation * target, (order, value, target, orientation)
    return vectors, target


def edge(left, right):
    (j,) = set(range(3)) - set(left + right)
    return j, (-1) ** (j + len(right) + len(left) * (1 + len(right))) * sign(
        left + right
    )


@cache
def components(r, earliest, latest):
    """Enumerate all differential masks vertex by vertex, keeping Wick signs."""
    h = r - 1
    edges = 2 * r - 1
    heads = [2 * (h + i) + 1 for i in range(r)]
    p, q = 2 * edges, 2 * edges + 1
    out = {}

    def visit(i, incoming, odd, weight, path, leaves):
        right = () if i in (earliest, latest) else (0,)
        remaining = tuple(j for j in range(3) if j not in incoming)
        for left in combinations(remaining, 2 - len(right)):
            if set(left) & set(right):
                continue
            outgoing = tuple(j for j in remaining if j not in left)
            next_odd = odd.copy()
            local = []
            for flag, mask in (
                (2 * i - 1 if i else p, incoming),
                (2 * i if i < h else q, outgoing),
                (heads[i] - 1, left),
            ):
                if len(mask) % 2 == 0:
                    next_odd.append(flag)
                    local.append(-1)
                local.extend(mask)
            missing, coef = edge(left, right)
            factor = weight * coef * sign(local)
            if i == h:
                assert not outgoing
                key = path + leaves + (missing,)
                out[key] = out.get(key, 0) + factor * sign(next_odd)
            else:
                for tail in combinations(
                    [j for j in range(3) if j not in outgoing], 2 - len(outgoing)
                ):
                    j, c = edge(outgoing, tail)
                    visit(
                        i + 1,
                        tail,
                        next_odd,
                        factor * c,
                        path + (j,),
                        leaves + (missing,),
                    )

    visit(0, (), [heads[latest], heads[earliest]], 1, (), ())
    return [(key, value) for key, value in out.items() if value]


def check(r):
    flows = geometry(r)
    count = 0
    for order in permutations(range(r)):
        vectors, target = geometric(order, flows)
        pol = components(r, order[0], order[-1])
        assert all(key.count(0) == 1 for key, v in pol)
        value = sum(v * prod(row[i] for row, i in zip(vectors, key)) for key, v in pol)
        assert value == target, (order, value, target)
        count += 1
    print("length", r, "time orders", count, "Wick contraction", target)


if __name__ == "__main__":
    for r in range(2, 7):
        check(r)
