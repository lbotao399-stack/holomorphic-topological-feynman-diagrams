"""Ten constant-form actions on two nine-input seeds, at coupling one."""
from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
import json
from minors import add, convert, determinant, e, omega, pair, scale, traces


generators = tuple(combinations(e, 2))
full = 2**len(generators)-1
plane = (e[0], e[1], scale(-1, add(e[0], e[1])))


@cache
def shuffle(a, b):
    """Sign of the exterior product of two increasing index lists."""
    if a & b:
        return 0
    inv = sum((a >> (j+1)).bit_count() for j in range(10) if b >> j & 1)
    return (-1)**inv


@cache
def change(i, p, test, odd=False):
    # A form wave returns a vector. A vector returns a potential.
    return convert(*generators[i], p, test)[int(odd)]


def hard_flag(p, alpha):
    """Ordered subsequences of the ten operators ending in a potential."""
    out = {0: alpha}
    for i in range(10):
        for m, u in list(out.items()):
            y = change(i, p, u, bool(m.bit_count() % 2))
            if any(y):
                out[m+(1 << i)] = y
    return [(m, u) for m, u in out.items() if m.bit_count() % 2 == 0]


def hard_tensor():
    """Six operators on the three planar flags, in their original order."""
    out = Counter()
    for (a, x), (b, y), (c, z) in product(
            *(hard_flag(p, u) for p, u in zip(plane, omega))):
        h = a | b | c
        if h.bit_count() != 6:
            continue
        s = shuffle(a, b)*shuffle(a | b, c)*shuffle(full ^ h, h)
        if not s:
            continue
        for i, j, k in product(range(2, 5), repeat=3):
            out[full ^ h, i, j, k] += s*x[i]*y[j]*z[k]
    return [(m, (e[i], e[j], e[k]), v)
            for (m, i, j, k), v in out.items() if v]


@cache
def soft(waves, momenta):
    """Four different operators on four transverse flags paired with momenta."""
    values = {0: 1}
    for (q, c), p in zip(waves, momenta):
        new = Counter()
        for i in range(10):
            x = pair(p, change(i, q, c))
            if not x:
                continue
            for m, v in values.items():
                new[m | (1 << i)] += v*x*shuffle(m, 1 << i)
        values = {m: v for m, v in new.items() if v}
    return values


@cache
def d(*rows):
    return determinant(rows)


def seeds(p, alpha, wave):
    """All four five-by-five determinants, in the stated factor order."""
    a, b, c = p
    x, y, z = alpha
    (q1, q2, q3, q4, q5, q6), (_, _, _, _, t5, t6) = zip(*wave)
    return (
        d(a, x, b, q1, q2)*d(b, y, c, q3, q4)*
        d(c, z, a, q5, t5)*d(b, a, q6, t6, q5),
        d(a, x, b, y, q1)*d(b, c, q2, q5, t5)*
        d(c, a, q3, q6, t6)*d(c, z, a, q4, q5)
    )


def test(waves, hard):
    placements = 0
    hist = []
    for perm in permutations(range(3)):
        p = tuple(plane[i] for i in perm)
        vals = [0, 0]
        for w in permutations(waves):
            placements += 1
            # q6 pairs with the fourth vector in both seeds.
            factors = soft(w[:4], p+(w[5][0],))
            if not factors:
                continue
            for mask, alpha, weight in hard:
                if mask not in factors:
                    continue
                local = seeds(p, tuple(alpha[i] for i in perm), w)
                vals = add(vals, scale(weight*factors[mask], local))
        hist.append(vals)
    assert len(set(hist)) == 1 and placements == 4320
    u, v = traces(waves)
    one, two = add(*hist)
    assert (one, two) == (3*u-2*v, 3*u//2-4*v)
    assert (4*one-2*two, one-2*two) == (9*u, 6*v)
    return dict(U=u, V=v, placements=placements, per_hard_order=hist[0],
                total=[one, two])


def main():
    a, b, c = omega
    hard = hard_tensor()
    pair_case = [(a,c)]*3+[(b,c)]*3
    cycle_case = [(a,b), (b,c), (c,a)]*2
    return dict(hard_entries=len(hard), pair=test(pair_case, hard),
                cycle=test(cycle_case, hard))


if __name__ == '__main__':
    print(json.dumps(main(), indent=2))
