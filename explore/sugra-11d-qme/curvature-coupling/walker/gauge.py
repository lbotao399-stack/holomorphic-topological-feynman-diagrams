"""Exact Clifford and orbit checks of the linear homotopy and its trace test."""
from collections import Counter
from itertools import combinations
import json

from cubic import physical

top = 31
time = 10


def cliff(letters, v, parity):
    """Pair an exterior basis spinor with the vacuum after Clifford action."""
    z = 1
    for i in reversed(letters):
        if i == time:
            z *= parity * (-1)**v.bit_count()
            continue
        bit = 1 << (i % 5)
        if bool(v & bit) == (i < 5):
            return 0
        z *= (-1)**(v & (bit-1)).bit_count()
        if i >= 5:
            z *= 2
        v ^= bit
    return z if v == top else 0


def gram(i, j, v, parity):
    t = cliff((i, j), v, parity)-cliff((j, i), v, parity)
    assert t % 2 == 0
    return t // 2


def triple(i, j, k, a, v, parity):
    return -sum(gram(u, w, v, parity) for u, w, l in
                ((i, j, k), (j, k, i), (k, i, j)) if l == a)


def linear(parity):
    # Components of the spinor-valued one-form placed in the homotopy.
    slots = [(i, j, 5+j, top ^ (1 << i), (-1)**i)
             for i in range(5) for j in range(5)]
    slots.append((-1, -1, time, top, 1))
    for i, j, a, v, z in slots:
        for b in range(11):
            for c in range(b, 11):
                t = z*(int(a == c)*cliff((b,), v, parity)
                       + int(a == b)*cliff((c,), v, parity))
                goal = (-2*parity if a == time and b == c == time
                        else int(a != time and b == i and c == j+5))
                assert t == goal
        for b, c, d in combinations(range(11), 3):
            t = z*triple(b, c, d, a, v, parity)
            goal = (-1 if a == time and b < 5 and c == b+5 and d == time
                    else parity*int(a != time and b == i and c == j+5 and d == time))
            assert t == goal
    return len(slots)


def invariant(parity):
    # For every possible incident gravitino the mixed variation is
    # determined by its metric variation alone, including trace and time.
    count = 0
    for a in range(11):
        for v in range(32):
            for i in range(5):
                for j in range(5):
                    t = triple(i, j+5, time, a, v, parity)
                    g = (int(a == j+5)*cliff((i,), v, parity)
                         + int(a == i)*cliff((j+5,), v, parity))
                    half_tt = int(a == time)*cliff((time,), v, parity)
                    assert t == parity*(g + int(i == j)*half_tt)
                    count += 1
    return count


def remaining():
    # One E13 mixed component and one square of an upper tangent direction.
    # Use the zero-momentum weights in the same convention as cubic.py.
    t = list(physical())
    result = {}
    for key, w in [('E13', (-1, 0, 1, 0, 0)), ('square', (2, 0, 0, 0, 0))]:
        out = Counter(a for a, m, q, r in t if m == 0 and q == 2*sum(w)
                      and len(set(x-y for x, y in zip(w, r))) == 1)
        assert out == ({'C': 1, 'metric': 1} if key == 'E13' else {'metric': 1})
        result[key] = out
    return result


if __name__ == "__main__":
    print(json.dumps(dict(
        signs=[dict(parity=e, metric_rank=linear(e), tensor_equations=invariant(e))
               for e in [1, -1]],
        flat_outputs=remaining()), indent=2))
