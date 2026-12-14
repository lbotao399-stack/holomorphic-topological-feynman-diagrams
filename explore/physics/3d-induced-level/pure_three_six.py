"""The sixth-order necessary condition for A_0 c_3 at b = +/-2."""

import json

from pure_three_rank import basis, block
from pure_three_four_lift import extras
from pure_bound import plus


def rank_test(q):
    rows = {}

    def insert(cols):
        for column in cols:
            v = {m: p(q) for m, p in column.items() if p(q)}
            while v:
                k = max(v)
                if k not in rows:
                    rows[k] = v
                    break
                u = rows[k]
                plus(v, u, -v[k] / u[k])

    A = list(basis(6, 7, True))
    B = list(basis(4, 9, False))
    insert(block(B, 0))
    cols = block(A, 1, True)
    from flint import fmpq_poly

    for v, m in zip(cols, A):
        if (3, 1) in m and (1, 1) not in m:
            # Its curl -lambda_2 F_1 has no lambda_1, with no other
            # contributing term on this scalar monomial.
            v[2, m] = fmpq_poly([1])
    insert(cols)
    left = len(rows)
    insert(extras(5))
    right = len(rows)
    assert (left, right) == (395 - int(q == -2), 395)
    return dict(b=q, before=left, after=right)


if __name__ == "__main__":
    print(json.dumps([rank_test(q) for q in (2, -2)], indent=2))
