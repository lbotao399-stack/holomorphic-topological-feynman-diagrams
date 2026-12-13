"""Test Laplace shifts using an ordinary ladder on the opposite endpoint."""

from collections import Counter
import json

from endpoint_ext import Q, contact_rows, plane, prior
from integrate_z5 import integrate


def shifted(E):
    u, v, w, a, b = E
    s = a + b + w - 7
    yield (u, v, w, a + 1, b), a * s
    yield (u, v, w, a, b + 1), b * s
    yield (u, v, w + 1, a, b), w * s
    yield (u, v, w, a + 1, b + 1), -a * b
    yield (u - 1, v, w + 1, a + 1, b), -a * w
    yield (u, v - 1, w + 1, a, b + 1), -b * w


def main():
    R = (2, 6, 3, 0, 3)
    cases = [(h, (6, 2, 6, 2, b)) for h in (7, 6) for b in (-2, 2)]
    weights, contacts = Counter(), Counter()
    for i, (h, E) in enumerate(cases):
        c = Q(997**i)
        for t, v in shifted(E):
            assert prior.admissible(t, R, h)
            weights[h, t, R] += v * c
        if h == 7:
            contacts[E, R] += c / 720
        else:
            weights[h + 1, E, R] -= c * h * (h - 7)
    proof = {}
    rows = plane(weights, proof) + contact_rows(contacts)
    assert not proof["identities"]
    ans = integrate(rows, tangent=True, receipt={})
    assert not ans
    print(
        json.dumps(
            dict(
                cases=cases,
                right=R,
                contacts=len(contacts),
                proof=proof,
                plane_rows=len(rows),
                integral=ans,
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
