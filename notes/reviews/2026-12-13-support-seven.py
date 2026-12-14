"""A second endpoint basis for the seven-loop spatial ladder."""

from pathlib import Path
import sys, json

sys.path.insert(
    0,
    str(
        Path(__file__).resolve().parents[2]
        / "explore"
        / "circuit-general"
        / "source-support"
    ),
)
import ladder as L


def reverse(left):
    return {(v, u, w, b, a): c for (u, v, w, a, b), c in left.items()}


def main():
    L.d = 6
    L.q = 9
    L.note = dict(cuts=[], solves=[])
    L.common = L.Q(L.f(5) ** 6 * L.f(6) ** 2, 18)
    right = L.endpoint()
    left = {(7, 1, 6, 1, 1): L.Q(1)}
    # Exchange the two pinned coordinates before selecting candidate columns.
    rev_left = L.replace(reverse(left), (1, 5, 5))
    rev_right = L.replace(reverse(right), (4, 4, 5))
    assert L.merge(reverse(rev_left)) == L.merge(left)
    assert L.merge(reverse(rev_right)) == L.merge(right)
    print(len(rev_left), len(rev_right), file=sys.stderr, flush=True)
    # Exchange the two halves before the conformal choice of the third hub.
    rows = L.plane(rev_right, rev_left)
    print(len(rows), file=sys.stderr, flush=True)
    proof = {}
    result = L.z5.integrate(rows, receipt=proof, tangent=True)
    assert not proof["diagonal_terms"]
    out = dict(
        left=len(rev_left),
        right=len(rev_right),
        rows=len(rows),
        sha256=L.digest(sorted(rows)),
        poles=len(proof["simple_poles"]),
        channels=result,
    )
    return out


if __name__ == "__main__":
    print(json.dumps(main(), indent=1, sort_keys=True))
