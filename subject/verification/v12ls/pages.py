"""Rational proof on the three printed LS source blocks. No external data files."""

import sys

from exact import (
    augment,
    check_anticommutator,
    combination,
    convert,
    kernel,
    productmat,
    quotient,
    rank,
    select,
    transpose,
)
from invariants import Space, derive, direct, sections, translate


def translation(S, P, A):
    """Represent every class at level 17 by a derivative of a level 14 cocycle."""
    pre, source, out = map(Space, sections(7, 0)[:3])
    a = derive(source, out)
    v = quotient(source, derive(pre, source), a)
    k, h = kernel(select(a, v), len(v))
    translated = productmat(select(translate(source, S), v), k)
    assert (
        rank(augment(P, translated, max(max(r, default=-1) for r in P) + 1))
        == rank(P) + h
    )
    reps = convert(S, translated)
    assert not any(productmat(A, reps))
    print("translation rank", h)
    return reps, h


def witness(E, Z0, Z, h, corrections, sources):
    """Choose the first nonzero dual pairing in rational nullspace order."""
    augmented = augment(E, Z0, h)
    cols = max(max(row, default=-1) for row in augmented) + 1
    left, d = kernel(transpose(augmented, cols), len(E))
    for j, lam in enumerate(transpose(left, d)):
        assert not combination(lam, augmented)
        paired = combination(lam, Z)
        if paired:
            k = min(paired)
            print("primal and dual column numbers (zero-based)", k, j)
            print(
                "trace-coordinate supports",
                sum(k in row for row in sources),
                sum(k in row for row in corrections),
                "dual support",
                len(lam),
            )
            print("nonzero rational pairing", paired[k])
            return
    raise AssertionError("No surviving functional")


def run(level):
    n, p = {14: (7, 0), 16: (8, 0), 17: (7, 1)}[level]
    spaces = list(map(Space, sections(n, p)))
    print("level", level, "invariant dimensions", *[s.n for s in spaces])
    prior, S, _Sout, W, _Wout, Zprev, target = spaces
    matrices = []
    for i, j, one in [(0, 1, 0), (1, 2, 0), (1, 4, 1), (3, 4, 0), (3, 6, 1), (5, 6, 0)]:
        matrix = derive(spaces[i], spaces[j], one)
        if level == 14:
            assert matrix == direct(spaces[i], spaces[j], one)
        matrices.append(matrix)
    P, A, B, C, D, E = matrices
    if level == 14:
        print(
            "forward and reverse matrices equal, nonzero entries",
            *[sum(map(len, r)) for r in matrices],
        )
    v = quotient(S, P, A)
    H, h = kernel(select(A, v), len(v))
    print("source ranks into and out of block", S.n - len(v), len(v) - h)
    if p:
        H, hk = translation(S, P, A)
        assert h == hk
        v = {i: i for i in range(S.n)}
    # Verify anticommutation on the full preceding spaces before taking quotients.
    pre = Space((n - 3, 0, p + 1, 1, n - 4))
    U = derive(pre, W)
    prior_one = convert(W, derive(prior, W, True))
    check_anticommutator(B, convert(S, P), C, prior_one)
    check_anticommutator(D, convert(W, U), E, convert(Zprev, derive(pre, Zprev, True)))
    included = quotient(W, U, C)
    Y = productmat(select(B, v), H)
    joint = augment(select(C, included), Y, len(included))
    J, d = kernel(joint, len(included) + h)
    corrections = J[: len(included)]
    u = J[len(included) :]
    L, freedom = kernel(u, d)
    h2 = d - freedom
    print("E1", h, "rank d1", h - h2, "E2", h2)
    print(
        "correction dimension",
        W.n,
        "boundary rank",
        W.n - len(included),
        "Q0 rank",
        len(included) - freedom,
        "remaining homogeneous directions",
        freedom,
    )
    residual = productmat(select(D, included), corrections)
    Z0 = productmat(residual, L)
    # Q0 on residuals, and the entire Q0 boundary space, is zero.
    after = Space((n - 6, 0, p + 2, 2, n - 2))
    post = derive(target, after)
    assert not any(productmat(post, convert(target, residual)))
    assert not any(productmat(post, convert(target, E)))
    r = rank(E)
    if not p:
        # Q2 vanishes on the entire source by degree. A different boundary
        # representative changes the iterated obstruction only by a Q0 image.
        assert rank(augment(E, productmat(D, prior_one), Zprev.n)) == r
    den = rank(augment(E, Z0, Zprev.n))
    total = rank(augment(E, residual, Zprev.n))
    print("target ranks, tree / all freedoms / augmented", r, den, total)
    print("rank d2", total - den, "E3", h2 - total + den)
    assert total - den > 0
    witness(E, Z0, residual, Zprev.n, corrections, productmat(H, u))


if __name__ == "__main__":
    if len(sys.argv) != 2 or sys.argv[1] not in {"14", "16", "17"}:
        raise SystemExit("Run one printed level, 14, 16 or 17")
    run(int(sys.argv[1]))
