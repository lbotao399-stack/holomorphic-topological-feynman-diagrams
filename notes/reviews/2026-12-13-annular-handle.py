"""Direct finite-color test of the ordered angular response with matrix-unit propagators."""

from itertools import permutations
import json
import numpy as np


def bracket(x, y):
    return x @ y - y @ x


def rank(n):
    units = np.eye(n * n, dtype=np.int64).reshape(n * n, n, n)
    dual = np.swapaxes(units, 1, 2)
    basis = units[1:].copy()
    basis[n :: n + 1] -= units[0]
    assert np.all(np.trace(basis, axis1=1, axis2=2) == 0)
    U = bracket(units[:, None], basis[None])
    V = bracket(dual[:, None, None], U[None])
    W = bracket(dual[:, None], basis[None])
    components = (("rd", U), ("rse", V), ("sg", W))
    target = np.zeros((n * n - 1,) * 4, dtype=np.int64)
    for order in permutations(components):
        axes = ",".join(
            name + label for (name, _), label in zip(order, ("ij", "jk", "kl"))
        )
        target += np.einsum(
            axes + ",fli->degf", *(v for _, v in order), basis, optimize="greedy"
        )

    def trace(c):
        return np.einsum("...ij,fji->...f", c, basis, optimize="greedy")

    d, e, g = basis[:, None, None], basis[None, :, None], basis[None, None]

    def center(a, b, c):
        return np.trace(a @ b, axis1=-2, axis2=-1)[..., None, None] * c

    exact = n * n * (d @ e @ g + g @ e @ d) - 2 * n * (
        center(e, g, d) + center(g, d, e) + center(d, e, g)
    )
    exact += 4 * bracket(bracket(d, e), g) + 2 * bracket(bracket(g, d), e)
    assert np.array_equal(target, trace(exact))
    near = target - target.swapaxes(0, 2)
    far = target - target.swapaxes(0, 1)
    nested = trace(bracket(bracket(d, e), g))
    assert not np.any(near)
    assert np.array_equal(far, (n * n + 6) * nested)

    # Before contracting the incoming color with the other slots, the
    # two placements can both contribute to an equal-color polarization.
    x, y, z = d, e, g
    nonzero = 0
    for a in (
        sum((j + 1) * u for j, u in enumerate(basis)),
        np.diag(2 * np.arange(n) - n + 1),
    ):

        def ad(b):
            return bracket(a, b)

        def inner(u, v):
            return np.trace(u @ v, axis1=-2, axis2=-1)

        early = inner(z, bracket(ad(ad(x)), ad(y)) - bracket(ad(ad(y)), ad(x)))
        late = inner(y, bracket(ad(ad(x)), ad(z))) - inner(x, bracket(ad(ad(y)), ad(z)))
        reference = inner(z, ad(ad(ad(bracket(x, y)))))
        assert np.array_equal(2 * early + late, reference)
        nonzero += int(np.count_nonzero(early))

    return dict(
        rank=n,
        ordered_entries=target.size,
        nonzero_before_exchange=int(np.count_nonzero(target)),
        nonzero_far=int(np.count_nonzero(far)),
        near_before_trace=nonzero,
        ratio=n * n + 6,
    )


if __name__ == "__main__":
    print(json.dumps([rank(i) for i in (2, 3, 4)], sort_keys=True, indent=2))
