"""Direct adjoint contractions in a nonorthogonal integral color basis."""

import json
import numpy as np
from fractions import Fraction as F


def check(n):
    units = np.eye(n * n, dtype=np.int64).reshape(n, n, n, n)
    indices = [(i, j) for i in range(n) for j in range(n) if i != j]
    X = np.array(
        [units[i, j] for i, j in indices]
        + [units[i, i] - units[i + 1, i + 1] for i in range(n - 1)]
    )
    d = len(X)
    # Expand [X_D,E_{ij}] on X, using consecutive partial sums on the diagonal.
    Y = X[:, None, None] @ units - units @ X[:, None, None]
    J = np.stack(
        [Y[..., i, j] for i, j in indices]
        + [sum(Y[..., j, j] for j in range(i + 1)) for i in range(n - 1)],
        axis=-1,
    )
    assert np.array_equal((J @ X.reshape(d, -1)).reshape(Y.shape), Y)
    # The contraction below is in units of tau=1/2. The i factors give the minus.
    raw = -np.einsum("dija,ejib->deab", J, J)
    raw = (raw + raw.swapaxes(0, 1)).reshape(d * d, d * d)
    powers = X[:, None] @ X
    word = np.einsum("abij,cfji->abcf", powers, powers)

    def apply(t):
        return (raw @ t.reshape(d * d, d * d)).reshape((d,) * 4)

    T3 = apply(word)
    T1 = apply(word.transpose(1, 2, 0, 3))
    T2 = apply(word.transpose(2, 0, 1, 3))
    gram = 2 * np.einsum("abii->ab", powers)
    pair = np.einsum("ab,cd->abcd", gram, gram)
    expected = n * (word + word.swapaxes(0, 1))
    assert np.array_equal(2 * T3, 2 * expected + pair)
    assert np.array_equal(T1, T3.swapaxes(2, 3))
    assert np.array_equal(
        2 * T2, -pair.transpose(0, 2, 1, 3) - pair.transpose(0, 2, 3, 1)
    )
    # Inverse of the trace metric multiplied by 2n.
    R = np.zeros((d, d), dtype=np.int64)
    for t, (i, j) in enumerate(indices):
        R[t, indices.index((j, i))] = n
    for i in range(1, n):
        for j in range(1, n):
            R[len(indices) + i - 1, len(indices) + j - 1] = min(i, j) * n - i * j
    assert np.array_equal(gram @ R, 2 * n * np.eye(d))
    dual = np.kron(R, R)
    H = (T3 + T1 - 2 * pair).reshape(d * d, d * d)  # 4 times S with singlet removed
    A = (T3 - T1).reshape(d * d, d * d)
    assert np.array_equal(2 * H @ dual @ H, (2 * n) ** 2 * (n * n - 4) * H)
    assert np.array_equal(2 * A @ dual @ A.T, -((2 * n) ** 2) * n * n * H)
    assert np.all(H @ dual @ gram.reshape(-1) == 0)
    assert 2 * np.trace(H @ dual) == (2 * n) ** 2 * d * (n * n - 4)
    assert np.max(np.abs(H)) < 10**3 and np.max(np.abs(A)) < 10**3
    return dict(
        colors=n,
        entries=3 * d**4,
        symmetric_adjoint=d if n > 2 else 0,
        symmetric_eigenvalues=["0", str(F(d, 2))]
        + ([str(F(n * n - 4, 8))] if n > 2 else []),
        alternating_squared_singular_value=str(F(n * n * (n * n - 4), 64)),
    )


if __name__ == "__main__":
    print(json.dumps([check(n) for n in (2, 3, 4)], indent=2))
