"""Floating-point proposals only. signed64.py verifies every bound separately."""

from itertools import combinations
import numpy as np
from scipy.special import digamma, polygamma, betainc, beta

excluded = {(0, 1, 3), (0, 2, 5), (1, 2, 4), (3, 4, 5)}
K = np.array(
    [np.eye(6)[list(c)].sum(0) for c in combinations(range(6), 3) if c not in excluded]
)
assert len(K) == 16
e = np.array([0, 2, 0, 1, 2, 1])
row = np.array([0, 0, 1, 1, 2, 2])
J = np.eye(6)[row] - np.eye(6)[3 + e]
J5 = J[:, :5]
G = np.eye(3)[e]
B = np.eye(3)[row]


def betaZ(nu, s, L=None):
    if L is None:
        L = np.log(nu / (s - nu))
    for i in range(9):
        z = 1 / (1 + np.exp(L))
        A = beta(s, 3 - s) * betainc(s, 3 - s, z)
        d = (1 - z) ** (3 - s) * z**s / A
        h = d * (3 * z - s + d)
        if np.max(abs(d - nu)) < 1e-13:
            break
        L -= np.minimum(2, np.maximum(-2, (d - nu) / h))
    return np.log(A) + nu * L, L, 1 / h


def tilts(E, j):
    s = np.array([1.5, 0.5 if j else 1.5, 1.5])
    q = E[:, 3:9] + 1.0 - s[e]
    u = np.where(E[:, 3:9] == 0, 0.75, 0.25)
    if j:
        u[:, [3, 5]] = 0.125
    u += np.minimum(0.0, (s[e] - u @ G @ G.T - 0.125) / 2)
    n = len(E)
    o = E[:, :3] + 1
    f = E[:, 9:] + 1 + s
    x = np.zeros((n, 5))
    L = None
    Z = K[:, :5]
    I = np.eye(6)
    for it in range(32):
        m = u @ G
        nu = s - m
        r = q + u
        A = o + r @ B
        a = np.column_stack((A, f - m))
        b, L, h = betaZ(nu, s, L)
        y = x @ Z.T
        p = np.exp(y - y.max(1)[:, None])
        p /= p.sum(1)[:, None]
        v = p @ Z
        M = (
            (p @ (Z[:, :, None] * Z[:, None, :]).reshape(16, 25)).reshape(-1, 5, 5)
            - v[:, :, None] * v[:, None, :]
        ) * 7.5
        X = np.linalg.inv(M)
        dx = (X @ (a[:, :5] - 7.5 * v)[:, :, None])[:, :, 0]
        grad = (
            digamma(r)
            - digamma(A[:, row])
            + np.log(u / m[:, e])
            - L[:, e]
            + (x + dx) @ J5.T
        )
        H = (
            I * (polygamma(1, r) + 1 / u)[:, :, None]
            - (B * polygamma(1, A)[:, None, :]) @ B.T
            + (G * (h - 1 / m)[:, None, :]) @ G.T
            + J5 @ X @ J5.T
        )
        du = -(np.linalg.inv(H) @ grad[:, :, None])[:, :, 0]
        dx += (X @ (du @ J5)[:, :, None])[:, :, 0]
        f0 = np.max(abs(dx), axis=1)
        f1 = np.max(-du / np.minimum(r, u), axis=1)
        f2 = np.max((du @ G) / nu, axis=1)
        lam = 1 / np.maximum(1, np.maximum(f0 / 2, np.maximum(f1, f2) * 1.25))
        if abs(du).max() < 1e-7 and abs(dx).max() < 1e-7:
            break
        u += du * lam[:, None]
        x += dx * lam[:, None]
    return u, x


def orders(p):
    # Minimize the Stirling upper over orders by a subset recurrence.
    n = len(p)
    v = {0: np.zeros(n)}
    ords = {0: np.zeros((n, 6), dtype=int)}
    for bits in range(1, 64):
        v[bits] = np.full(n, np.inf)
        ords[bits] = np.zeros((n, 6), dtype=int)
        for j in range(6):
            if not (bits >> j) & 1:
                continue
            prev = bits ^ (1 << j)
            if bits == 63:
                q = v[prev]
            else:
                prefix = K[:, [k for k in range(6) if (prev >> k) & 1]]
                u = (prefix @ 2 ** np.arange(prev.bit_count())).astype(int)
                P = (
                    np.eye(2 ** prev.bit_count())[u][:, :, None]
                    * np.eye(2)[K[:, j].astype(int)][:, None, :]
                ).reshape(16, -1)
                y = (p @ P).reshape(n, -1, 2)
                h = 7.5 * np.sum(
                    y[:, :, 0] * y[:, :, 1] / np.maximum(y.sum(2), 1e-30), axis=1
                )
                q = v[prev] - 0.5 * np.log(h) + 1 / (12 * h)
            mask = v[bits] > q
            ords[bits][mask] = ords[prev][mask]
            ords[bits][mask, prev.bit_count()] = j
            v[bits] = np.minimum(v[bits], q)
    return ords[63]


def upper(E, j, den):
    u, x = tilts(E, j)
    y = x @ K[:, :5].T
    p = np.exp(y)
    p /= p.sum(1)[:, None]
    order = orders(p)
    s = np.array([1.5, 0.5 if j else 1.5, 1.5])
    U = np.rint(u * den).astype(int)
    L = betaZ(s - U @ G / den, s)[1]
    return U, np.exp(L), p, order


def lower(a, coeff):
    x = np.zeros((len(a), 5))
    for it in range(24):
        diff = -a[:, :5].copy()
        M = np.zeros((len(a), 5, 5))
        centers = []
        for q, z, v in coeff:
            b = v * np.exp(x @ z.T)
            p = b / b.sum(1)[:, None]
            w = p @ z
            diff += q * w
            M += q * (
                (p @ (z[:, :, None] * z[:, None, :]).reshape(len(z), 25)).reshape(
                    -1, 5, 5
                )
                - w[:, :, None] * w[:, None, :]
            )
            centers.append(w)
        h = np.linalg.inv(M)
        if abs(diff).max() < 1e-8:
            break
        dx = (h @ diff[:, :, None])[:, :, 0]
        x = x - dx / np.maximum(1, np.abs(dx).max(1)[:, None])
    return x, np.linalg.cholesky(h), np.stack(centers, axis=1)
