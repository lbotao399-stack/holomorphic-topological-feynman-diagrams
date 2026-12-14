"""Nonrigorous proposals for signed1095.py. Every parameter is checked separately there."""

import subprocess, ctypes
from pathlib import Path
from functools import cache
from itertools import combinations
import numpy as np
from scipy.special import digamma, polygamma
from trials64 import betaZ

graph = [(0, 4), (1, 4), (2, 4), (0, 2), (1, 2), (0, 3), (1, 3), (2, 3), (3, 4)]
H = [(0, 2), (1, 2)]


def tree(edges):
    vertices = [{i} for i in range(5)]
    for u, v in edges:
        if u in vertices[v]:
            return False
        group = vertices[u] | vertices[v]
        for a in group:
            vertices[a] = group
    return True


K = np.array(
    [
        np.eye(9)[list(c)].sum(0)
        for c in combinations(range(9), 4)
        if tree(graph[i] for i in c)
    ]
)
assert K.shape == (75, 9)
e = np.array([0, 0, 1, 1])
row = np.array([0, 2, 1, 2])
J = np.eye(9)[row] - np.eye(9)[3 + e]
J8 = J[:, :8]
G = np.eye(2)[e]
B = np.eye(3)[row]


def tilts(E, j, exact_R=False):
    s = np.array([1.5, 0.5 if j else 1.5])
    q = E[:, 3:7] + 1.0 - s[e]
    u = np.where(E[:, 3:7] == 0, 0.75, 0.25)
    if j:
        u[:, [2, 3]] = 0.125
    u += np.minimum(0.0, (s[e] - u @ G @ G.T - 0.125) / 2)
    if exact_R:
        assert j == 1
        u[:, 2:] = 0.4
    n = len(E)
    o = E[:, :3] + 1
    f = E[:, 7:9] + 1 + s
    x = np.zeros((n, 8))
    L = None
    Z = K[:, :8]
    I = np.eye(4)
    for it in range(32):
        m = u @ G
        nu = s - m
        r = q + u
        A = o + r @ B
        a = np.column_stack((A, f - m, E[:, 9:] + 1))
        if exact_R:
            _, L0, h0 = betaZ(nu[:, :1], s[:1], None if L is None else L[:, :1])
            d = m[:, 1]
            L = np.column_stack((L0, np.log((2 - d) / d)))
            h = np.column_stack((h0, 2 / (d * (2 - d))))
        else:
            b, L, h = betaZ(nu, s, L)
        y = x @ Z.T
        p = np.exp(y - y.max(1)[:, None])
        p /= p.sum(1)[:, None]
        v = p @ Z
        M = (
            (p @ (Z[:, :, None] * Z[:, None, :]).reshape(75, 64)).reshape(-1, 8, 8)
            - v[:, :, None] * v[:, None, :]
        ) * 7.5
        X = np.linalg.inv(M)
        dx = (X @ (a[:, :8] - 7.5 * v)[:, :, None])[:, :, 0]
        grad = (
            digamma(r)
            - digamma(A[:, row])
            + np.log(u / m[:, e])
            - L[:, e]
            + (x + dx) @ J8.T
        )
        H = (
            I * (polygamma(1, r) + 1 / u)[:, :, None]
            - (B * polygamma(1, A)[:, None, :]) @ B.T
            + (G * (h - 1 / m)[:, None, :]) @ G.T
            + J8 @ X @ J8.T
        )
        du = -(np.linalg.inv(H) @ grad[:, :, None])[:, :, 0]
        dx += (X @ (du @ J8)[:, :, None])[:, :, 0]
        f0 = np.max(abs(dx), axis=1)
        f1 = np.max(-du / np.minimum(r, u), axis=1)
        if exact_R:
            nu[:, 1] = np.minimum(2, f[:, 1]) - m[:, 1]
        f2 = np.max((du @ G) / nu, axis=1)
        lam = 1 / np.maximum(1, np.maximum(f0 / 2, np.maximum(f1, f2) * 1.25))
        if abs(du).max() < 1e-7 and abs(dx).max() < 1e-7:
            break
        u += du * lam[:, None]
        x += dx * lam[:, None]
    return u, x


@cache
def lib(path):
    source = Path(__file__).resolve().with_suffix(".cpp")
    binary = path / "orders1095.so"
    subprocess.run(
        [
            "g++",
            "-O3",
            "-std=c++17",
            "-fPIC",
            "-shared",
            str(source),
            "-o",
            str(binary),
        ],
        check=True,
    )
    fn = ctypes.CDLL(str(binary)).proposals
    fn.argtypes = [
        ctypes.c_int,
        np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS"),
        np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS"),
        np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS"),
    ]
    fn.restype = None
    return fn


def upper(E, j, den, path, exact_R=False):
    u, x = tilts(E, j, exact_R)
    y = x @ K[:, :8].T
    p = np.exp(y)
    p /= p.sum(1)[:, None]
    order = np.zeros((len(p), 9), np.int32)
    lib(path)(len(p), K.astype(np.int32), np.ascontiguousarray(p), order)
    s = np.array([1.5, 0.5 if j else 1.5])
    U = np.rint(u * den).astype(int)
    if exact_R:
        L = betaZ(s[:1] - U @ G[:, :1] / den, s[:1])[1]
    else:
        L = betaZ(s - U @ G / den, s)[1]
    return U, np.exp(L), p, order


def lower(a, coeff):
    x = np.zeros((len(a), 8))
    for it in range(24):
        diff = -a[:, :8].copy()
        M = np.zeros((len(a), 8, 8))
        centers = []
        for q, z, v in coeff:
            b = v * np.exp(x @ z.T)
            p = b / b.sum(1)[:, None]
            w = p @ z
            diff += q * w
            M += q * (
                (p @ (z[:, :, None] * z[:, None, :]).reshape(len(z), 64)).reshape(
                    -1, 8, 8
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
