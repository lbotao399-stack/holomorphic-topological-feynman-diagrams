"""Mixed Ward terms for embedded two-dimensional blocks with fundamental trace metric."""
import sys, json
import numpy as np
from pathlib import Path
from functools import cache
from itertools import permutations, combinations
from math import factorial
from fractions import Fraction as F
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'ce'))
import check_sl2 as ck
import insertion as ins

def colors(N):
    U = np.eye(N * N, dtype=np.int64).reshape((N * N, N, N))
    R = U.transpose(0, 2, 1)
    X = np.array([U[1] + U[N], U[1] - U[N], U[0] - U[N + 1]])
    return (U, R, X)

@cache
def trace(N, r, S):
    """Sum the fundamental traces in all orders of one subset, using cyclicity."""
    if not S:
        return N
    U, R, X = colors(N)
    mats = [U] * r + [X] * (6 - r)
    out = 0
    for p in permutations(S[1:]):
        s = (S[0],) + p
        ops = []
        for i, j in enumerate(s):
            ops.extend([mats[j], [j, 6 + i, 6 + (i + 1) % len(s)]])
        out += np.einsum(*ops, list(S), optimize=('greedy', 2 ** 24))
    shape = [len(mats[j]) if j in S else 1 for j in range(6)]
    return out.reshape(shape) * len(S)

@cache
def hexagon(N, r):
    """Coefficient of six distinct letters in the adjoint sixth power trace."""
    T = 0
    for k in range(7):
        for S in combinations(range(6), k):
            C = tuple((j for j in range(6) if j not in S))
            T += (-1) ** k * factorial(6) // factorial(k) // factorial(6 - k) * trace(N, r, S) * trace(N, r, C)
    return T

def cubic(A, B, C):
    return np.einsum('aij,bjk,cki->abc', A, B, C, optimize=('greedy', 2 ** 24)) - np.einsum('aij,cjk,bki->abc', A, C, B, optimize=('greedy', 2 ** 24))

def contractions(N, th, root):
    """Trace-dual matrix units on the two-loop insertion, with three embedded colours."""
    U, R, X = colors(N)
    outputs, spokes, legs, _ = ins.operators(th, root)
    order = [i for i in range(10) if i != root] + [root]
    ops = []
    for row, v in zip(legs[:-1], order):
        A = [X if e >= 11 else R if e in spokes or th.edges[e][1] == v else U for e in row]
        ops.extend([cubic(*A), row])
    ops.extend([hexagon(N, len(spokes)), legs[-1], list(range(11, 22))])
    tensor = np.einsum(*ops, optimize=('greedy', 2 ** 24))
    letters = ins.assignments() - 1
    vals = tensor[tuple(letters.T)]
    return (letters[vals != 0], vals[vals != 0])
from itertools import product
from collections import Counter
from math import prod, lcm
tw = ins.tw

def poly(th):
    """Expand both L-bar columns in the theta determinant."""
    path = {v: p for p in 'ABC' for v in th.interior[p]}
    spec = [(None, 'top'), (None, 'bot')] + [(i, {'A': 'top', 'B': 'both', 'C': 'bot'}[path[i]]) for i in range(1, 9)]
    mu = tw.mu_weights(th)
    terms = Counter()
    for sign, top, bot in tw.laplace_expansion(spec, 5):
        for i, j in product(range(1, 9), repeat=2):
            x = [i] + list(top[1:])
            y = [j] + list(bot[1:])
            if len(set(x)) < 5 or len(set(y)) < 5:
                continue
            k = tuple(sorted((tuple((a - 1 for a in sorted(m))) for m in [x, y])))
            terms[k] += sign * mu[i] * mu[j] * ck.sign(x) * ck.sign(y)
    return {k: v for k, v in terms.items() if v}

def standard(n):
    U, R, X = colors(n)
    A = U[[2, n + 2]]
    B = A.transpose(0, 2, 1)
    return (U, R, X, np.concatenate([A, B]), np.concatenate([B, A]))

def tensor(n, th):
    """Insert two off-diagonal units anywhere among the eight theta slots."""
    U, R, X, V, W = standard(n)
    legs = []
    for v in range(10):
        legs.append([e for e, (a, b) in enumerate(th.edges) if b == v] + ([10 + v] if 1 <= v <= 8 else []) + [e for e, (a, b) in enumerate(th.edges) if a == v])
    orig = [(v, e) for v, leg in enumerate(legs) for e in leg]
    end = [(v, e) for e, pair in enumerate(th.edges) for v in pair] + [(v, 10 + v) for v in range(1, 9)]
    sign = ck.sign([orig.index(x) for x in end]) * tw.sgn_detBC(10, th.edges, 9, th.C3()) * th.order_sign
    assert sign == dict(zip(tw.theta_list(5), [-1, 1, -1, 1]))[th.pqr]
    for i, j in combinations(range(8), 2):
        ops = []
        for v, row in enumerate(legs):
            mats = [(V if e - 11 in (i, j) else X) if e >= 11 else R if th.edges[e][1] == v else U for e in row]
            ops.extend([cubic(*mats), row])
        out = [11 + i, 11 + j] + [11 + t for t in range(8) if t not in (i, j)]
        val = sign * np.einsum(*ops, out, optimize=('greedy', 2 ** 24))
        yield (i, j, val)
        yield (j, i, val.swapaxes(0, 1))

def path(n):
    """Open the directed hexagon at its root and remove ordered endpoint pairs."""
    U, R, X, V, W = standard(n)
    ops = []
    for k in range(5):
        ops.extend([cubic(W if k == 0 else R, X, W if k == 4 else U), [k, k + 6, k + 1]])
    out = np.einsum(*ops, [6, 7, 8, 9, 10, 0, 5], optimize=('greedy', 2 ** 24))
    word = [(i, x) for i in range(5) for x in [i, 6 + i, i + 1]] + [(5, 0), (5, 5)]
    sign = 1
    for e in reversed(range(6)):
        for v in (e, (e - 1) % 6):
            i = word.index((v, e))
            sign *= (-1) ** i
            word.pop(i)
    assert sign == -1
    return out * sign
PERMS = np.array(list(permutations(range(8))))

def signs(a):
    b = np.ones(len(a), dtype=np.int64)
    for i, j in combinations(range(a.shape[1]), 2):
        b *= np.sign(a[:, j] - a[:, i])
    return b
PARITY = signs(PERMS)
MINORS = list(combinations(range(8), 5))
SPECS = list(sorted(set((tuple(sorted([i for i, m in enumerate(ins.MULT) for _ in range(m - o.count(i))])) for o in product(range(3), repeat=5) if all((o.count(i) <= m for i, m in enumerate(ins.MULT)))))))

@cache
def place(idx):
    t = PERMS[:, idx]
    return (np.sum(1 << t, axis=1), signs(t))

def o2(n):
    """Polarize all eight labels, recording both five-minors in the original slot numbering."""
    path_values = path(n)
    total = np.zeros((256 * 256, len(SPECS) * 16), dtype=np.int64)
    shapes = []
    for th, r, orbit, aut in ins.rooted():
        if r:
            continue
        norm = tw.c0(th.pqr, 5) / (len(orbit) * aut)
        shapes.append((th, {k: v * norm for k, v in poly(th).items()}))
    den = lcm(*(v.denominator for _, terms in shapes for v in terms.values()))
    for th, terms in shapes:
        W = np.zeros((len(PERMS), len(SPECS), 4, 4), dtype=np.int64)
        for i, j, arr in tensor(n, th):
            indices = np.nonzero((PERMS[:, i] == 0) & (PERMS[:, j] == 1))[0]
            order = PERMS[indices][:, [a for a in range(8) if a not in (i, j)]] - 2
            letters = np.array(SPECS)[:, order]
            W[indices] = arr.transpose(2, 3, 4, 5, 6, 7, 0, 1)[tuple(letters.transpose(2, 1, 0))]
        W = W.reshape((len(PERMS), -1)) * PARITY[:, None]
        assert int(abs(W).max()) * sum((abs(int(v * den)) for v in terms.values())) * len(PERMS) < 2 ** 58
        for (a, b), w in terms.items():
            ia, sa = place(a)
            ib, sb = place(b)
            np.add.at(total, 256 * ia + ib, W * (sa * sb * int(w * den))[:, None])
    nz = np.nonzero(total.any(axis=1))[0]
    assert int(abs(total).max()) * len(nz) < 2 ** 55
    return (den, nz, total[nz].reshape((len(nz), len(SPECS), 4, 4)), path_values)
BASIS = [s for s in MINORS if 1 not in s]

def remove(idx):
    """Replace the second spoke by the negative sum of the seven other labels."""
    s = [i for i in range(8) if idx >> i & 1]
    x = np.zeros(len(BASIS), dtype=np.int64)
    if 1 not in s:
        x[BASIS.index(tuple(s))] = 1
    else:
        for i in range(8):
            if i not in s:
                a = [i if j == 1 else j for j in s]
                x[BASIS.index(tuple(sorted(a)))] = -ck.sign(a)
    return x

def expand1(s):
    if 0 not in s:
        yield ([k + 3 for k in s], None)
    else:
        for i in range(5):
            yield ([i] + [k + 3 for k in s if k != 0], i)

def integrate(n, den, nz, t, p, *, expected_groups=567):
    """Integrate the remaining spoke by joint simplex tails, then alternate the eleven labels."""
    left = np.stack([remove(i // 256) for i in nz])
    right = np.stack([remove(i % 256) for i in nz])
    blocks = np.einsum('xa,xb,xkij->abkij', left, right, t, optimize=True)
    assert int(abs(blocks).max()) * 16 * int(abs(p).max()) * 42 * 720 < 2 ** 62
    grouped = Counter()

    def weight(i, j):
        if i is None:
            return 42 if j is None else (5 - j) * 7
        if j is None:
            return (5 - i) * 7
        return (5 - max(i, j)) * (6 - min(i, j))
    items = []
    for a, u in enumerate(BASIS):
        for b, v in enumerate(BASIS):
            for (U, i), (V, j) in product(expand1(u), expand1(v)):
                D = [int(k < 5) + 2 * int(k in U) + 4 * int(k in V) for k in range(11)]
                items.append((a, b, D, weight(i, j)))
    A, B, D, C = map(np.array, zip(*items))
    keys = 8 ** np.arange(11)
    for spec_idx, spec in enumerate(SPECS):
        count = [m - spec.count(i) for i, m in enumerate(ins.MULT)]
        scale = factorial(6) // prod((factorial(spec.count(i)) for i in range(3)))
        for word in sorted(set(permutations(tuple((i for i, r in enumerate(count) for _ in range(r)))))):
            w = blocks[:, :, spec_idx].reshape((21, 21, 16)) @ p[word].flatten()
            z = w[A, B] * C * scale
            assert sum(map(abs, map(int, z))) < 2 ** 62
            take = z != 0
            d = D[take]
            labels = d + 8 * np.array(word + spec)
            weights = z[take]
            for i, j in combinations(range(11), 2):
                pop = np.array([0, 1, 1, 2, 1, 2, 2, 3])[d[:, i] & d[:, j]]
                weights *= np.where(pop % 2, 1, np.sign(labels[:, j] - labels[:, i]))
            packed = np.take_along_axis(d, np.argsort(labels, axis=1), axis=1) @ keys
            unique, classes = np.unique(packed, return_inverse=True)
            sums = np.zeros(len(unique), dtype=np.int64)
            np.add.at(sums, classes, weights)
            for idx in sums.nonzero()[0]:
                grouped[int(unique[idx])] += int(sums[idx])
    assert len(grouped) == expected_groups
    evaluate = ck.alternating(ins.waves())
    value = sum((c * evaluate(k) for k, c in grouped.items() if c))
    return F(value * (n - 2), int(den) * 42 * 120 * 2 * factorial(6))

def coefficient(n, th, root, aut, evaluate):
    """Use the slot ordering in ce/check_sl2.py with the full adjoint-trace colour tensor."""
    contributions = ins.terms(th, root)
    den = lcm(*(c.denominator for c in contributions.values()))
    letters, values = contractions(n, th, root)
    assert sum(map(abs, map(int, values))) * sum((abs(int(c * den)) for c in contributions.values())) < 2 ** 62
    grouped = Counter()
    for sets, c in contributions.items():
        mask = np.zeros(11, dtype=np.int64)
        for j, s in enumerate(sets):
            mask[list(s)] += 1 << j
        labels = 8 * letters + mask
        order = np.argsort(labels, axis=1, kind='stable')
        packed = mask[order] @ 8 ** np.arange(11)
        weights = values.copy()
        for i, j in combinations(range(11), 2):
            if int(mask[i] & mask[j]).bit_count() % 2 == 0:
                weights *= np.sign(labels[:, j] - labels[:, i])
        unique, classes = np.unique(packed, return_inverse=True)
        sums = np.zeros(len(unique), dtype=np.int64)
        np.add.at(sums, classes, weights)
        for i in sums.nonzero()[0]:
            grouped[int(unique[i])] += int(sums[i]) * int(c * den)
    count = sum((1 for e in th.edges if root in e))
    num = sum((c * evaluate(key) for key, c in grouped.items() if c))
    return F(num, 1440 * den * aut * factorial(6 - count))

def evaluate(n):
    currents = ck.alternating(ins.waves())
    values = []
    for th, r, orbit, aut in ins.rooted():
        values.append(coefficient(n, th, r, aut, currents))
    second = sum(values)
    if n == 2:
        known = json.loads((HERE.parent / 'sl2' / 'insertion.json').read_text())
        for v, row in zip(values, known['graphs'], strict=True):
            assert v == F(8192, 15) * F(row['unit_pairing_insertion'])
        first = F(0)
    else:
        first = integrate(n, *o2(n))
    assert second + first
    return dict(N=n, theta_roots=list(map(str, values)), Q2_O1=str(second), Q1_O2=str(first), Q0_O3=str(-first - second))
if __name__ == '__main__':
    results = []
    for n in (2, 3, 4):
        results.append(evaluate(n))
        print(n, results[-1]['Q0_O3'], flush=True)
    text = json.dumps(results, indent=2) + '\n'
    path = HERE / 'results.json'
    if '--write' in sys.argv:
        path.write_text(text)
    else:
        assert path.read_text() == text
