"""Common-coordinate simultaneous discriminant and permutation check."""

from collections import Counter, defaultdict
from flint import fmpz, nmod_poly
import sys

A = __import__("2026-12-13-raw-seven")
factors = {}


def record(pol, tag):
    assert tag
    hs = pol.factor()[1]
    ids = []
    for h, e in hs:
        assert e == 1 and h.degree() in (4, 6, 10)
        if h.leading_coefficient() < 0:
            h = -h
        key = tuple(h.coeffs())
        if key not in factors:
            factors[key] = [h, []]
        factors[key][1].append(tuple(tag))
        ids.append(h.degree())
    return sorted(ids)


def primes(a, b):
    for p in range(a | 1, b, 2):
        if fmpz(p).is_prime():
            yield p


def cycles(h):
    n = h.degree()
    full = long = swap = None
    for p in primes(401, 12001):
        f = nmod_poly([int(v % p) for v in h], p)
        if f.degree() != n or f.gcd(f.derivative()).degree() != 0:
            continue
        x = nmod_poly([0, 1], p)
        y = x
        nums = []
        for j in range(1, n + 1):
            y = pow(y, p, f)
            a = (y - x).gcd(f).degree() - sum(k for k in nums if j % k == 0)
            assert a % j == 0 and a >= 0
            nums.extend([j] * (a // j))
            if sum(nums) == n:
                break
        assert sum(nums) == n
        if nums == [n]:
            full = full or p
        if nums == [1, n - 1]:
            long = long or p
        if [v for v in nums if v % 2 == 0] == [2]:
            swap = swap or p
        if full and long and swap:
            return [int(v) for v in (full, long, swap)]
    raise AssertionError(n)


def characters(discs):
    # Insert a binary row of Legendre-symbol signs only when independent.
    basis = {}
    selected = []
    for p in primes(50021, 500000):
        row = 0
        for j, d in enumerate(discs):
            x = pow(int(d % p), (p - 1) // 2, p)
            if not x:
                break
            assert x in (1, p - 1)
            if x != 1:
                row |= 1 << j
        else:
            while row:
                c = row.bit_length() - 1
                if c not in basis:
                    basis[c] = row
                    selected.append(p)
                    break
                row ^= basis[c]
        if len(basis) == len(discs):
            break
    print("character rank", len(selected), len(discs), file=sys.stderr)
    assert len(selected) == len(discs)
    return selected


def combined(rows):
    classes = Counter()
    freq = Counter()
    signatures = []
    discs = []
    perm = []
    per_selection = Counter()
    for h, tags in factors.values():
        by_graph = defaultdict(list)
        for i, kind, slot, chosen in tags:
            by_graph[i].append((kind, slot, chosen))
        assert len(by_graph) == 1, (h.degree(), tags[:6])
        i = next(iter(by_graph))
        j, f = rows[i]
        groups = defaultdict(set)
        for kind, slot, chosen in by_graph[i]:
            groups[kind].update(chosen)
        for kind, index in groups.items():
            matrix = f if kind == "F" else j
            rank = A.Z([matrix[e] for e in sorted(index)]).rank()
            want = len(matrix[0]) // 3 + 1
            if rank != want:
                print(
                    "different rows", h.degree(), rank, want, tags[:5], file=sys.stderr
                )
            assert rank == want
        if len(groups) > 1:
            assert A.Z([j[e] for e in sorted(groups["F"] | groups["J"])]).rank() == 4
        slots = "".join(sorted(set(q[2] for q in tags)))
        classes[slots, h.degree()] += 1
        for slot in slots:
            per_selection[slot] += 1
        freq[h.degree()] += 1
        signatures.append(
            [i, h.degree(), slots, A.digest([hex(int(z)) for z in h]), sorted(tags)]
        )
        discs.append(h.discriminant())
    print("joint", len(factors), classes, per_selection, freq, file=sys.stderr)
    for h, _ in factors.values():
        perm.append(cycles(h))
    chars = characters(discs)
    return dict(
        count=len(factors),
        degrees=dict(sorted(freq.items())),
        overlap=[[k, n, v] for (k, n), v in sorted(classes.items())],
        rank=len(chars),
        characters=chars,
        cycle_digest=A.digest(perm),
        signatures=A.digest(signatures),
    )
