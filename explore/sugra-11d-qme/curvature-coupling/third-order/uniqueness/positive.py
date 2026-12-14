"""Total-momentum quotient dimensions by Weyl sums at seventeenth roots."""

from pathlib import Path
import subprocess
import hashlib
import sys
from collections import Counter
from itertools import combinations, permutations
from math import comb, prod
import json

from bounds import orders, partitions, symmetric, jet_dimension


def shapes():
    for n in range(8, 16):
        for s in range(6):
            for b in range(16 - n):
                for word in partitions(5 + 2 * s - b):
                    if len(word) != n:
                        continue
                    w = sum(i % 2 for i in word)
                    assert (1 + w - b) // 2 + n - w + bool(s) + b + 4 < 17, (n, s, b, w)
                    yield (n, s, b, w), b, tuple(Counter(word).items())


def compute():
    g = 17
    profiles = list(shapes())
    max_i = max(i for _, _, word in profiles for i, _ in word)
    cap = 0
    for (_, s, _, _), b, word in profiles:
        cap += (
            comb(5, s) * symmetric(10, b) * prod(jet_dimension(i, m) for i, m in word)
        )
    bound = cap * (1 + g) * 2**20 * (comb(g, 5) // g)
    assert bound > 5 * symmetric(5, max_i + 3)
    digits = bound.bit_length() + 1
    mask = (1 << digits) - 1
    mod = (1 << (g * digits)) - 1
    unit = [1 << (digits * i) for i in range(g)]

    def coefficients(a):
        return [(a >> (digits * i)) & mask for i in range(g)]

    def powers(a, k, exterior=False):
        result = [1] + [0] * k
        for i, t in enumerate(coefficients(a)):
            if not t:
                continue
            terms = [
                (comb(t, j) if exterior else symmetric(t, j)) * unit[i * j % g]
                for j in range(k + 1)
            ]
            for j in range(k, 0, -1):
                result[j] = sum(terms[b] * result[j - b] for b in range(j + 1)) % mod
        return result

    # Reuse each initial product of powers in the partition sums.
    prefixes = {(): 0}
    steps = []
    terms = []
    for key, b, word in profiles:
        for i in range(1, len(word) + 1):
            if word[:i] not in prefixes:
                prefixes[word[:i]] = len(prefixes)
                steps.append((prefixes[word[: i - 1]], *word[i - 1]))
        terms.append((key, b, prefixes[word]))
    maxima = Counter()
    for _, i, m in steps:
        maxima[i] = max(maxima[i], m)
    totals = Counter()
    for z in combinations(range(g), 5):
        if sum(z) % g:
            continue
        v = sum(unit[i] for i in z)
        u = sum(unit[-i] for i in z)
        h = powers(v, (max_i + 2) // 2 + 2)
        jets = {}
        for i, k in maxima.items():
            j, vector = orders(i)
            a = h[j] * u - h[j - 1] if vector else h[j + 1] * v - h[j + 2]
            jets[i] = powers(a % mod, k, vector)
        f = powers(sum(unit[-(i + j) % g] for i, j in combinations(z, 2)), 7)
        trans = powers(u, 5, True)
        ker = [1] + [0] * (g - 1)
        for i, j in permutations(z, 2):
            ker = [k - ker[(a - i + j) % g] for a, k in enumerate(ker)]
        low = min(ker)
        weyl = sum((k - low) * v for k, v in zip(ker, unit))
        values = [1]
        for parent, i, m in steps:
            values.append(values[parent] * jets[i][m] % mod)
        pieces = Counter()
        for key, b, index in terms:
            pieces[key, b] += values[index]
        for (key, b), a in pieces.items():
            totals[key] += a * f[b] * trans[key[1]] * weyl
    result = []
    cnt = Counter()
    for n, _, b, w in sorted(set((n, 0, b, w) for n, s, b, w in totals)):
        dims = []
        for s in range(6):
            a = coefficients(totals[n, s, b, w] % mod)
            assert len(set(a[1:])) == 1
            d, r = divmod(a[0] - a[1], g**4)
            assert not r and d >= 0
            dims.append(d)
        q = sum(d * (-1 if s % 2 == 0 else 1) for s, d in enumerate(dims))
        assert q >= 0
        cnt[n, b] += q
        result.append(dict(n=n, w=w, b=b, dimensions=dims, quotient=q))
    grouped = {n: [cnt[n, b] for b in range(16 - n)] for n in range(8, 16)}
    return dict(
        profiles=len(profiles), bits_per_digit=digits, rows=result, grouped=grouped
    )


def minor(binary, k, expected=None):
    path = Path(__file__).with_name(f"positive{k}.txt")
    data = path.read_bytes()
    c, n = map(int, data.splitlines()[0].split())
    assert c == k
    cmd = [binary] + (["--sample"] if expected else [])
    values = list(map(int, subprocess.check_output(cmd, input=data).split()))
    block = dict(rank=n, initial=values[:36], sha256=hashlib.sha256(data).hexdigest())
    if expected:
        assert len(values) == 36
        for key, val in block.items():
            assert val == expected[key]
        block["determinant"] = expected["determinant"]
    else:
        assert len(values) == 37
        block["determinant"] = values[-1]
    assert 0 < block["determinant"] < 1009
    return block


if __name__ == "__main__":
    assert sys.argv[2:] in ([], ["--sample"])
    check = (
        json.loads(Path(__file__).with_suffix(".json").read_text())
        if sys.argv[2:]
        else {}
    )
    proof = compute()
    c = proof["grouped"]
    proof["twelve_in"] = inc = minor(sys.argv[1], 3, check.get("twelve_in"))
    proof["twelve_out"] = out = minor(sys.argv[1], 2, check.get("twelve_out"))
    assert c[12][2] - inc["rank"] - out["rank"] == 51
    assert inc["rank"] == c[12][3]
    proof["relative_upper"] = {
        n
        + 5: sum(c[n + b][b] for b in range(1 + (15 - n) // 2))
        - (inc["rank"] if n in (9, 10) else 0)
        - (out["rank"] if n in (10, 11) else 0)
        for n in range(8, 14)
    }
    assert proof["relative_upper"][15] == c[10][0] + c[11][1] + 51
    if check:
        assert json.loads(json.dumps(proof)) == check
        print("Characters, file hashes and 72 matrix entries passed (sample only).")
    else:
        print(json.dumps(proof, indent=2))
