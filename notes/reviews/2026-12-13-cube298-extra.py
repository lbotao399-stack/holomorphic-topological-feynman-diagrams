"""Independent first-current checks on the two extra inputs of cube 298."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from importlib import import_module
from itertools import combinations, product
from pathlib import Path
import gc, gzip, json, sys
from flint import fmpq as Q, fmpq_mat as MM

u = import_module("2026-12-13-cube298-euler")
from cube_first import polynomial, trees, D, PAIRS, edge, HERE

P, K = u.pivot.P, u.pivot.K


def dual():
    want = polynomial()
    ctx = want.context()
    T = ctx.gens()

    def derivative(a, b):
        if a == b:
            return 0
        extra = (a, b)
        forests = Counter(
            tuple(int(i in t) for i in range(12)) for t in trees((*D, extra)) if 12 in t
        )
        return ctx.from_dict(dict(forests))

    test = sum(
        T[PAIRS.index(edge(4, i))]
        * (derivative(2, i) + derivative(0, 4) - derivative(2, 4) - derivative(0, i))
        for i in (0, 1, 3)
    )
    assert test == 2 * want
    return len(want)


def emit(path):
    check = json.loads((HERE / "cube_first.json").read_bytes())
    digest = sha256()
    second = sha256()
    terms = {}
    for line in gzip.open(path, "rb"):
        value, a, w = json.loads(line)
        if value != "F":
            second.update(line)
        if value == "T":
            terms[tuple(a)] = w
        if value == "F":
            digest.update(line)
            powers = dict(zip(PAIRS, a, strict=True))
            yield powers, (w, 0)
        elif value == "D":
            for i in (0, 1, 3):
                p = Counter(dict(zip(PAIRS, a, strict=False)))
                p[edge(4, i)] += 1
                for j, k in product([2, 0], [i, 4]):
                    if j == k:
                        continue
                    out = p.copy()
                    out[edge(j, k)] -= 1
                    coeff = (-1 if (j == 0) ^ (k == 4) else 1) * (p[edge(4, i)] - 1)
                    yield out, (0, coeff * w)
    assert digest.hexdigest() == check["slot34"]["sha256"]
    assert second.hexdigest() == check["exterior"]["sha256"]
    assert terms == {tuple(map(int, x)): int(v) for x, v in polynomial().terms()}


def write(bucket, k, x, y):
    if k in bucket:
        a, b = bucket[k]
        bucket[k] = (a + x, b + y)
    else:
        bucket[k] = (x, y)


def source(path):
    maps = [[0, 1, 2, 3, 4, 5, 6], [2, 1, 0, 3, 5, 4, 6]]
    maps += [[v[i] for i in (0, 3, 2, 1, 4, 5, 6)] for v in maps]
    perm = [[K[v[i]][v[j]] for i, j in P] for v in maps]
    tally = {}
    for z, (x, y) in emit(path):
        assert sum(z.values()) == 40
        t = [z.get((a, b), 0) for a, b in P]
        for v in range(6):
            t[K[v][6]] = 16 - sum(t[i] for i in K[v][:6] if i >= 0)
        assert sum(t) == 56
        k = min(bytes(8 + t[i] for i in p) for p in perm)
        write(tally, k, x, y)
    return tally


def crossed(path, store):
    tally = source(path)
    cells = [{} for _ in range(8)]

    def decode(w):
        return tuple(i - 8 for i in w)

    def code(w):
        return bytes(i + 8 for i in w)

    starts = steps = 0
    terminal = {}
    while tally:
        k, (x, y) = tally.popitem()
        if not (x or y):
            continue
        t = decode(k)
        u.valid(t)
        H = next(
            h
            for h in sorted((4, 5), key=lambda m: -t[K[m][6]])
            if t[K[h][2 if h == 4 else 0]] == 0 and u.pivot.choose(t, h) is not None
        )
        n = -t[K[H][6]]
        assert 0 <= n <= 7
        cells[n][bytes([H]) + k] = (Q(x), Q(y))
        starts += 1
    for n in reversed(range(8)):
        while cells[n]:
            k, (x, y) = cells[n].popitem()
            if not (x or y):
                continue
            H = k[0]
            t = decode(k[1:])
            i = u.pivot.choose(t, H)
            if i == -1:
                assert not t[K[H][6]] or sum(t[k] > 0 for k in K[H] if k >= 0) <= 3
                order = [H, 9 - H, 6, 2 if H == 4 else 0, 0 if H == 4 else 2]
                key = min(
                    code(t[K[v[i]][v[j]]] for i, j in P)
                    for v in (order + [1, 3], order + [3, 1])
                )
                write(terminal, key, x, y)
            else:
                steps += 1
                for a, m, d in u.fresh(t, H, i):
                    q = Q(m, d)
                    write(cells[n - 1], bytes([H]) + code(a), q * x, q * y)
        print(n, steps, len(terminal), file=sys.stderr, flush=True)
    u.pivot.choose.cache_clear()
    result = {}
    for j, label in enumerate("FD"):
        digest = sha256()
        rows = 0
        with gzip.open(store / label / "pivot.gz", "rb") as src:
            for raw in src:
                digest.update(raw)
                a, b = raw.decode().split()
                k = code(map(int, a.split(",")))
                z = terminal[k]
                assert z[j] and z[j] == 112 * Q(b)
                terminal[k] = (z[0] if j else 0, 0 if j else z[1])
                rows += 1
        result[label] = dict(terms=rows, sha256=digest.hexdigest())
    assert not any(x or y for x, y in terminal.values())
    return dict(dual_transfer=dual(), starts=starts, steps=steps, terminal=result)


def characters():
    E = list(
        map(
            tuple,
            json.loads((HERE.parent / "fiveloop/enum_d3.json").read_bytes())["bulk3"][
                298
            ]["edges"],
        )
    )
    maps = [
        [0, 1, 3, 2, 5, 4, 6, 7, 9, 8, 10, 11],
        [1, 0, 4, 5, 2, 3, 7, 6, 8, 9, 11, 10],
    ]
    K, F, D, h = [[int(i == j) for j in range(4)] for i in range(4)]

    def add(x, y, sgn=1):
        return [a + sgn * b for a, b in zip(x, y)]

    def solve(q, extra):
        w = [0] * 8 + q
        R = [
            [int(a == j) - int(b == j) for a, b in E] + [z, 0, 0, 0]
            for j, z in enumerate(w)
        ]
        for m in maps:
            i = next(i for i in range(12) if w[i])
            z = w[m[i]] * w[i]
            assert all(w[m[i]] == z * w[i] for i in range(12))
            for j, (a, b) in enumerate(E):
                p = [0] * 20
                p[j] = z
                x, y = m[a], m[b]
                p[E.index(tuple(sorted((x, y))))] -= 1 if x < y else -1
                R.append(p)
        assert MM(R).rank() == 16 - len(extra)
        R.extend([int(i == j) for i in range(16)] + v for j, v in extra.items())
        M, r = MM([list(map(str, row)) for row in R]).rref()
        assert r == 16
        return [[Fraction(str(x)) for x in y[16:]] for y in M.tolist()[:16]]

    Z = solve([1, 1, -1, -1], {})
    Y = solve([0, 0, 1, -1], {0: D, 15: h})
    X = solve([1, -1, 0, 0], {11: add(add(Y[11], Z[11]), F, -2)})
    coeff = []
    pre = json.loads((HERE / "cube_first.json").read_bytes())["tensor"]
    for j, (x, y, z) in enumerate(zip(X, Y, Z)):
        assert y[1] == z[1] == x[2] == z[2] == 0
        part = [
            [(r + s) / 2 for r, s in zip(add(y, z), a)] for a in [x, [-v for v in x]]
        ] + [y]
        for v, s in zip(part, pre[j]):
            assert list(map(Fraction, s)) == [v[0] + Fraction(3, 8) * v[3], v[1], v[2]]
        coeff.append(part)
    assert sum(bool(a[1]) for row in coeff for a in row) == 16
    # Mark all edge cuts induced by four-colour assignments extending the source colours.
    padded = bytearray(65536)
    for v in product(range(4), repeat=8):
        b = v + (0, 1, 2, 3)
        padded[sum(1 << i for i, (x, y) in enumerate(E) if b[x] != b[y])] = 1
    for j in range(16):
        for mask in range(65536):
            if mask & (1 << j):
                padded[mask] |= padded[mask ^ (1 << j)]
    uv = [(row[0][1], row[0][2]) for row in coeff]
    pairs = [
        (i, j)
        for i, j in combinations(range(16), 2)
        if uv[i][0] * uv[j][1] != uv[i][1] * uv[j][0]
    ]
    short = [sum(1 << s for s in p) for p in pairs]
    padcounts = [0] * 17
    necessary = []
    for n, flag in enumerate(padded):
        if flag and any(n & c == c for c in short):
            padcounts[n.bit_count()] += 1
            if n.bit_count() == 6:
                necessary.append([i for i in range(16) if n & (1 << i)])
    assert len(pairs) == 60 and not any(padcounts[:6]) and len(necessary) == 36

    def enc(row):
        return {k: str(w) for k, w in zip("KFDh", row) if w}

    tensor = [[enc(x) for x in row] for row in coeff]
    out = dict(
        pairs=list(map(list, pairs)),
        padded=padcounts,
        six=sorted(necessary),
        u=[str(x) for x, y in uv],
        v=[str(y) for x, y in uv],
    )
    return tensor, out


def summarize(path, data, parts):
    tensor, out = characters()
    reference = json.loads((u.cube / "currents/result.json").read_bytes())
    doc = reference["tensor"]
    assert out == doc["supports"] and tensor == doc["weighted"]
    rows = {"K": json.loads((u.cube / "result.json").read_bytes())["total"]["channels"]}
    for ch in "FD":
        r = reference[ch]
        assert (
            data["terminal"][ch]["sha256"]
            == reference["pivot"]["receipts"][ch]["sha256"]
        )
        total = Counter()
        for a, b in zip(parts[ch], r["parts"], strict=True):
            assert all(a[k] == b[k] for k in ("name", "rows"))
            with gzip.open(path / ch / (a["name"] + ".plane.gz"), "rt") as source:
                _, original = json.load(source)
            assert b["digest"] == u.u.digest(original)
            assert a["digest"] == u.u.digest(sorted(original))
            del original
            total.update({k: Fraction(w) for k, w in a["moment_basis"].items()})
        assert all(not x for k, x in total.items() if k.startswith("J"))
        rows[ch] = u.clean(total)
        assert rows[ch] == r["total"]["moment_basis"] == r["total"]["channels"]
    columns = sorted(set().union(*rows.values()))
    mat = MM([[row.get(k, "0") for k in columns] for row in rows.values()])
    assert mat.rank() == 3
    rows["h"] = {k: str(Fraction(v) * Fraction(3, 8)) for k, v in rows["K"].items()}
    for a, b in zip(tensor, doc["currents"], strict=True):
        for c, d in zip(a, b, strict=True):
            actual = Counter()
            for key, n in c.items():
                actual.update(
                    {s: Fraction(n) * Fraction(q) for s, q in rows[key].items()}
                )
            assert u.clean(actual) == d
    return dict(
        crossed=data, parts=parts, rows=rows, character_ranks=[15, 14, 16], supports=out
    )


def replay(archive):
    data = crossed(archive / "slot.gz", archive)
    gc.collect()
    master, _ = u.u.signed.cascade.calibration()
    parts = {k: [] for k in "FD"}
    for i in range(8):
        if i == 1:
            u.enlarge(*master)
        for ch in "FD":
            name = "products" if not i else f"path{i}"
            with gzip.open(archive / ch / (name + ".plane.gz"), "rt") as inp:
                _, rows = json.load(inp)
            z = u.u.base.integrate(rows, master, name)
            basis, value = u.translate(z.pop("channels"))
            parts[ch].append(dict(name=name, **z, moment_basis=basis, channels=value))
            u.u.report("verified", ch, name, value)
            del rows
            gc.collect()
    return summarize(archive, data, parts)


if __name__ == "__main__":
    print(json.dumps(replay(Path(sys.argv[1])), indent=2))
