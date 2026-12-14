"""Angular averages with the split exterior weight at the pentagon."""

from itertools import product, groupby
from collections import defaultdict
from math import comb
from pathlib import Path
from struct import Struct
from tempfile import TemporaryDirectory
from hashlib import sha256
import subprocess, json, sys
import mass1095 as a
import pentagon as p


def angular(m, j, w):
    D = defaultdict(int)
    arms = p.full.gens()
    q4, u, z, R, S, Y = (arms[i] for i in (4, 6, 7, 11, 12, 14))
    if m == 1 and j == 1:
        w, r = divmod(w, q4 - R * Y)
        assert not r
    if j == 5 - m:
        w, r = divmod(w, z - S * Y if m == 1 else u)
        assert not r
    for v, c in w.terms():
        d0, d1, d2, l, e, x, g, h, q, H, K, A, B, L, T, N, y = map(int, v)
        p0, p1, p2, p3 = x, 0, g, 0
        s0, s1, s2, s3 = 0, x, 0, g
        if m == 1 and j == 1:
            p1 += 1
            s1 += 1
        if j == 3 - m:
            if m == 1:
                s3 += 2
            else:
                s2 += 2
        if j == 4 - m:
            s2 += 1
            s3 += 1
        if j == 5 - m:
            if m == 1:
                s3 += 1
                p3 += 1
            else:
                s2 += 1
                p2 += 1
        c = int(c)
        for (
            (l0, l1, l2, c0),
            (e0, e1, c1),
            (h0, h1, c2),
            (q0, q1, q2, c3),
            (y0, y1, y2, c4),
        ) in product(a.split(l), a.pair(e), a.pair(h), a.split(q), a.split(y)):
            weight = c * c0 * c1 * c2 * c3 * c4
            u0 = A + l2 + e1
            u1 = B + q2 + h1
            for I, J in ((s0 + l1 + e0, s1 + y1), (s2 + q1 + h0, s3 + y2), (u0, u1)):
                cost = (I + J + 1) * comb(I + J, I)
                assert a.L % cost == 0, (I, J, cost)
                weight *= a.L // cost
            D[
                (
                    l0,
                    q0,
                    y0,
                    p0 + l1,
                    p1 + e0 + y1,
                    p2 + q1,
                    p3 + h0 + y2,
                    H,
                    K,
                    L + l2,
                    N + q2,
                    T + e1 + h1,
                    u0 + u1,
                    d0,
                    d1,
                    d2,
                )
            ] += weight
    return a.V.from_dict(D)


def build_raw(path, m, coeff):
    out = [0, 0]
    for j, w in enumerate(coeff):
        index = int(j in (3 - m, 4 - m))
        out[index] += angular(m, j, p.restore(m, j, w))
    for index, v in enumerate(out):
        file = path / f"V{m}{index}.bin"
        fmt = Struct("<16Bq")
        with file.open("wb") as f:
            for u, c in v.terms():
                f.write(fmt.pack(*map(int, u), int(c)))
    return [len(x) for x in out]


def blocks(path, m, index):
    # Slice by the two end-row m exponents before substituting the full diagonals.
    raw = (path / f"V{m}{index}.bin").read_bytes()
    fmt = Struct("<16Bq")
    assert all(r[0] + r[13] <= 8 and r[1] + r[15] <= 8 for r in fmt.iter_unpack(raw))
    for i in range(0, 9):
        for k in range(0, 9):
            D = defaultdict(int)
            for r in fmt.iter_unpack(raw):
                a0 = i - r[0]
                a1 = k - r[1]
                if 0 <= a0 <= r[13] and 0 <= a1 <= r[15]:
                    key = (i, k) + r[2:13] + (r[13] - a0, r[14], r[15] - a1)
                    D[key] += r[16] * comb(r[13], a0) * comb(r[15], a1)
            if D:
                v = a.V.from_dict(dict(D))
                del D
                x = list(a.X)
                r, s, t, u = x[9:13]
                x[7] += r * t
                x[8] += s * t
                x[13] = x[3] + x[7] + r * (u + s)
                x[14] = x[2] + x[4] + x[6] + x[7] + x[8] + t * u
                x[15] = x[5] + x[8] + s * (u + r)
                yield v.compose(*x)


def expand(b, index):
    def stream():
        for i in range(len(b)):
            e = tuple(map(int, b.monomial(i)[:13]))
            yield e[:9], e[9:], int(b.coefficient(i))

    for k, g in groupby(stream(), lambda y: y[0]):
        d = 20 - index - sum(k)
        vals = {u: c for _, u, c in g}
        assert all(sum(u) == 2 * d - 9 for u in vals)
        z = a.Z.from_dict(vals)
        if d <= 8:
            z *= a.M ** (8 - d)
        else:
            z, r = divmod(z, a.M ** (d - 8))
            assert not r
        # The last c exponent includes the exterior split Jacobian.
        z *= a.Z.gens()[3]
        for u, c in z.terms():
            yield a.entry.pack(*k, *map(int, u), int(c))


def generate(path, m, index):
    out = path / f"chord{m}{index}.zst"
    temporary = out.with_suffix(".tmp")
    h = sha256()
    n = 0
    with subprocess.Popen(
        ["zstd", "-q", "-f", "-3", "-T1", "-o", str(temporary)], stdin=subprocess.PIPE
    ) as proc:
        for v in blocks(path, m, index):
            for record in expand(v, index):
                h.update(record)
                proc.stdin.write(record)
                n += 1
            del v
            print("angular", m, index, n, file=sys.stderr, flush=True)
        proc.stdin.close()
        assert proc.wait() == 0
    temporary.replace(out)
    return dict(index=index, angular_terms=n, angular_sha256=h.hexdigest())


def archive(path, m, j):
    h = sha256()
    n = 0
    with subprocess.Popen(
        ["zstd", "-dc", str(path / f"chord{m}{j}.zst")], stdout=subprocess.PIPE
    ) as proc:
        for buf in iter(lambda: proc.stdout.read(1 << 20), b""):
            n += len(buf)
            h.update(buf)
        assert proc.wait() == 0
    assert n % a.entry.size == 0
    return dict(index=j, angular_terms=n // a.entry.size, angular_sha256=h.hexdigest())


def transfer(path, m, j, counts):
    # Reuse the exact path calculation, changing just input transport and allocation.
    raw = (p.here / "mass1095.cpp").read_text()
    raw = raw.replace(
        "kernel ? 2700000 : 8900000", str(counts[1] if j else counts[0] + 2 * counts[1])
    )
    raw = (
        raw.replace('fopen(("chord"', 'popen(("zstd -dc chord"')
        .replace('.bin").c_str(), "rb");', '.zst").c_str(), "r");')
        .replace("    fclose(f);", "    assert(pclose(f)==0);")
    )
    assert "popen(" in raw and "pclose(" in raw and "2700000" not in raw
    src = path / "exchange1196.cpp"
    src.write_text(raw)
    exe = path / "exchange1196"
    subprocess.run(["g++", "-std=c++17", "-O3", str(src), "-o", str(exe)], check=True)
    with (path / f"statistics{m}{j}").open("w") as f:
        subprocess.run([str(exe), str(m), str(j)], cwd=path, stdout=f, check=True)


def table(path, m, j):
    q = archive(path, m, j)
    stats = list(map(int, (path / f"statistics{m}{j}").read_text().split()))
    result = path / f"later{m}{j}.bin"
    assert len(stats) == 8 and result.stat().st_size % 16 == 0
    q.update(
        initial_positive=stats[0],
        first_positive=stats[1],
        first_negative=stats[2],
        first_moves=stats[3],
        second_moves=stats[4],
        final_positive=stats[5],
        final_negative=result.stat().st_size // 16 - stats[5],
        positive_weight=stats[6],
        negative_weight=stats[7],
        final_sha256=a.digest(result),
    )
    return q


def main(path):
    coeff = [p.proposal(path, m) for m in (1, 2)]
    assert json.loads(json.dumps(p.verify(path, coeff))) == json.loads(
        (p.here / "pentagon.json").read_text()
    )
    file = p.here / "mass1196.json"
    old = json.loads(file.read_text()) if file.exists() else {}
    results = {}
    for m in (1, 2):
        if str(m) in old:
            try:
                verified = [table(path, m, j) for j in (0, 1)]
                if verified == old[str(m)]:
                    results[str(m)] = verified
                    continue
            except (OSError, AssertionError):
                pass
        build_raw(path, m, coeff[m - 1])
        info = [generate(path, m, index) for index in (0, 1)]
        for j in (0, 1):
            transfer(path, m, j, [row["angular_terms"] for row in info])
        results[str(m)] = [table(path, m, j) for j in (0, 1)]
    return results


if __name__ == "__main__":
    with TemporaryDirectory() as d:
        print(
            json.dumps(
                main(Path(sys.argv[1] if len(sys.argv) > 1 else d).resolve()), indent=2
            )
        )
