"""Independent checks on streamed Wagner archives including second moments."""

import argparse
from collections import Counter
from functools import cache, lru_cache
from hashlib import sha256
from importlib import import_module
from itertools import combinations_with_replacement, product
from math import factorial, prod
from pathlib import Path
from tempfile import TemporaryDirectory
from struct import pack
import json, gzip, zlib, gc, resource, sys, time
from flint import fmpq as Q, fmpq_mat as Matrix

signed = import_module("2026-12-13-wagner-signed")
base = signed.base
check, digest = base.check, base.digest
start = time.monotonic()


def report(*args):
    print(
        round(time.monotonic() - start, 1),
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        *args,
        file=sys.stderr,
        flush=True,
    )


def source(path, proof):
    """Verify the original currents by two inverse charts and census the input powers."""
    i = proof["index"]
    row, rec = json.loads(path.read_bytes())
    info = base.scalar(i, row, rec)
    check(
        info["digest"] == proof["scalar_sha256"]
        and info["terms"] == proof["scalar_terms"]
        and rec["denominator"] == proof["denominator"],
        "Original",
    )
    edges = rec["core_edges"]
    x, y = proof["pair"]
    order = x, y, proof["spectator"]
    slots = [[j for j, e in enumerate(edges) if v in e] for v in order]
    check(
        sorted((*proof["anchors"], *order)) == sorted(set(sum(edges, [])))
        and list(map(len, slots)) == [4, 4, 3],
        "Charges",
    )
    bins = Counter()
    signs = Counter()
    for p, _ in rec["terms"]:
        a, b, c = (16 - sum(8 - p[j] for j in side) for side in slots)
        signs[a + b, int(a < 0 and b < 0)] += 1
        bins[tuple(sorted((c, *(8 - p[j] for j in slots[2]))))] += 1
    check(
        dict(bins)
        == {tuple(v["charges"]): v["terms"] for v in proof["parts"] if "charges" in v},
        "Bins",
    )
    info.update(
        spectator_classes=len(bins),
        least_spectator=min(k[0] for k in bins),
        paired=sorted([u, v, n] for (u, v), n in signs.items()),
    )
    return info


def operator(m):
    """Inverse interpolation of the signed-axis average, with independent mean and variance."""
    pins = [(x, y) for x in range(m + 1) for y in range(1, m + 2 - x)]
    shifts = [
        tuple(t.count(i) for i in range(3))
        for t in combinations_with_replacement(range(3), m)
    ]

    def monomial(x, r, v):
        return (x * x + r * r) ** v[0] * ((x - 1) ** 2 + r * r) ** v[1]

    inv = Matrix([[monomial(x, r, v) for v in shifts] for x, r in pins]).inv()

    def mean(x, r, y, s):
        return Q(
            sum(
                ((x - y) ** 2 + r * r + s * s + sign * 2 * r * s * (axis == 0)) ** m
                for axis in range(15)
                for sign in (-1, 1)
            ),
            30,
        )

    values = Matrix([[mean(x, r, y, s) for y, s in pins] for x, r in pins])
    table = inv * values * inv.transpose()
    return [
        (u, v, table[i, j])
        for i, u in enumerate(shifts)
        for j, v in enumerate(shifts)
        if table[i, j]
    ]


OPS = [operator(i) for i in range(3)]


class Comparison:
    """Store every independent endpoint expansion line, keeping the entire key."""

    def __init__(self, t):
        self.folder = Path(t)
        self.streams = {}

    def __getitem__(self, k):
        return 0

    def __setitem__(self, key, value):
        raw = signed.pinned(key)
        h = raw[0]
        tag = h, zlib.crc32(raw) % 4 if h >= 3 else 0
        if tag not in self.streams:
            self.streams[tag] = gzip.open(self.folder / str(tag), "wb", compresslevel=1)
        check(b"\n" not in raw, key)
        self.streams[tag].write(raw + str(value).encode() + b"\n")

    def compare(self, archive, proof):
        for f in self.streams.values():
            f.close()
        check(
            set(self.streams) == {(s["h"], s["k"]) for s in proof["endpoint_files"]},
            "Buckets",
        )
        totals = Counter()
        for s in proof["endpoint_files"]:
            tag = s["h"], s["k"]
            tmp = self.folder / str(tag)
            cnt = Counter()
            with gzip.open(tmp, "rb") as lines:
                for line in lines:
                    cnt[line[:11]] += Q(line[11:-1].decode())
            tmp.unlink()
            code = sha256()
            count = 0
            with gzip.open(archive / s["name"], "rb") as lines:
                for line in lines:
                    code.update(line)
                    h, a, b, w = json.loads(line)
                    key = pack("11b", h, *a, *b)
                    check(
                        h == s["h"] and key == signed.pinned((h, tuple(a), tuple(b))),
                        "Pin order",
                    )
                    check(cnt.pop(key) == Q(w) * proof["denominator"], (h, a, b))
                    count += 1
            check(not any(cnt.values()), "Remaining path coefficients")
            check(
                code.hexdigest() == s["sha256"] and count == s["count"], "Endpoint part"
            )
            totals[tag[0]] += count
            report("Compared", tag, count)
        check(sum(totals.values()) == proof["endpoint_terms"], "Endpoint total")
        return dict(
            counts=sorted(totals.items()), digest=digest(proof["endpoint_files"])
        )


@lru_cache(75000)
def factor(a, b, h):
    """A canonical triple pair before the independent real integral."""
    check(
        sum(a) == sum(b) == 16 - h
        and max(a + b) <= 7
        and max(x + y + h for x, y in zip(a, b)) <= 15,
        (a, b, h),
    )
    if h > 0 and (min(a) > 0 or min(b) > 0):
        return base.canonical(a, b, h)
    return a, b, h


def two(a, b, c, d, h, w, k, cut):
    if a[k]:
        a, b = b, a
    m = -b[k]
    check(m in (0, 1, 2) and not a[k], (a, b))
    rows = tuple(r for r in range(4) if r != k)
    u, t, x = (tuple(z[r] for r in rows) for z in (a, b, c))
    y = tuple(d[base.PAIRS.index(tuple(sorted((r, k))))] for r in rows)
    for l, r, p in OPS[m]:
        left = tuple(i - j for i, j in zip(t, l))
        right = tuple(i - j for i, j in zip(y, r))
        cut[factor(u, left, h), factor(x, right, c[k])] += p * w
    return ("2pt", "moment", "moment2")[m]


def records(arc, proof):
    counts = Counter()
    points = Counter()
    cut = Counter()
    least = 16
    lowest = 16
    all_codes = []
    with TemporaryDirectory(dir=arc) as tmp:
        pairs = Comparison(tmp)
        for part in proof["parts"]:
            number = 0
            code = sha256()
            src = arc / f"{proof['index']}.terms.{part['name']}.jsonl.gz"
            with gzip.open(src, "rb") as lines:
                for line in lines:
                    code.update(line)
                    number += 1
                    A, B, C, D, h, v = json.loads(line)
                    a, b, c, d = tuple(A), tuple(B), tuple(C), tuple(D)
                    least = min(least, base.full_condition(a, b, c, d, h))
                    low = min(x + y for x, y in zip(a, b))
                    lowest = min(low, lowest)
                    w = Q(v)
                    if not h:
                        counts["prod"] += 1
                        if sorted(a) > sorted(b):
                            a, b = b, a
                        cols = sorted((c[j], a[j], b[j], j) for j in range(4))
                        s, t, u, _ = (v[3] for v in cols)
                        i, j = [
                            d[base.PAIRS.index(tuple(sorted((r, u))))] for r in (s, t)
                        ]
                        x, y, z, _ = map(tuple, zip(*cols))
                        for pt in base.POINTS:
                            points[pt] += (
                                w
                                * base.monomial(i, j, pt)
                                * base.triangle(x, pt)
                                * base.triangle(y, pt)
                                * base.triangle(z, pt)
                            )
                    elif low > 0:
                        counts["path"] += 1
                        base.push_pair(a, b, c, d, h, w, pairs, points)
                    else:
                        empty = next((j for j in range(4) if a[j] == b[j] == 0), None)
                        if empty is not None:
                            counts[two(a, b, c, d, h, w, empty, cut)] += 1
                            continue
                        if low < 0:
                            choice = next(
                                (
                                    (x, y, k)
                                    for x, y in ((a, b), (b, a))
                                    for k in range(4)
                                    if x[k] == 0 and y[k] > 0
                                ),
                                None,
                            )
                            if choice is None:
                                k = next(
                                    k
                                    for k in range(4)
                                    if 0 in (a[k], b[k]) and a[k] + b[k] < 0
                                )
                                counts[two(a, b, c, d, h, w, k, cut)] += 1
                                continue
                            x, y, k = choice
                            r = (k,) + tuple(j for j in range(4) if j != k)
                            a, b, c = (tuple(z[j] for j in r) for z in (x, y, c))
                            d = tuple(
                                d[base.PAIRS.index(tuple(sorted((r[i], r[j]))))]
                                for i, j in base.PAIRS
                            )
                        counts["path"] += 1
                        base.push_pair(a, b, c, d, h, w, pairs, points)
            check(
                code.hexdigest() == part["terminal_sha256"]
                and number == part["terminal_terms"],
                "Stream",
            )
            all_codes.append((part["name"], number, code.hexdigest()))
            report("Terminal", part["name"], number, len(cut))
        check(
            counts == proof["sectors"]
            and sum(counts.values()) == proof["terminal_terms"],
            "Counts",
        )
        check(least > 0 and lowest >= -2, "Bounds")
        endpoint = pairs.compare(arc, proof)
    products = json.loads((arc / f"{proof['index']}.products.json").read_bytes())
    check(
        len(products) == proof["product_rows"]
        and digest(sorted(products)) == proof["products_sha256"],
        "Products",
    )
    info = dict(
        counts=dict(counts),
        triple_margin=least,
        least_paired_sum=lowest,
        digest=digest(all_codes),
        endpoints=endpoint,
        formal=base.angular(points, products, proof["denominator"]),
    )
    return info, [[*k, str(w)] for k, w in sorted(cut.items()) if w]


def prepare(arc, original):
    i = int(original.name.split(".")[0])
    proof = json.loads((arc / f"{i}.prepared.json").read_bytes())
    check(i == proof["index"], "Identity")
    chart = source(original, proof)
    gc.collect()
    report("Source", i, chart)
    test, direct = records(arc, proof)
    return dict(
        index=i, source=chart, terminal=test, prepared=digest(proof), direct=direct
    )


def bubble(i, j):
    g = base.g
    check(0 < i < 8 and 0 < j < 8 and i + j > 8, (i, j))
    return Q(g(8 - i) * g(8 - j) * g(i + j - 8), g(i) * g(j) * g(16 - i - j))


def scalar_factor(key, bank):
    """Use one independently integrated triangle, including the rational two-point edge cases."""
    a, b, h = key
    if h <= 0:
        check(h >= -2, key)
        value = sum(
            v * bubble(a[0] - u[0], a[1] - u[1]) * bubble(b[0] - t[0], b[1] - t[1])
            for u, t, v in OPS[-h]
        )
        return {"1": value}
    if min(b) <= 0:
        check(min(a) <= 0, key)
        k = next(k for k in range(3) if a[k] <= 0)
        check(b[k] > 0, key)
        i, j = (i for i in range(3) if i != k)
        poly = base.coefficients((a[i], a[j], h, a[k]))
        return {"1": sum(v * bubble(b[i] + u, b[j] + t) for (u, t), v in poly.items())}
    poly, x, y, d = base.terminal.ep.star.star(8, b[0], b[1], h)
    rows = []
    for powers, v in poly.terms():
        i, j, s, t, m = map(int, powers)
        u = i - x - a[0]
        r = j - y - a[1]
        rows.append(
            [
                u,
                r,
                u,
                r,
                2 * d + m - 14,
                m,
                s,
                t,
                "",
                str(-v * Q(factorial(7), factorial(14))),
            ]
        )
    result = base.integrate(rows, bank, key)
    check(set(result["channels"]) <= {"1", "z3"}, key)
    return {k: Q(v) for k, v in result["channels"].items()}


def direct(scan, proof, bank):
    table = {}
    answer = Counter()

    def unpack(label):
        a, b, h = label
        key = tuple(a), tuple(b), h
        if key not in table:
            table[key] = scalar_factor(key, bank)
        return table[key]

    for left, right, w in scan["direct"]:
        for i, u in unpack(left).items():
            for j, v in unpack(right).items():
                k = "*".join(x for x in (i, j) if x != "1") or "1"
                answer[k] += Q(w) * u * v
    channels = {
        k: str(w / (proof["denominator"] * factorial(7)))
        for k, w in answer.items()
        if w
    }
    check(
        channels == proof["two_point"],
        ("Two-point products", channels, proof["two_point"]),
    )
    record = {
        str(key): {k: str(x) for k, x in row.items()} for key, row in table.items()
    }
    return dict(
        channels=channels,
        factors=len(table),
        products=len(scan["direct"]),
        witness=digest(record),
    )


def aggregate(arc, proof):
    """Read back every bucket, sum its formal Laurent terms and verify exact equality."""
    track = Counter()
    for spec, mark in zip(
        proof["endpoint_files"], proof["endpoint"]["by_bucket"], strict=True
    ):
        with gzip.open(arc / (spec["name"] + ".result.gz"), "rb") as f:
            entry, rows = json.load(f)
        check(
            entry == mark
            and entry["source"] == spec["sha256"]
            and entry["digest"] == digest(rows),
            "Endpoint result",
        )
        for row in rows:
            track[tuple(row[:-1])] += Q(row[-1])
    return [[*k, str(v)] for k, v in sorted(track.items()) if v]


def finish(arc, scan, bank):
    i = scan["index"]

    def get(name):
        return json.loads((arc / f"{i}.{name}.json").read_bytes())

    proof = get("wagner")
    prep = get("prepared")
    check(
        digest(prep) == scan["prepared"]
        and all(proof[k] == v for k, v in prep.items()),
        "Prepared data",
    )
    check(all(prep[k] == v for k, v in get("reduced").items()), "Reduced data")
    parts = proof["parts"]
    check(
        parts[-1]["name"] == "all"
        and all(t["scalar_sha256"] == proof["scalar_sha256"] for t in parts),
        "Original source",
    )
    check(
        sum(t["terms"] for t in parts[:-1]) == proof["scalar_terms"]
        and sum(t["terminal_terms"] for t in parts) == proof["terminal_terms"],
        "Term counts",
    )
    check(
        not parts[-1]["cascade"] or not parts[-1]["cascade"][-1]["residual"], "Residual"
    )
    check(
        all(
            not r["residual_terms"]
            for part in parts[:-1]
            for r in part["log"]
            if r["h"] > 1
        ),
        "High residual",
    )
    check(
        sum(r["terminal"] for r in parts[-1]["cascade"]) == parts[-1]["terminal_terms"],
        "Final emission",
    )
    report("Integrating pairs", i)
    coeffs = direct(scan, proof, bank)
    report("Summing buckets", i, coeffs["factors"])
    endpoints = aggregate(arc, proof)
    check(
        len(endpoints) == proof["endpoint_rows"]
        and digest(endpoints) == proof["endpoint_plane_sha256"],
        "Endpoint plane",
    )
    products = get("products")
    check(digest(sorted(products)) == proof["products_sha256"], "Product hash")
    plane = get("plane")
    check(
        plane == products + endpoints
        and digest(sorted(plane)) == proof["plane_sha256"]
        and len(plane) == proof["plane_rows"],
        "Combined plane",
    )
    check(not proof["integral"]["diagonal_terms"], "Diagonal")
    del plane
    gc.collect()
    report("Euler products", i)
    first = base.integrate(products, bank, "products")
    report("Euler endpoints", i)
    second = base.integrate(endpoints, bank, "endpoints")
    total = Counter()
    for part in (first, second, coeffs):
        total.update({k: Q(v) for k, v in part["channels"].items()})
        if part is second:
            check(
                {k: str(v) for k, v in total.items() if v} == proof["plane_channels"],
                "Combined plane coefficients",
            )
    channels = {k: str(v) for k, v in total.items() if v}
    check(
        channels == proof["channels"] and set(channels) <= set(base.path.COLUMNS),
        "Final sum",
    )
    low = high = Q(0)
    for k, v in channels.items():
        ends = [t * Q(v) for t in base.path.bounds()[k]]
        low += min(ends)
        high += max(ends)
    floor = (low * 10**28).floor()
    check(floor < low * 10**28 <= high * 10**28 < floor + 1, "Strict enclosure")
    return dict(
        index=i,
        source=scan["source"],
        terminal=scan["terminal"],
        direct=coeffs,
        products=first,
        endpoints=second,
        channels=channels,
        floor_at_10_28=str(floor),
        plane_digest=proof["plane_sha256"],
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archives", nargs="+", type=Path)
    parser.add_argument("--sources", type=Path)
    parser.add_argument(
        "--cache",
        type=Path,
        help="Save original and terminal checks or reuse a completed scan",
    )
    parser.add_argument("--scan-only", action="store_true")
    args = parser.parse_args()
    if args.cache:
        args.cache.mkdir(parents=True, exist_ok=True)
    rows = []
    bank = None
    for arc in args.archives:
        (f,) = arc.glob("*.prepared.json")
        i = int(f.name.split(".")[0])
        path = (args.sources or arc) / f"{i}.scalar.json"
        cached = args.cache / f"review{i}.json" if args.cache else None
        if cached and cached.is_file():
            scan = json.loads(cached.read_bytes())
        else:
            scan = prepare(arc, path)
            if cached:
                tmp = cached.with_suffix(".tmp")
                tmp.write_text(json.dumps(scan, separators=(",", ":")) + "\n")
                tmp.replace(cached)
        if args.scan_only:
            check(bool(cached), "A cache directory is required for a separate scan")
            continue
        if bank is None:
            bank, _ = signed.cascade.calibration()
        rows.append(finish(arc, scan, bank))
    if rows:
        rows.sort(key=lambda r: r["index"])
        print(
            json.dumps(
                dict(rows=rows, bounds=base.path.distances(rows)),
                sort_keys=True,
                indent=2,
            )
        )


if __name__ == "__main__":
    main()
