"""A single negative paired anchor sum in the seven-vertex reduction."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path
import json
import gc
import sys
from itertools import groupby
from functools import lru_cache
from struct import pack, unpack
import blocks
import cascade
import calculate
import terminal
from blocks import Q, adjust, check, indices, pairs, perm, valid
from calculate import digest, save


def shifted(a, b, h):
    """The three scalar moments at 0, unit and infinity."""
    check(sum(a) == 16 - h and sum(b) == 17 - h, (a, b, h))
    check(0 < h < 8 and max(a + b) < 8, (a, b, h))
    check(all(i + j + h < 16 for i, j in zip(a, b)), (a, b, h))
    return tuple(terminal.sunset(a, adjust(b, j), h) for j in range(3))


def moments(z):
    a, b, c, d, h = z
    if 0 not in a:
        a, b = b, a
    i = a.index(0)
    check(b[i] == -1, ("Signed link", z))
    r = tuple(j for j in range(4) if j != i)
    t = tuple(d[pairs.index(tuple(sorted((i, j))))] for j in r)
    return shifted(perm(a, r), perm(b, r), h), shifted(perm(c, r), t, c[i])


def dot_terms(left, right):
    """Integrate the squared distance from the two first moments."""
    for i, A in enumerate(left):
        for j, B in enumerate(right):
            # L0 Rinf + Linf R0 - (L0+Linf-L1)(R0+Rinf-R1)/2
            coeff = Q(int(i + j == 2 and i != j)) - Q((-1) ** (i + j), 2)
            for r, x in A.items():
                for s, y in B.items():
                    key = "*".join("z%d" % v for v in sorted([r, s]) if v) or "1"
                    yield key, coeff * x * y


@lru_cache(2)
def path_key(pair):
    """Choose one order for the three fixed anchors and pack the small powers."""
    h, left, right = pair
    L, _, a = terminal.ep.anchors(left, h)
    if not left[2]:
        L = (0, 0, 0)
    R, _, b = terminal.ep.anchors(right, h)
    order = tuple(sorted(range(3), key=lambda i: (R[i], b[i], L[i], a[i])))
    x = terminal.ep.permute(left, h, order)
    y = terminal.ep.permute(right, h, order)
    return pack("11b", h, *x, *y)


class Endpoints:
    def __init__(self):
        self.values = Counter()

    def __getitem__(self, key):
        return self.values[path_key(key)]

    def __setitem__(self, key, value):
        self.values[path_key(key)] = value

    def write(self, path, den):
        """Stream a JSON array. Its digest omits newlines like calculate.digest."""
        tmp = path.with_suffix(".tmp")
        code = sha256()
        count = 0
        with tmp.open("wb") as f:

            def emit(data):
                code.update(data)
                f.write(data + b"\n")

            emit(b"[")
            for k in sorted(self.values, key=lambda p: p[0]):
                w = self.values[k]
                if w:
                    a = unpack("11b", k)
                    item = [a[0], a[1:6], a[6:], str(w / den)]
                    data = json.dumps(item, separators=(",", ":")).encode()
                    emit((b"," if count else b"") + data)
                    count += 1
            emit(b"]")
        tmp.replace(path)
        return count, code.hexdigest()


class ReadEndpoints:
    """Allow endpoint_ext to consume its inputs without a second copy."""

    def __init__(self, path, proof):
        self.path = path
        self.proof = proof

    def items(self):
        code = sha256()
        count = 0
        with self.path.open("rb") as f:
            check(next(f) == b"[\n", "Endpoint opening")
            code.update(b"[")
            for line in f:
                raw = line.rstrip(b"\n")
                code.update(raw)
                if raw == b"]":
                    break
                check(raw.startswith(b"," if count else b"["), "Endpoint separator")
                h, a, b, v = json.loads(raw[1:] if count else raw)
                count += 1
                yield (h, tuple(a), tuple(b)), Q(v)
            check(not f.read(), "Endpoint trailing bytes")
        check(count == self.proof["endpoint_terms"], "Endpoint count")
        check(code.hexdigest() == self.proof["endpoint_sha256"], "Endpoint digest")


def endpoint_plane(proof, archive):
    import endpoint_ext
    import symmetric

    pairs = ReadEndpoints(archive / f"{proof['index']}.path.json", proof)
    # No endpoint replacement couples distinct inputs. Processing by
    # initial link power preserves all shifted descendants of each group.
    combined = Counter()
    steps = []
    for power, chunk in groupby(pairs.items(), key=lambda entry: entry[0][0]):
        print("Link", power, file=sys.stderr, flush=True)
        report = {"input_link": power}

        class Stream:
            @staticmethod
            def items():
                return chunk

        rows = endpoint_ext.plane(Stream(), report, aggregate=symmetric.plane)
        steps.append(report)
        for row in rows:
            combined[tuple(row[:-1])] += Q(row[-1])
        terminal.ep.vector.cache_clear()
        terminal.ep.aligned.cache_clear()
        endpoint_ext.laplace.cache_clear()
        gc.collect()
    return [[*k, str(w)] for k, w in sorted(combined.items()) if w], {"by_power": steps}


class Signed(terminal.Total):
    def __init__(self):
        super().__init__()
        self.paths = Endpoints()

    def add(self, z, w):
        a, b, c, d, h = z
        if not h:
            self.census["prod"] += 1
            if sorted(a) > sorted(b):
                a, b = b, a
            rho = tuple(sorted(range(4), key=lambda i: (c[i], a[i], b[i])))
            k = indices(rho)
            tag = tuple(sorted(perm(t, rho) for t in (a, b, c)))
            self.groups[tag][d[k[1]], d[k[3]]] += w
            return
        if min(i + j for i, j in zip(a, b)) >= 0:
            return super().add(z, w)
        # Avoid placing the negative direct exponent on the link if
        # either side also has a vacant slot opposite a positive power.
        for x, y in ((a, b), (b, a)):
            for i in range(4):
                if x[i] == 0 and y[i] > 0:
                    rho = (i,) + tuple(j for j in range(4) if j != i)
                    t = (
                        perm(x, rho),
                        perm(y, rho),
                        perm(c, rho),
                        perm(d, indices(rho)),
                        h,
                    )
                    return super().add(t, w)
        self.census["moment"] += 1
        for name, v in dot_terms(*moments(z)):
            self.direct[name] += w * v / terminal.gamma(8)


def reduce(row, rec, archive, placement):
    """Separate the steps preserving the spectator multiset."""
    i = row["index"]
    chart = calculate.layout(rec["core_edges"], placement)
    proof = dict(
        index=i,
        scalar_sha256=row["scalar_sha256"],
        scalar_terms=row["scalar_terms"],
        placement=placement,
        anchors=chart[0],
        spectator=chart[1],
        pair=chart[2:],
        denominator=rec["denominator"],
        cascade=[],
        bins=[],
    )
    bins = {}
    idx = tuple(j for j, e in enumerate(rec["core_edges"]) if chart[1] in e)
    check(len(idx) == 3, "Spectator degree")
    for t in rec.pop("terms"):
        a = tuple(8 - t[0][j] for j in idx)
        bins.setdefault(tuple(sorted(a + (16 - sum(a),))), []).append(t)
    log = proof["cascade"]
    rem = Counter()
    file = archive / f"{i}.terms.jsonl"
    tmp = file.with_suffix(".tmp")
    with tmp.open("wb") as f:
        code = sha256()
        cnt = 0

        def store(final):
            nonlocal cnt
            for z, w in final.items():
                if not w:
                    continue
                raw = (json.dumps([*z, str(w)], separators=(",", ":")) + "\n").encode()
                code.update(raw)
                f.write(raw)
                cnt += 1

        for tag, ts in sorted(bins.items(), key=lambda p: -len(p[1])):
            flow = blocks.Flow()
            flow.load(calculate.seeds(dict(rec, terms=ts), chart))
            flow.high()
            store(flow.final)
            flow.final.clear()
            final, left = cascade.sweep(flow.stuck, "single", log)
            store(final)
            rem.update(left)
            proof["bins"].append(dict(charges=tag, terms=len(ts), log=flow.log))
            print("Spectator", tag, len(ts), len(left), file=sys.stderr, flush=True)
            del flow, final, left
            ts.clear()
            blocks.factor.cache_clear()
        for mode in ("pooled", "promoted", "inverse"):
            if not rem:
                break
            final, rem = cascade.sweep(rem, mode, log)
            store(final)
            del final
    check(not rem, ("Unresolved signed blocks", len(rem)))
    tmp.replace(file)
    proof.update(terminal_terms=cnt, terminal_sha256=code.hexdigest())
    save(archive / f"{i}.reduced.json", proof)
    return proof


def prepare(proof, archive):
    i = proof["index"]
    den = proof["denominator"]
    code = sha256()
    total = Signed()
    product_rows = Counter()
    proof["product_batches"] = []

    def flush_products():
        if not total.groups:
            return
        print(
            "Products",
            len(total.groups),
            len(total.paths.values),
            file=sys.stderr,
            flush=True,
        )
        rows = total.plane(den)
        proof["product_batches"].append([len(total.groups), len(rows)])
        for row in rows:
            product_rows[tuple(row[:-1])] += Q(row[-1])
        total.groups.clear()
        gc.collect()

    with (archive / f"{i}.terms.jsonl").open("rb") as f:
        for line in f:
            code.update(line)
            a, b, c, d, h, w = json.loads(line)
            z = tuple(a), tuple(b), tuple(c), tuple(d), h
            check(valid(*z), "Strict terminal cuts")
            total.add(z, Q(w))
            if len(total.groups) >= 150000:
                flush_products()
    check(proof["terminal_sha256"] == code.hexdigest(), "Terminal digest")
    check(proof["terminal_terms"] == sum(total.census.values()), "Terminal count")
    print(
        "Sectors",
        dict(total.census),
        len(total.paths.values),
        len(total.groups),
        file=sys.stderr,
        flush=True,
    )
    size, code = total.paths.write(archive / f"{i}.path.json", den)
    total.paths.values.clear()
    proof.update(
        sectors=dict(total.census),
        endpoint_terms=size,
        endpoint_sha256=code,
        two_point={k: str(v / den) for k, v in total.direct.items() if v},
    )
    flush_products()
    products = [[*k, str(v)] for k, v in sorted(product_rows.items()) if v]
    save(archive / f"{i}.products.json", products)
    proof.update(product_rows=len(products), products_sha256=digest(sorted(products)))
    save(archive / f"{i}.prepared.json", proof)
    return proof


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("scalar", type=Path)
    p.add_argument("--archive", type=Path)
    p.add_argument("--placement", type=int, default=0)
    p.add_argument("--stop", choices=("reduced", "prepared"))
    p.add_argument("--resume", choices=("reduced", "prepared"))
    args = p.parse_args()
    archive = args.archive or args.scalar.parent
    archive.mkdir(parents=True, exist_ok=True)
    row, rec = json.loads(args.scalar.read_text())
    check(digest(rec) == row["scalar_sha256"], "Source digest")
    check(len(rec["terms"]) == row["scalar_terms"], "Source count")
    if args.resume:
        proof = json.loads((archive / f"{row['index']}.{args.resume}.json").read_text())
        check(
            proof["index"] == row["index"] and proof["placement"] == args.placement,
            "Resume placement",
        )
        check(proof["scalar_sha256"] == row["scalar_sha256"], "Resume digest")
    else:
        proof = reduce(row, rec, archive, args.placement)
    del row, rec
    if args.stop == "reduced":
        return
    blocks.rows.cache_clear()
    blocks.factor.cache_clear()
    if args.resume != "prepared":
        proof = prepare(proof, archive)
    if args.stop == "prepared":
        return
    proof = calculate.finish(
        proof, archive, *endpoint_plane(proof, archive), use_summed=True
    )
    print(json.dumps(proof, sort_keys=True, indent=1))


if __name__ == "__main__":
    main()
