"""Stream the double-signed Wagner calculation in bounded batches."""

import gzip
import json
import re
import sys
import gc
import struct
import zlib
import time
import resource
from argparse import ArgumentParser
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from struct import unpack
import terminal
from moments import links
import blocks
from blocks import Q, check, valid
import cascade, calculate, signed
from calculate import save, digest

start = time.monotonic()


def report(*args):
    print(
        round(time.monotonic() - start, 2),
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        *args,
        file=sys.stderr,
        flush=True,
    )


def load(path):
    """Input is the canonical integer JSON emitted by scalar.py."""
    raw = path.read_bytes()
    a = raw.rindex(b'"terms":[') + len(b'"terms":')
    b = raw.index(b']],"denominator":', a) + 2
    row, rec = json.loads(raw[:a] + b"[]" + raw[b:])
    check(len(rec["core_edges"]) in (11, 12) and rec["q"] == 8, "Two-star chart")
    head, tail = (
        json.dumps(rec, sort_keys=True, separators=(",", ":"))
        .encode()
        .split(b'"terms":[]')
    )
    code = sha256(head + b'"terms":')
    code.update(memoryview(raw)[a:b])
    code.update(tail)
    check(code.hexdigest() == row["scalar_sha256"], "Source digest")
    return row, rec, memoryview(raw)[a:b]


shape = struct.Struct("<12bq")


def distribute(raw, rec, chart):
    powers = tuple(j for j, e in enumerate(rec["core_edges"]) if chart[1] in e)
    check(len(powers) == 3, "Spectator")
    width = len(rec["core_edges"])
    padding = (0,) if width == 11 else ()
    pattern = rb"\[\[([1-7](?:,[1-7]){11})\],(-?[0-9]+)\]"
    if width == 11:
        pattern = pattern.replace(b"{11}", b"{10}")
    bins = defaultdict(bytearray)
    prev = 0
    for k in re.finditer(pattern, raw):
        check(
            k.start() == prev + 1 and raw[prev] == (44 if prev else 91),
            "Scalar framing",
        )
        prev = k.end()
        a = k[1]
        key = [56 - a[j * 2] for j in powers]
        key.append(16 - sum(key))
        tag = tuple(sorted(key))
        bins[tag].extend(shape.pack(*(p - 48 for p in a[::2]), *padding, int(k[2])))
    check(prev + 1 == len(raw) and raw[-1] == 93, "Trailing terms")
    return bins


def expand(buf):
    for row in shape.iter_unpack(buf):
        # Original powers are strictly positive, so padding is unambiguous.
        yield row[:11 if row[11] == 0 else 12], row[-1]


def release():
    blocks.factor.cache_clear()
    blocks.rows.cache_clear()
    gc.collect()


class Recorder:
    def __init__(self, f):
        self.f = f
        self.code = sha256()
        self.count = 0

    def store(self, z, w):
        if w:
            s = (json.dumps([*z, str(w)], separators=(",", ":")) + "\n").encode()
            self.f.write(s)
            self.code.update(s)
            self.count += 1

    def terms(self):
        return dict(terminal_terms=self.count, terminal_sha256=self.code.hexdigest())


pack = struct.Struct("19b")


class Packed:
    """An ordered terminal accumulator with a collision-free 19-byte key."""

    def __init__(self):
        self.table = {}

    @staticmethod
    def key(z):
        a, b, c, d, h = z
        return pack.pack(*a, *b, *c, *d, h)

    def __len__(self):
        return len(self.table)

    def get(self, z, default):
        return self.table.get(self.key(z), default)

    def __setitem__(self, z, w):
        self.table[self.key(z)] = w

    def __contains__(self, z):
        return self.key(z) in self.table

    def __delitem__(self, z):
        del self.table[self.key(z)]

    def items(self):
        for entry, w in self.table.items():
            p = pack.unpack(entry)
            yield (p[:4], p[4:8], p[8:12], p[12:18], p[18]), w


class Flow(blocks.Flow):
    def __init__(self, record):
        super().__init__()
        self.record = record

    def add(self, z, w):
        if not w:
            return
        a, b, c, d, h = z
        if h and 0 not in a + b:
            return super().add(z, w)
        # This packed terminal table may span several batches. The next
        # stage uses every signed contribution, including repeated labels.
        self.final[pack.pack(*a, *b, *c, *d, h)] += w
        if len(self.final) >= 400000:
            self.flush()

    def flush(self):
        for entry, w in self.final.items():
            p = pack.unpack(entry)
            self.record.store((p[:4], p[4:8], p[8:12], p[12:18], p[18]), w)
        self.final.clear()


def reduce_tag(buf, rec, chart, record, stats):
    flow = Flow(record)
    flow.load(calculate.seeds(dict(rec, terms=expand(buf)), chart))
    report("Loaded", len(buf) // shape.size)
    flow.high()
    flow.flush()
    stats["log"] = flow.log
    report("High", len(flow.stuck), record.count)
    blocks.factor.cache_clear()
    final, left = cascade.sweep(
        flow.stuck, "single", stats["cascade"], accumulator=Packed()
    )
    for z, w in final.items():
        record.store(z, w)
    report("Single", len(left), record.count)
    return left


def block_path(arc, index, tag):
    return arc / f"{index}.terms.{tag}.jsonl.gz"


def reduce(path, arc, placement=0):
    row, rec, raw = load(path)
    i = row["index"]
    chart = calculate.layout(rec["core_edges"], placement)
    bins = distribute(raw, rec, chart)
    del raw
    check(
        sum(map(len, bins.values())) == row["scalar_terms"] * shape.size, "Source count"
    )
    proof = dict(
        index=i,
        scalar_sha256=row["scalar_sha256"],
        scalar_terms=row["scalar_terms"],
        placement=placement,
        anchors=chart[0],
        spectator=chart[1],
        pair=chart[2:],
        denominator=rec["denominator"],
        parts=[],
    )
    left = Counter()
    count = 0
    for tag in sorted(bins, key=lambda k: -len(bins[k])) + [None]:
        name = "all" if tag is None else "".join(map(str, tag))
        output = block_path(arc, i, name)
        book = output.with_suffix(".json")
        if output.exists() and book.exists():
            stats = json.loads(book.read_text())
            check(
                stats["scalar_sha256"] == row["scalar_sha256"]
                and stats["name"] == name
                and stats.get("placement", 0) == placement,
                "Stale block",
            )
            if tag is not None:
                check(
                    tuple(stats["charges"]) == tag
                    and stats["terms"] * shape.size == len(bins[tag]),
                    "Stale counts",
                )
            report("Prior", name, stats["terminal_terms"])
            if tag is None:
                left.clear()
            for a, b, c, d, h, w in stats.pop("left"):
                left[(tuple(a), tuple(b), tuple(c), tuple(d), h)] += Q(w)
            bins.pop(tag, None)
        else:
            stats = dict(name=name, scalar_sha256=row["scalar_sha256"], cascade=[])
            if placement:
                stats["placement"] = placement
            temp = output.with_suffix(".tmp")
            with gzip.open(temp, "wb", compresslevel=1) as dest:
                record = Recorder(dest)
                if tag is not None:
                    buf = bins.pop(tag)
                    stats["charges"] = tag
                    stats["terms"] = len(buf) // shape.size
                    carry = reduce_tag(buf, rec, chart, record, stats)
                    del buf
                    left.update(carry)
                else:
                    for mode in ("pooled", "promoted", "inverse"):
                        if not left:
                            break
                        final, left = cascade.sweep(left, mode, stats["cascade"])
                        for z, w in final.items():
                            record.store(z, w)
                        del final
                        report(mode, len(left))
                    carry = left
                stats.update(record.terms())
            temp.replace(output)
            save(
                book, dict(**stats, left=[[*z, str(w)] for z, w in carry.items() if w])
            )
            del carry
            release()
        count += stats["terminal_terms"]
        proof["parts"].append(stats)
    check(not left, ("Unresolved", len(left)))
    proof["terminal_terms"] = count
    save(arc / f"{i}.reduced.json", proof)
    return proof


class Endpoints(signed.Endpoints):
    """Compact all identical endpoint pairs even when they arrive from different bins."""

    def __init__(self, temp):
        super().__init__()
        self.temp = Path(temp)
        self.files = {}

    def __setitem__(self, k, w):
        super().__setitem__(k, w)
        if len(self.values) >= 200000:
            self.flush()

    def flush(self):
        # Full 11-byte keys survive the bucket split. A checksum collision
        # only puts two distinct keys in the same file.
        for p, w in self.values.items():
            if w:
                h = p[0]
                tag = (h, zlib.crc32(p) % (4 if h >= 3 else 1))
                if tag not in self.files:
                    self.files[tag] = gzip.open(
                        self.temp / str(tag), "wb", compresslevel=1
                    )
                check(b"\n" not in p, "Signed coordinates")
                self.files[tag].write(p + str(w).encode() + b"\n")
        self.values.clear()

    def write(self, arc, i, den):
        self.flush()
        for f in self.files.values():
            f.close()
        info = []
        for h, k in sorted(self.files):
            weights = Counter()
            tmp = self.temp / str((h, k))
            with gzip.open(tmp, "rb") as src:
                for row in src:
                    weights[row[:11]] += Q(row[11:-1].decode())
            tmp.unlink()
            name = f"{i}.path.{h}.{k}.jsonl.gz"
            code = sha256()
            count = 0
            with gzip.open(arc / name, "wb", compresslevel=1) as out:
                for p, w in weights.items():
                    if w:
                        t = unpack("11b", p)
                        raw = (
                            json.dumps(
                                [t[0], t[1:6], t[6:], str(w / den)],
                                separators=(",", ":"),
                            )
                            + "\n"
                        ).encode()
                        code.update(raw)
                        out.write(raw)
                        count += 1
            weights.clear()
            report("Endpoint", h, k, count)
            info.append(dict(name=name, h=h, k=k, count=count, sha256=code.hexdigest()))
        return info


class Total(signed.Signed):
    def __init__(self, temp):
        super().__init__()
        self.paths = Endpoints(temp)

    def add(self, z, w):
        a, b, c, d, h = z
        if h:
            common = next((j for j in range(4) if not a[j] and not b[j]), None)
            if common is not None:
                j = common
                m = 0
            else:
                j = next(
                    (
                        i
                        for i in range(4)
                        if a[i] == 0 and b[i] < 0 or b[i] == 0 and a[i] < 0
                    ),
                    None,
                )
                if j is not None and not any(
                    not u and v > 0 or not v and u > 0 for u, v in zip(a, b)
                ):
                    m = -a[j] - b[j]
                else:
                    j = None
            if j is not None:
                check(m in (0, 1, 2), "Signed link order")
                self.census[("2pt", "moment", "moment2")[m]] += 1
                for label, x in links(z, j).items():
                    key = "*".join(f"z{t}" for t in label if t) or "1"
                    self.direct[key] += w * x / terminal.gamma(8)
                return
        super().add(z, w)


def prepare(proof, arc):
    i = proof["index"]
    den = proof["denominator"]
    product_rows = Counter()
    proof["product_batches"] = []
    with TemporaryDirectory(dir=arc) as temp:
        total = Total(temp)

        def flush():
            if not total.groups:
                return
            report("Products", len(total.groups))
            rows = total.plane(den)
            proof["product_batches"].append((len(total.groups), len(rows)))
            for row in rows:
                product_rows[tuple(row[:-1])] += Q(row[-1])
            total.groups.clear()
            gc.collect()

        for part in proof["parts"]:
            code = sha256()
            count = 0
            with gzip.open(block_path(arc, i, part["name"]), "rb") as src:
                for raw in src:
                    count += 1
                    code.update(raw)
                    a, b, c, d, h, w = json.loads(raw)
                    z = (tuple(a), tuple(b), tuple(c), tuple(d), h)
                    check(valid(*z), ("Cut", z))
                    total.add(z, Q(w))
                    if len(total.groups) >= 150000:
                        flush()
            check(
                code.hexdigest() == part["terminal_sha256"]
                and count == part["terminal_terms"],
                "Terminal block",
            )
            report("Prepared", part["name"], count)
        check(sum(total.census.values()) == proof["terminal_terms"], "Overall count")
        flush()
        paths = total.paths.write(arc, i, den)
        proof.update(
            endpoint_files=paths,
            endpoint_terms=sum(r["count"] for r in paths),
            sectors=dict(total.census),
            two_point={k: str(x / den) for k, x in total.direct.items() if x},
        )
    products = [[*k, str(w)] for k, w in sorted(product_rows.items()) if w]
    save(arc / f"{i}.products.json", products)
    proof.update(product_rows=len(products), products_sha256=digest(sorted(products)))
    save(arc / f"{i}.prepared.json", proof)
    return proof


def endpoint_plane(proof, arc):
    import endpoint_ext
    import symmetric

    combined = Counter()
    info = []
    for spec in proof["endpoint_files"]:

        class Weights:
            @staticmethod
            def items():
                code = sha256()
                count = 0
                with gzip.open(arc / spec["name"], "rb") as src:
                    for raw in src:
                        code.update(raw)
                        count += 1
                        h, a, b, w = json.loads(raw)
                        yield (h, tuple(a), tuple(b)), Q(w)
                check(
                    count == spec["count"] and code.hexdigest() == spec["sha256"],
                    "Endpoint digest",
                )

        name = spec["name"]
        report("Solving", name)
        detail = dict(source=spec["sha256"])
        checkpoint = arc / (name + ".result.gz")
        if checkpoint.exists():
            with gzip.open(checkpoint, "rt") as f:
                old, rows = json.load(f)
            check(
                old["source"] == spec["sha256"] and old["digest"] == digest(rows),
                "Endpoint checkpoint",
            )
            detail = old
        else:
            rows = endpoint_ext.plane(Weights(), detail, aggregate=symmetric.plane)
            detail["digest"] = digest(rows)
            tmp = checkpoint.with_suffix(".tmp")
            with gzip.open(tmp, "wt", compresslevel=1) as f:
                json.dump([detail, rows], f, separators=(",", ":"))
            tmp.replace(checkpoint)
        info.append(detail)
        for row in rows:
            combined[tuple(row[:-1])] += Q(row[-1])
        del rows
        terminal.ep.vector.cache_clear()
        terminal.ep.aligned.cache_clear()
        endpoint_ext.laplace.cache_clear()
        gc.collect()
    return [[*k, str(w)] for k, w in sorted(combined.items()) if w], dict(
        by_bucket=info
    )


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("scalar", type=Path)
    p.add_argument("--archive", type=Path, required=True)
    p.add_argument("--placement", type=int, choices=(0, 1), default=0)
    p.add_argument("--resume", choices=("reduced", "prepared"))
    p.add_argument("--stop", choices=("reduced", "prepared"))
    ns = p.parse_args()
    arc = ns.archive
    arc.mkdir(parents=True, exist_ok=True)
    if ns.resume:
        check(not (ns.resume == "prepared" and ns.stop == "reduced"), "Resume order")
        row, rec, raw = load(ns.scalar)
        proof = json.loads((arc / f"{row['index']}.{ns.resume}.json").read_text())
        check(
            proof["scalar_sha256"] == row["scalar_sha256"]
            and proof["index"] == row["index"]
            and proof["placement"] == ns.placement,
            "Prior scalar",
        )
        del row, rec, raw
    else:
        proof = reduce(ns.scalar, arc, ns.placement)
    if ns.stop == "reduced":
        return
    if ns.resume != "prepared":
        proof = prepare(proof, arc)
    if ns.stop == "prepared":
        return
    proof = calculate.finish(proof, arc, *endpoint_plane(proof, arc), use_summed=True)
    print(json.dumps(proof, sort_keys=True, indent=1))


if __name__ == "__main__":
    main()
