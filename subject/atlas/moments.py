"""Second currents in chord coordinates. All coefficients are rational.

A block is indexed by the bare entry at the same canonical source rows.
Slot zero is 1, followed by the chords in increasing edge order, with
component number varying fastest. An empty channel dictionary means zero.
"""

import ast
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]


def add(target, row, factor):
    for k, v in row.items():
        value = target.get(k, 0) + factor * v
        if value:
            target[k] = value
        else:
            target.pop(k, None)


def affine(graph, sources):
    """y = A (1, chord currents). Solve the oriented divergence on a tree."""
    h = len(sources[0])
    edges = graph["edges"]
    n = len(sources)
    parent = list(range(n))

    def root(v):
        while parent[v] != v:
            v = parent[v]
        return v

    tree = [[] for _ in range(n)]
    chords = []
    for e, (i, j) in enumerate(edges):
        a, b = root(i), root(j)
        if a == b:
            chords.append(e)
        else:
            parent[a] = b
            tree[i].append((j, e))
            tree[j].append((i, e))

    balance = [[{0: F(x)} if F(x) else {} for x in row] for row in sources]
    rows = {}
    for r, e in enumerate(chords):
        i, j = edges[e]
        for a in range(h):
            y = {1 + h * r + a: 1}
            rows[e, a] = y
            add(balance[i][a], y, -1)
            add(balance[j][a], y, 1)
    visit = [n - 1]
    incoming = {}
    for i in visit:
        for j, e in tree[i]:
            if j == n - 1 or j in incoming:
                continue
            incoming[j] = (i, e)
            visit.append(j)
    if len(visit) != n:
        raise ValueError("disconnected graph")
    for i in reversed(visit[1:]):
        j, e = incoming[i]
        sign = 1 if edges[e][0] == i else -1
        for a, residual in enumerate(balance[i]):
            rows[e, a] = {k: sign * v for k, v in residual.items()}
            add(balance[j][a], residual, 1)
    if any(balance[-1]):
        raise ValueError("unbalanced sources")
    return chords, rows


class Matrix:
    """Reconstruct the integrated products on original canonical edges."""

    def __init__(self, graph, entry, block):
        if entry["uid"] != block["bare"] or entry["id"] != graph["id"]:
            raise ValueError("wrong graph or bare entry")
        chords, rows = affine(graph, entry["sources"])
        if chords != block["chords"]:
            raise ValueError("unexpected chord indices")
        self.size = 1 + entry["H"] * len(chords)
        self.rows = {None: {0: 1}, **rows}
        self.gram = {}
        for (i, j), value in zip(
            combinations_with_replacement(range(self.size), 2),
            block["upper"],
            strict=True,
        ):
            self.gram[i, j] = self.gram[j, i] = {k: F(v) for k, v in value.items()}
        self.left = {}
        for slot, row in self.rows.items():
            columns = [{} for _ in range(self.size)]
            for j in range(self.size):
                for i, c in row.items():
                    add(columns[j], self.gram[i, j], c)
            self.left[slot] = columns

    def get(self, first=None, second=None):
        result = {}
        for j, c in self.rows[second].items():
            add(result, self.left[first][j], c)
        return result


def records(db):
    """Inspect every assembly source location. Only order two is a matrix."""
    sources = defaultdict(dict)
    for p in db["provenance"]:
        if not p["family"].startswith("assembly-"):
            continue
        number = int(p["locator"].split()[1])
        if number in sources[p["file"]]:
            raise ValueError("duplicate assembly locator")
        sources[p["file"]][number] = p
    directory = REPO / "explore/circuit-general/assembly/results"
    if set(sources) != {str(f.relative_to(REPO)) for f in directory.glob("*.jsonl")}:
        raise ValueError("assembly file inventory changed")
    for file in sorted(sources):
        by_line = sources[file]
        with (REPO / file).open() as stream:
            for i, line in enumerate(stream, 1):
                r = json.loads(line)
                p = by_line.pop(i)
                if r["order"] == 2:
                    if r["edges"] != p["graph"]["edges"] or r["nv"] != p["graph"]["nv"]:
                        raise ValueError("source graph mismatch")
                    if [[str(x) for x in a] for a in r["sources"]] != p["sources"]:
                        raise ValueError("source rows mismatch")
                    yield p, r
        if by_line:
            raise ValueError("missing assembly record")


def normalize(p, record, entry, graph, builder):
    """Transport all slots by the SAME graph isomorphism, before compression."""
    h = entry["H"]
    edges = p["graph"]["edges"]
    canon = tuple(map(tuple, graph["edges"]))
    rows = [[F(x) for x in row] for row in entry["sources"]]
    original = [[F(x) for x in row] for row in p["sources"]]
    for perm, *_ in builder.aut(graph["id"]):
        lab = [perm[i] for i in p["to_canonical"]]
        if builder.move_rows(original, lab) == rows:
            break
    else:
        raise ValueError("no graph isomorphism with the given sources")
    order, rev, eps = builder.tdata(graph["nv"], edges, lab, h, canon)
    result = {(): builder.scale(builder.norm(record["bare"]), eps)}
    for key, value in record["moments"].items():
        w = ast.literal_eval(key)
        if len(w) not in (2, 4):
            raise ValueError("invalid assembly key")
        slots, sign = [], eps
        for e, i in zip(w[::2], w[1::2], strict=True):
            if not 0 <= e < len(order) or not 0 <= i < h:
                raise ValueError("invalid assembly slot")
            slots.append((order[e], i))
            if rev[e]:
                sign = -sign
        k = tuple(sorted(slots))
        if k in result:
            raise ValueError("duplicate pair")
        result[k] = builder.scale(builder.norm(value), sign)
    if builder.qstr(result[()]) != entry["value"]:
        raise ArithmeticError("bare channel mismatch")
    return result


def pack(db, builder):
    by_pid = {
        i: e
        for e in db["values"]
        if not e["word"] and e["kind"] == "fixed"
        for i in e["provenance"]
    }
    blocks = {}
    summary = Counter()
    for p, raw in records(db):
        entry = by_pid[p["pid"]]
        graph = builder.BYID[entry["id"]]
        values = normalize(p, raw, entry, graph, builder)
        chords, _ = affine(graph, entry["sources"])
        slots = [None] + [(e, i) for e in chords for i in range(entry["H"])]
        upper = [
            builder.qstr(values.get(tuple(s for s in pair if s is not None), {}))
            for pair in combinations_with_replacement(slots, 2)
        ]
        key = entry["uid"]
        summary["order_two_sources"] += 1
        summary["source_pairs"] += sum(len(key) == 2 for key in values)
        if key not in blocks:
            count = graph["ne"] * entry["H"]
            summary["blocks"] += 1
            summary["upper_entries"] += len(upper)
            summary["edge_pairs"] += count * (count + 1) // 2
            blocks[key] = dict(bare=key, provenance=[], chords=chords, upper=upper)
        block = blocks[key]
        if block["upper"] != upper:
            raise ArithmeticError(f"conflicting assembly records for {key}")
        block["provenance"].append(p["pid"])
    return dict(summary=dict(summary), blocks=[blocks[k] for k in sorted(blocks)])


def permutation_sign(p):
    return (-1) ** sum(x > y for j, x in enumerate(p) for y in p[j + 1 :])


def pullback(matrix, graph, h, lab, edges):
    """Independently pull the compressed result back into source coordinates."""
    vertices = graph["nv"]
    if sorted(lab) != list(range(vertices)):
        raise ValueError("invalid labelling")
    position = {tuple(edge): i for i, edge in enumerate(graph["edges"])}
    oriented, reverse = [], []
    for u, v in edges:
        tail, head = lab[u], lab[v]
        oriented.append(position[tuple(sorted([head, tail]))])
        reverse.append(-1 if head < tail else 1)
    if sorted(oriented) != list(range(len(edges))):
        raise ValueError("not an edge bijection")
    sign = permutation_sign(lab) ** h * permutation_sign(oriented) ** (h + 1)
    sign *= (-1) ** (h * reverse.count(-1))

    def value(*letters):
        product_sign = sign
        slots = []
        for e, i in letters:
            product_sign *= reverse[e]
            slots.append((oriented[e], i))
        return {k: str(product_sign * v) for k, v in matrix.get(*slots).items()}

    return value


def verify(db):
    import build_db as builder

    by_id = {g["id"]: g for g in db["graphs"]}
    bare = {v["uid"]: v for v in db["values"] if v["kind"] == "fixed" and not v["word"]}
    blocks = db["moments"]["blocks"]
    by_source = {}
    seen = set()
    summary = Counter()
    for block in blocks:
        uid = block["bare"]
        if uid in seen or not block["provenance"]:
            raise ValueError("repeated or unreferenced block")
        seen.add(uid)
        for pid in block["provenance"]:
            if pid in by_source or pid not in bare[uid]["provenance"]:
                raise ValueError("bad provenance")
            by_source[pid] = block
        count = by_id[bare[uid]["id"]]["ne"] * bare[uid]["H"]
        summary["blocks"] += 1
        summary["upper_entries"] += len(block["upper"])
        summary["edge_pairs"] += count * (count + 1) // 2
    extra = Counter()
    for p, raw in records(db):
        block = by_source.pop(p["pid"])
        e = bare[block["bare"]]
        g = by_id[e["id"]]
        h = e["H"]
        if e["T"] or e["status"] != "exact" or g["D"] != h or p["H"] != h:
            raise ValueError("unexpected assembly sector")
        matrix = Matrix(g, e, block)
        slots = sorted(slot for slot in matrix.rows if slot is not None)
        pairs = list(combinations_with_replacement(slots, 2))
        # Test all relabellings reaching these sources, not just the
        # representative chosen by the builder. This checks stabilizers.
        count = 0
        for perm, *_ in builder.aut(g["id"]):
            lab = [perm[i] for i in p["to_canonical"]]
            if any(e["sources"][j] != p["sources"][i] for i, j in enumerate(lab)):
                continue
            value = pullback(matrix, g, h, lab, raw["edges"])
            if value() != raw["bare"]:
                raise ArithmeticError(f"bare mismatch {e['uid']}")
            for slot in slots:
                if value(slot) != raw["moments"].get(str(slot), {}):
                    raise ArithmeticError(f"first moment mismatch {e['uid']} {slot}")
            for u, v in pairs:
                actual = value(u, v)
                expected = raw["moments"].get(str(u + v), {})
                if actual != expected:
                    raise ArithmeticError(
                        f"second moment mismatch {e['uid']} {u} {v} {actual} {expected}"
                    )
                if count == 0:
                    summary["source_pairs"] += int(bool(expected))
            extra["all_transports"] += len(pairs)
            count += 1
        if not count:
            raise ValueError("no matching source transport")
        summary["order_two_sources"] += 1
    if by_source or dict(summary) != db["moments"]["summary"]:
        raise ValueError(f"incomplete compressed table {summary}")
    if summary["source_pairs"] != 220406:
        raise ValueError("source coverage changed")
    return {**summary, **extra}


if __name__ == "__main__":
    with (HERE / "db.json").open() as f:
        print(json.dumps(verify(json.load(f)), sort_keys=True))
