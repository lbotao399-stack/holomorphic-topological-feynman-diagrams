"""One q=8 endpoint, one endpoint in dimensions 16 through 28."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from functools import lru_cache
from hashlib import sha256
from math import factorial
from pathlib import Path
import gzip, json, gc
from pivot import Q
from stars import report, ep, star, sy
import endpoint_ext as ex


def anchors(t, h):
    u, v, w, a, b, s = t
    return (u, v, 16 + 2 * s - u - v - w), w, (a, b, 16 - h - a - b - w)


def orders(t, h):
    leaf, w, hub = anchors(t, h)
    return tuple(v + max(0, u + w - 8 - t[-1]) for u, v in zip(leaf, hub))


def permute(t, h, P):
    leaf, w, hub = anchors(t, h)
    i, j, _ = P
    return leaf[i], leaf[j], w, hub[i], hub[j], t[-1]


def key(L, R, h):
    lim = tuple(min(7, 15 - h - y) for y in orders(R, h))
    assert max(orders(R, h)) <= 7 and all(x <= y for x, y in zip(ep.orders(L, h), lim))
    p = tuple(sorted(range(3), key=lambda j: -lim[j]))
    return tuple(lim[k] for k in p), ep.permute(L, h, p), permute(R, h, p)


def admit(t, h):
    return any(
        hub[1] == 0 and hub[0] > 0
        for hub in [[ep.anchors(t, h)[2][j] for j in p] for p in ep.PERMUTATIONS]
    )


@lru_cache(maxsize=600)
def aligned(t):
    u, v, w, a, b, r = t
    p, i, j, d = star.star(8 + r, u, v, w)
    ep.check(i + a <= 7 and j + b <= 7 and d <= 12, t)
    return p * ep.A ** (7 - a - i) * ep.B ** (7 - b - j) * ep.D ** (12 - d)


def replace(h, limits, wanted, proof, contacts):
    # At power seven allow quarter-Laplacian columns. At the lower powers
    # it suffices to use literal endpoint functions in every mixed block.
    if h <= 2:
        yield from ep.replace(h, limits, {t: {t: Q(1)} for t in wanted}, proof, False)
        return
    easy = [
        t
        for t in ep.candidates(h) + ex.signed(h)
        if all(x <= y for x, y in zip(ep.orders(t, h), limits))
    ]
    mixed = any(min(ep.anchors(t, h)[2]) < 0 for t in wanted)
    deriv = (
        sorted(ex.sources(h, limits), key=lambda t: max(abs(x) for x in t[3:]))
        if mixed and h == 7 and contacts
        else []
    )
    keys = easy + [("laplace", t) for t in deriv]
    selected, rows, labels = ex.basis(keys)
    assert len(rows) == len(selected)
    mask = {labels[i]: j for j, i in enumerate(rows)}
    chosen = [
        ep.vector(keys[i]) if i < len(easy) else ex.laplace(keys[i][1])
        for i in selected
    ]
    targets = [ep.vector(t) for t in wanted]
    names = sorted(set(labels).union(*chosen, *targets))
    loc = {k: i for i, k in enumerate(names)}
    sol = ep.dense(chosen, mask).solve(ep.dense(targets, mask))
    assert ep.dense(chosen, loc) * sol == ep.dense(targets, loc)
    proof.append(
        dict(
            h=h,
            limits=limits,
            rows=len(names),
            targets=len(wanted),
            endpoints=len(wanted),
            columns=len(selected),
            derivative_columns=sum(i >= len(easy) for i in selected),
            selected_sha256=ep.digest([keys[i] for i in selected]),
        )
    )
    for i, p in enumerate(selected):
        for j, y in enumerate(wanted):
            if sol[i, j]:
                yield keys[p], y, sol[i, j]


@lru_cache(maxsize=1600)
def left_value(h, l):
    tag, mul = ep.shape(h, l)
    kind, *args = tag
    if kind == "path":
        return sy.transform(sy.m.A * sy.m.path(8, tuple(args), 0)) * mul
    p, a, b, d = ep.star.star(8, *args)
    return (
        p.compose(sy.A, sy.E, sy.U, sy.V, sy.T)
        * sy.A ** (7 - a)
        * sy.E ** (7 - b)
        * sy.D ** (6 - d)
        * mul
    )


def mapping(h, k, W, contacts):
    proof = []
    ans = defaultdict(lambda: defaultdict(lambda: sy.ctx.constant(0)))
    direct = []
    for L in W:
        if admit(L, h):
            direct.append(L)
    for L in direct:
        W = W - {L}

    def convert(y, x, c):
        if isinstance(x, tuple) and x[0] == "laplace":
            assert h == 7
            z = x[1]
            assert all(a < e for a, e in zip(ep.orders(z, h + 1), k)), (
                z,
                k,
                ep.orders(z, h + 1),
            )
            ans[y][(0, 1, 2)] -= (
                c * ep.aligned(z).compose(sy.A, sy.E, sy.U, sy.V, sy.T) / factorial(6)
            )
            return
        assert not isinstance(x, int) and type(x[0]) == int, (h, y, x)
        _, w, hub = ep.anchors(x, h)
        if w:
            p = next(p for p in ep.PERMUTATIONS if hub[p[1]] == 0 and hub[p[0]] > 0)
        else:
            p = next(p for p in ep.PERMUTATIONS if min(hub[p[0]], hub[p[1]]) > 0)
        assert all(o <= q for o, q in zip(ep.orders(x, h), k))
        ans[y][p] += c * left_value(h, ep.permute(x, h, p))

    for L in direct:
        convert(L, L, Q(1))
    if W:
        for x, y, c in replace(h, k, sorted(W), proof, contacts):
            convert(y, x, c)
    assert len(ans) == len(direct) + len(W)
    return ans, proof


def read(h):
    blocks = defaultdict(lambda: defaultdict(Counter))
    with gzip.open(f"path{h}.raw.gz", "rt") as src:
        for s in src:
            t = tuple(map(int, s.split()[0].split(",")))
            l = t[:5]
            r = t[5:]
            k, e, z = key(l, r, h)
            blocks[k][e][z] += Q(s.split()[1])
    return blocks


def solve(h, resume):
    out = Path(f"path{h}.plane.gz")
    assert not out.exists()
    blocks = read(h)
    report("start", h, len(blocks))
    meta = []
    total = sy.ctx.constant(0)
    for k in sorted(blocks):
        B = blocks.pop(k)
        label = "".join(map(str, k))
        save = Path(f"path{h}_{label}.partial.gz")
        if resume and save.is_file():
            with gzip.open(save, "rt") as f:
                proof, poly = json.load(f)
            total += sy.ctx.from_dict({tuple(k): Q(c) for k, c in poly})
            meta.append(proof)
            report("resume", h, k)
            continue
        Y = {x for x, row in B.items() if any(row.values())}
        mapping_table, proof = mapping(h, k, Y, k not in ((7, 7, 6), (7, 7, 7)))
        report("map", h, k, len(Y), sum(len(r) for r in mapping_table.values()))
        ep.vector.cache_clear()
        ex.laplace.cache_clear()
        gc.collect()
        subtotal = sy.ctx.constant(0)
        terms = 0
        for i, (L, tab) in enumerate(mapping_table.items()):
            block = B.pop(L)
            for p, left in tab.items():
                if not left:
                    continue
                inner = sum(
                    c * aligned(permute(r, h, p)) for r, c in block.items() if c
                )
                if inner:
                    subtotal += left * inner.compose(sy.A, sy.E, sy.U, sy.V, sy.T)
                    terms += 1
            if (i + 1) % 100 == 0:
                report("progress", h, k, i + 1, terms, len(subtotal))
        summary = dict(
            bridge=h, limits=k, identities=proof, terms=terms, targets=len(Y)
        )
        meta.append(summary)
        tmp = save.with_suffix(".tmp")
        with gzip.open(tmp, "wt", compresslevel=2) as f:
            json.dump(
                [summary, [[list(map(int, v)), str(c)] for v, c in subtotal.terms()]],
                f,
                separators=(",", ":"),
            )
        tmp.replace(save)
        total += subtotal
        report("saved", h, k, len(subtotal))
        del B, mapping_table
        aligned.cache_clear()
        if h == 7:
            for fn in (
                star.star,
                ep.expanded,
                left_value,
                ep.aligned,
                sy.basis,
                sy.orbit,
            ):
                fn.cache_clear()
        gc.collect()
    rows = list(sy.m.rows(sy.restore(total) * Q(-1, factorial(14)), (14, 14, 24)))
    tmp = out.with_suffix(".tmp")
    with gzip.open(tmp, "wt", compresslevel=2) as f:
        json.dump([meta, rows], f, separators=(",", ":"))
    tmp.replace(out)
    report("solved", h, len(rows), sha256(json.dumps(rows).encode()).hexdigest())


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("bridge", type=int, choices=range(1, 8))
    p.add_argument(
        "--resume", action="store_true", help="Reuse completed limits from this run."
    )
    options = p.parse_args()
    solve(options.bridge, options.resume)
