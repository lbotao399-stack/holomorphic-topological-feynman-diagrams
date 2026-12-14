"""Evaluate one positive bridge with checkpointed bounds and elevated right star."""

from collections import Counter, defaultdict
from functools import lru_cache
from math import factorial
from resource import getrusage
import gc
from pathlib import Path
import gzip, json, sys, os, subprocess

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from bridge import key, permute, admit, star, ep, ex, Q, sy, left_value, report


def log(*s):
    report(getrusage(0).ru_maxrss, *s)


@lru_cache(maxsize=1000)
def elevate(t):
    u, v, w, a, b, r = t
    p, i, j, d = star.star(8 + r, u, v, w)
    ep.check(i + a <= 7 and j + b <= 7 and d <= 13, t)
    return p * ep.A ** (7 - a - i) * ep.B ** (7 - b - j) * ep.D ** (13 - d)


def thin_basis(keys):
    """Lexicographic modular pivots, keeping independent columns of each prefix."""

    def pivots(M):
        A, r = M.rref(inplace=True)
        pos = 0
        for j in range(r):
            while not A[j, pos]:
                pos += 1
            yield pos
            pos += 1

    columns = [ex.laplace(k[1]) if k[0] == "laplace" else ep.vector(k) for k in keys]
    names = sorted(set().union(*columns))
    loc = {k: i for i, k in enumerate(names)}
    keep = []
    for start in range(0, len(keys), 1700):
        subset = keep + list(range(start, min(start + 1700, len(keys))))
        A = ep.Mod(len(names), len(subset), ep.PRIME)
        for j, i in enumerate(subset):
            for k, c in columns[i].items():
                A[loc[k], j] = ep.residue(c)
        keep = [subset[j] for j in pivots(A)]
        del A
    B = ep.Mod(len(keep), len(names), ep.PRIME)
    for j, i in enumerate(keep):
        for k, c in columns[i].items():
            B[j, loc[k]] = ep.residue(c)
    return keep, list(pivots(B)), names


def replace(h, limits, wanted, proof, contacts):
    # At six a derivative raises the bridge. At seven it makes a contact.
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
        sorted(
            (
                z
                for z in ex.sources(h, limits)
                if h == 6 or all(a < e for a, e in zip(ep.orders(z, 8), limits))
            ),
            key=lambda t: max(abs(x) for x in t[3:]),
        )
        if mixed and h in (6, 7) and contacts
        else []
    )
    # The inverted source has one extra power of decay in the
    # contact product. Keep stricter columns first to stabilize pivots.
    if deriv and h == 7:
        deriv.extend(
            t for t in ex.sources(h, limits) if ep.orders(t, 8)[2] == limits[2]
        )
    keys = easy + [("laplace", t) for t in deriv]

    selected, rows, labels = (
        thin_basis(keys) if h == 7 and limits == (7, 7, 7) else ex.basis(keys)
    )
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


def mapping(h, k, W, contacts):
    proof = []
    ans = defaultdict(lambda: defaultdict(lambda: sy.ctx.constant(0)))
    direct = []
    for L in W:
        if admit(L, h):
            direct.append(L)
    W = W.difference(direct)

    cascade = []

    def convert(y, x, c):
        if isinstance(x, tuple) and x[0] == "laplace":
            z = x[1]
            if h == 6:
                assert all(
                    a + (i < 2) <= e for i, (a, e) in enumerate(zip(ep.orders(z, 7), k))
                )
                cascade.append((y, z, c))
                return
            assert h == 7
            assert all(
                a + (i < 2) <= e for i, (a, e) in enumerate(zip(ep.orders(z, h + 1), k))
            ), (
                z,
                k,
                ep.orders(z, h + 1),
            )
            ans[y][h, (0, 1, 2)] -= (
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
        ans[y][h, p] += c * left_value(h, ep.permute(x, h, p))

    for L in direct:
        convert(L, L, Q(1))
    if W:
        for x, y, c in replace(h, k, sorted(W), proof, contacts):
            convert(y, x, c)
    if cascade:
        # At infinity the right direct power decreases by one.
        # The finite limits decrease by one as the bridge is raised.
        log("raised", h, k, len(cascade))
        lo, doc = mapping(
            7, (k[0] - 1, k[1] - 1, k[2]), {z for y, z, c in cascade}, True
        )
        proof.extend(doc)
        for y, z, c in cascade:
            for key, piece in lo[z].items():
                ans[y][key] -= 6 * c * piece
    assert len(ans) == len(direct) + len(W)
    return ans, proof


def readgroups(h):
    # Divide into disjoint files with a separate completion manifest.
    groups = Counter()
    manifest = Path(f"path{h}.groups")
    if manifest.is_file():
        return [tuple(map(int, k)) for k in manifest.read_text().splitlines()]
    dst = {}
    with gzip.open(f"path{h}.raw.gz", "rt") as src:
        for line in src:
            a, c = line.split()
            a = tuple(map(int, a.split(",")))
            k, l, r = key(a[:5], a[5:], h)
            label = "".join(map(str, k))
            name = f"path{h}_{label}.inputs.gz"
            if k not in dst:
                dst[k] = gzip.open(name, "wt", compresslevel=2)
            dst[k].write(",".join(map(str, l + r)) + " " + c + "\n")
            groups[k] += 1
    for f in dst.values():
        f.close()
    log("groups", h, groups)
    tmp = manifest.with_suffix(".index.tmp")
    tmp.write_text("".join("".join(map(str, k)) + "\n" for k in sorted(dst)))
    tmp.replace(manifest)
    return sorted(dst)


# Split the largest dense solves in fixed lexical order. Each batch
# accumulates the entire sum on its subset of left columns.
WIDTH = 500


def solveone(h, k, piece=None):
    label = "".join(map(str, k))
    name = f"path{h}_{label}.inputs.gz"
    save = Path(f"path{h}_{label}.partial.gz")
    if piece is not None:
        save = Path(f"path{h}_{label}.piece{piece}.gz")
    if save.is_file():
        return [save]
    B = defaultdict(Counter)
    with gzip.open(name, "rt") as f:
        for line in f:
            a, c = line.split()
            a = tuple(map(int, a.split(",")))
            B[a[:5]][a[5:]] += Q(c)
    Y = {x for x, row in B.items() if any(row.values())}
    if h >= 6 and len(Y) > WIDTH:
        if piece is None:
            count = (len(Y) + WIDTH - 1) // WIDTH
            del B, Y
            gc.collect()
            parts = []
            for j in range(count):
                dst = Path(f"path{h}_{label}.piece{j}.gz")
                if not dst.exists():
                    subprocess.run(
                        [
                            sys.executable,
                            "-B",
                            str(Path(__file__).resolve()),
                            str(h),
                            label,
                            str(j),
                        ],
                        check=True,
                    )
                parts.append(dst)
            return parts
        Y = set(sorted(Y)[piece * WIDTH : (piece + 1) * WIDTH])
        assert Y
        B = {t: B[t] for t in Y}
    else:
        assert piece is None
    log("start", h, k, len(Y), sum(map(len, B.values())))
    M, doc = mapping(h, k, Y, True)
    log("map", h, k, len(M), sum(len(r) for r in M.values()))
    ep.vector.cache_clear()
    ex.laplace.cache_clear()
    gc.collect()
    total = sy.ctx.constant(0)
    terms = 0
    for i, (L, tab) in enumerate(M.items()):
        block = B.pop(L)
        for (raised, p), left in tab.items():
            if left:
                inner = sum(
                    c * elevate(permute(r, raised, p)) for r, c in block.items() if c
                )
                if inner:
                    total += left * inner.compose(sy.A, sy.E, sy.U, sy.V, sy.T)
                    terms += 1
        if (i + 1) % 500 == 0:
            log("progress", h, k, i + 1, terms, len(total))
    summary = dict(bridge=h, limits=k, identities=doc, terms=terms, targets=len(Y))
    tmp = save.with_suffix(".tmp")
    with gzip.open(tmp, "wt", compresslevel=2) as f:
        json.dump(
            [summary, [[list(map(int, v)), str(c)] for v, c in total.terms()]],
            f,
            separators=(",", ":"),
        )
    tmp.replace(save)
    log("saved", h, k, len(total))
    return [save]


def run(h):
    assert 1 <= h <= 7
    saves = []
    for k in readgroups(h):
        saves.extend(solveone(h, k))
        elevate.cache_clear()
        if h >= 5:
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
    meta = []
    total = sy.ctx.constant(0)
    for save in saves:
        with gzip.open(save, "rt") as f:
            proof, poly = json.load(f)
            total += sy.ctx.from_dict({tuple(j): Q(c) for j, c in poly})
            meta.append(proof)
    rows = list(sy.m.rows(sy.restore(total) * Q(-1, factorial(14)), (14, 14, 26)))
    out = Path(f"path{h}.plane.gz")
    tmp = out.with_suffix(".tmp")
    with gzip.open(tmp, "wt", compresslevel=2) as f:
        json.dump([meta, rows], f, separators=(",", ":"))
    tmp.replace(out)
    log("solved", h, len(rows))


if __name__ == "__main__":
    os.environ.setdefault("HTF_ENDPOINT_CACHE", str(Path.cwd() / "indices"))
    if len(sys.argv) == 2:
        run(int(sys.argv[1]))
    else:
        assert len(sys.argv) == 4 and len(sys.argv[2]) == 3
        solveone(int(sys.argv[1]), tuple(map(int, sys.argv[2])), int(sys.argv[3]))
