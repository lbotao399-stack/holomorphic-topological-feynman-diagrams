"""Boundary signs in the fixed triangle formula, with every disk through six interiors."""

from collections import Counter
from functools import cache
from itertools import product, combinations
import json
from tri import key, diags, orientation, tri, sign, edges, chord

disks = cache(tri)
orient = cache(orientation)


def convert(t, f):
    return tuple(tuple(f(i) for i in v) for v in t)


def incidence(t):
    d = {e: sum(a) - sum(e) for a in t for e in edges(a)}
    assert len(d) == 3 * len(t)
    return d


def hinge(a, b, c, d):
    return [(c, a, d), (c, d, b)]


def deleted(t, pairs):
    return [v for v in t if all(not {a, b} <= set(v) for a, b in pairs)]


def collapse(t, e):
    return (-1) ** diags(t).index(chord(e)) * orient(t)


def order(old, new):
    assert set(old) == set(new) and len(old) == len(new)
    return sign([old.index(e) for e in new])


def check(t, h):
    g = incidence(t)
    E = diags(t)
    stats = Counter()
    for a, b in E:
        c, d = g[a, b], g[b, a]
        if (c, d) not in g and (d, c) not in g:
            v = key(deleted(t, [(a, b)]) + hinge(a, b, c, d))
            assert collapse(t, (a, b)) == -collapse(v, (c, d))
            stats["flip"] += 1
            continue
        outer = set(range(3)) - {c, d}
        for _ in range(h):
            outer.update(
                i
                for p in E
                if not (a, b) == p and outer.intersection(p)
                for i in p
                if i not in (c, d)
            )
        inside = set(range(3, 3 + h)) - outer - {c, d}
        assert inside and len(inside & {a, b}) == 1
        if len(inside) > 1:
            stats["collinear"] += 1
            continue
        (j,) = inside
        if c < 3 and d < 3:
            i = a + b - j
            v = next(e for e in edges((0, 1, 2)) if set(e) == {c, d})
            small = key(
                convert([f for f in t if j not in f] + [(*v, i)], lambda u: u - int(u > j))
            )
            left = [chord((i, j)), chord((v[0], j)), chord((v[1], j))]
            assert orient(t) * order(E, left + [e for e in E if e not in left]) * (-1) ** (
                j - 3
            ) == -orient(small)
            stats["pendant" if set((c, d)) == {1, 2} else "tangent"] += 1
        else:
            r, s = g[c, d], g[d, c]
            assert j in (r, s) and chord((r, s)) not in [e for e in E if e != (a, b)]
            v = key(deleted(t, [(a, b), (c, d)]) + hinge(a, b, c, d) + hinge(c, d, r, s))
            incidence(v)
            assert collapse(t, (a, b)) == -collapse(v, (r, s))
            stats["duplicate"] += 1
    return stats


def sizes(n, total):
    if not total:
        yield ()
        return
    if not n:
        return
    for i in range(1, total + 1):
        for tail in sizes(n - 1, total - i):
            yield (i, *tail)


def fillings(h):
    cnt = Counter()
    for q in range(2, h, 2):
        for root in disks(q):
            for v in sizes(len(root), h - q):
                for cells in combinations(root, len(v)):
                    for a in product(*(disks(d) for d in v)):
                        nxt = 3
                        positions = {i: (i if i < 3 else i + h - q) for i in range(3 + q)}
                        e = []
                        faces = list(convert([f for f in root if f not in cells], positions.get))
                        w = orient(root)
                        for n, c, t in zip(v, cells, a):
                            labels = [positions[j] for j in c] + list(range(nxt, nxt + n))
                            nxt += n
                            faces.extend(convert(t, labels.__getitem__))
                            e.extend(chord((labels[i], labels[j])) for i, j in diags(t))
                            w *= orient(t)
                        e.extend(chord((positions[i], positions[j])) for i, j in diags(root))
                        whole = key(faces)
                        assert len(whole) == 2 * h + 1
                        assert orient(whole) * order(diags(whole), e) == w
                        cnt[q, len(v)] += 1
    return [[a, b, n] for (a, b), n in sorted(cnt.items())]


def run():
    out = []
    for h in range(1, 7):
        signs = Counter()
        for t in disks(h):
            signs.update(check(t, h))
        assert sum(signs.values()) == len(disks(h)) * 3 * h
        out.append(
            dict(h=h, disks=len(disks(h)), edges=dict(sorted(signs.items())), fillings=fillings(h))
        )
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
