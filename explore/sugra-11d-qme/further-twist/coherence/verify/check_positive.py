"""Relative checks for the complex of positive vectors in potential coordinates."""

from collections import Counter, defaultdict

from check_ham import boundary
from check_relative import add, dimensions, kill_raising, profiles, words


def profile(w):
    return tuple(a + b for a, b in w)


def pieces(r, n):
    return [pf for pf in profiles(r) if len(pf) == n]


def degree_table(r, start, prime):
    expected = dimensions(r)
    previous = {}
    highest = max(expected)
    outgoing = {}
    for n in range(start, highest + 1):
        pivots = {}
        basis = []
        proj = {}
        for pf in pieces(r, n):
            free, local, _, _ = kill_raising(pf, prime)
            basis.extend(free)
            proj.update(local)
            if n != start:
                for w in free:
                    image = Counter()
                    for y, c in boundary(w).items():
                        for key, z in previous.get(y, {}).items():
                            image[key] += c * z
                    add(
                        {k: t % prime for k, t in image.items() if t % prime},
                        pivots,
                        prime,
                    )
        assert len(basis) == expected[n][-1]
        previous = proj
        outgoing[n] = len(pivots)
    if r == 20:
        outgoing[start] = partial_rank_20(
            prime, expected[start][-1] - outgoing[start + 1]
        )
    n0 = start + (start > 1 and r != 20)
    homology = []
    for n in range(n0, highest + 1):
        h = expected[n][-1] - outgoing[n] - outgoing.get(n + 1, 0)
        homology.append(h)
        assert h == int((r, n) == (8, 7))
    print(
        r,
        n0,
        "dims",
        tuple(expected[n][-1] for n in range(n0, highest + 1)),
        "ranks",
        tuple(outgoing[n] for n in range(n0, highest + 1)),
        "h",
        tuple(homology),
        flush=True,
    )


def partial_rank_20(prime, needed):
    # A lower bound suffices. Project one target degree profile at a time.
    images = defaultdict(list)
    index = 0
    for pf in pieces(20, 11):
        for w in kill_raising(pf, prime)[0]:
            for y, c in boundary(w).items():
                if 2 not in profile(y):
                    images[profile(y)].append((index, y, c))
            index += 1
    assert index == 540
    order = sorted((len(words(pf)[0]), pf) for pf in images)
    pivots = {}
    for j, (size, pf) in enumerate(order, 1):
        assert size <= 3200
        _, local, _, _ = kill_raising(pf, prime)
        rows = defaultdict(Counter)
        for index, y, c in images[pf]:
            for key, z in local.get(y, {}).items():
                rows[key][index] += c * z
        for row in rows.values():
            add({k: t % prime for k, t in row.items() if t % prime}, pivots, prime)
        if len(pivots) == needed:
            print("r=20 projected target profiles", j, "max size", size, flush=True)
            break
    assert len(pivots) == needed, (len(pivots), needed)
    return len(pivots)


if __name__ == "__main__":
    for prime in (251, 1009):
        print("prime", prime)
        for r, start in (
            (4, 1),
            (8, 1),
            (12, 1),
            (16, 1),
            (18, 11),
            (20, 11),
            (24, 14),
        ):
            degree_table(r, start, prime)
