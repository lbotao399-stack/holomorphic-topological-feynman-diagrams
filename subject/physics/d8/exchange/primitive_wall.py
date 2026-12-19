"""Cohomology before balancing and before imposing finite-rank identities."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "roots"))
import primitive as jets  # noqa: E402
import verify_words as direct  # noqa: E402

SCALE = Q(1, 1152)


def certificates():
    graphs = [jets.bare_graph(t) for t in ((1, 5, 5), (2, 4, 5), (3, 3, 5), (3, 4, 4))]
    bare = jets.combine(*((1, g) for g in graphs))
    # D, T with the rank retained in D as the empty trace.
    d = {("", "0000", "1111"): SCALE}
    triple = {
        ("0", "000", "1111"): -Q(1, 144),
        ("00", "00", "1111"): Q(1, 192),
        ("00", "001", "111"): -Q(1, 48),
    }
    sing = {("00001111",): 1}
    x, y, z = ({k: v} for k, v in triple.items())
    one = jets.tree([1, 0, 0, 0, 0])
    first = jets.tree([0, -4, 0, 0, -1])
    second = jets.tree([0, 0, 6, 4, 0])
    cross = jets.combine((1, jets.tree([0, -4, 6, 4, -1])), (-1, first), (-1, second))

    def mixed(vec, part):
        data = jets.combine((1, jets.tree(vec)), (-1, one), (-1, part))
        assert all(w[0] == "" for w in data)
        return {w[1:]: x for w, x in data.items()}

    tables = {
        "theta": jets.combine((1, bare), (-1, d), (-1, triple)),
        "55": jets.combine((SCALE, sing)),
        "51": jets.combine(
            (SCALE, mixed([1, -4, 0, 0, -1], first)), (2 * SCALE, {("0000", "1111"): 1})
        ),
        "52": jets.combine((SCALE, mixed([1, 0, 6, 4, 0], second))),
        "11": jets.combine((SCALE, first), (-1, d), (1, x)),
        "12": jets.combine((SCALE, cross), (2, y)),
        "22": jets.combine((SCALE, second), (-1, y), (1, z)),
    }
    out = {}
    for k, table in tables.items():
        prim, eps = jets.complete(table)
        out[k] = {
            "primitive": {"|".join(q): str(x) for q, x in sorted(prim.items())},
            "epsilon_relations": [["|".join(q), j, str(t)] for (q, j), t in eps],
        }
    return out


def independent(data):
    # Different trace reduction: use all 24 x 24 component assignments.
    d = {("", *k): SCALE * v for k, v in direct.expand(("0000", "1111")).items()}
    r = {k[1:]: v for k, v in d.items()}
    x = direct.combined((-Q(1, 144), direct.expand(("0", "000", "1111"))))
    y = direct.combined((Q(1, 192), direct.expand(("00", "00", "1111"))))
    z = direct.combined((-Q(1, 48), direct.expand(("00", "001", "111"))))
    # Differentiate each trace. None means no spectator trace.
    terms = [(5, None, "5")] + [
        (b * j, 5 - j, str(k)) for k, b in ((1, -5), (2, 10)) for j in (k, 5 - k)
    ]
    result = {k: defaultdict(Q) for k in ("55", "51", "52", "11", "12", "22")}
    for (a, i, u), (b, j, v) in product(terms, repeat=2):
        key = "".join(sorted((u, v), key="512".index))
        spectator = () if i is None else ("0" * i,)
        after = () if j is None else ("1" * j,)
        bridge = "0" * (4 - (i or 0)) + "1" * (4 - (j or 0))
        direct.add(result[key], spectator + (bridge,) + after, SCALE * Q(a * b, 25))
    targets = {
        "theta": direct.combined(
            (1, direct.graphs()), (-1, d), (-1, x), (-1, y), (-1, z)
        ),
        "55": direct.combined((1, result["55"])),
        "51": direct.combined((1, result["51"]), (2, r)),
        "52": direct.combined((1, result["52"])),
        "11": direct.combined((1, result["11"]), (-1, d), (1, x)),
        "12": direct.combined((1, result["12"]), (2, y)),
        "22": direct.combined((1, result["22"]), (-1, y), (1, z)),
    }
    for name, w in data.items():
        actual = direct.differentiate(w["primitive"])
        expected = targets[name]
        residual = direct.combined((1, expected), (-1, actual))
        assert not residual
        if actual:
            assert direct.differentiate(w["primitive"], flip=True) != expected
        print(
            name,
            "primitive terms",
            len(w["primitive"]),
            "expanded target",
            len(expected),
            "residual",
            len(residual),
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("checks require assertions")
    data = certificates()
    independent(data)
    text = json.dumps(data, sort_keys=True, indent=2) + "\n"
    path = Path(__file__).with_name("wall.json")
    if sys.argv[1:] == ["--write"]:
        path.write_text(text)
    assert path.read_text() == text
    print("wall.json replayed")
