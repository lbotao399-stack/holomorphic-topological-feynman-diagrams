"""Exceptional rational roots by unrestricted inputs and explicit derivative images."""

import importlib.util
from pathlib import Path
import json


def load(name):
    spec = importlib.util.spec_from_file_location(
        "independent", Path(__file__).with_name(f"2026-12-13-{name}.py")
    )
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


W = load("level-eleven")
from pure_bound import derivative

H = load("pure-three-four-complete")
P = H.P


def roots(q, a, low):
    aug = []
    derivatives = []
    for h in range(low, a + 1, 2):
        for w in W.basis(h, 3, 11):
            v = W.apply({w: 1}, q)
            if h > low:
                v.update(W.apply({w: 1}, q, "two"))
            aug.append(v)
        derivatives.extend(derivative({w: W.Q(1)}) for w in W.basis(h, 4, 10))
    d = W.rank(derivatives)
    assert d == len(derivatives)
    r = W.rank(derivatives + aug)
    result = dict(
        q=q, first=low, last=a, raw=len(aug), derivatives=d, combined=r, rank=r - d
    )
    W.show(result)
    return result


def polar():
    src = list(H.words(6, 5))
    dst = list(H.words(4, 7))
    target = [{(4, t): c for t, c in P.act(w, 4).items()} for w in dst]
    source = [{(6, t): c for t, c in P.act(w, 6).items()} for w in src]
    top = [
        v | {(4, t): c for t, c in P.act(w, 6, True).items()}
        for w, v in zip(src, source)
    ]
    even = []
    for i in range(4):
        for t in H.slots(i, 8):
            for x in range(1, 3 - i):
                for y in range(1, 4 - i - x):
                    for w in P.jets(x, y, 3 - i):
                        even.append(tuple(sorted(t + w)))
    assert (
        len(src) == 68
        and len(dst) == 535
        and len(even) == 5
        and len(list(H.words(8, 3))) == 3
    )
    assert all(not list(H.words(i, 11 - i)) for i in range(9, 12))
    # Restrict permitted units to b, b±1 by replacing the avoided polynomial.
    P.avoid = P.t * (P.t**2 - 1)
    P.unit.cache_clear()
    result = []
    for block, n in (
        (source, 23),
        (target, 297),
        (target + top, 321),
        ([P.act(w, 8) for w in even], 3),
    ):
        r = P.rank(block)
        assert r[0] == n
        result.append(r)
    return result


if __name__ == "__main__":
    answer = polar()
    checks = [roots((3, 14), 3, 3), roots((1, -4), 3, 1), roots((1, -2), 4, 2)]
    assert [t["rank"] for t in checks] == [504, 524, 720]
    print(json.dumps(dict(roots=checks, poles=answer), indent=1))
