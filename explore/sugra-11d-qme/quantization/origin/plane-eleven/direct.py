"""Six direct marked-map checks on Chevalley–Eilenberg chains."""

import subprocess
from itertools import combinations
from pathlib import Path
from runpy import run_path

lib = run_path(str(Path(__file__).with_name("common.py")))
prior = lib["prior"]
rank = prior["rank"]


def samples(exe, prefix, p, alg, need):
    m, b, s, _, _, a, _ = p
    q, D = p.q - 1, p.D - m + 1
    marked = list(alg["terms"](q, D, s + 1, 1))
    r = b + s + 2
    assert m == 2 and b == 1 and r <= 8 and D <= 50 and 0 < q <= 4
    av = [a[0], 3] + [0] * (s + 1)
    cv = [2 if i == 0 and j > 1 else 0 for i, j in combinations(range(r), 2)]
    data = prefix + " ".join(map(str, [r - 1, s + 1, q, need, D, *av, *cv])) + "\n"
    logs = subprocess.check_output([exe], input=data, text=True).splitlines()
    assert len(logs) == need + 1 and int(logs[0].split()[0]) == len(marked)
    for line in logs[1:]:
        yield {w: c for w, c in zip(marked, map(int, line.split()), strict=True) if c}


def direct(exe, prefix, p):
    alg = prior["algebra"](p)
    q, D, s = p.q, p.D, p.s
    lift, terms = alg["lift"], alg["terms"]
    raw = list(terms(q, D, s, 0))
    n = len(raw)
    ro = rank(lift({w: 1}, q, 0)[1] for w in raw)
    imgs = [lift({w: 1}, q + 1, 0)[1] for w in terms(q + 1, D, s, 0)]
    ri = rank([w.copy() for w in imgs])
    assert n > ri + ro
    for h in samples(exe, prefix, p, alg, n - ri - ro):
        x, b = lift(h, q - 1, 1)
        assert not b
        alg["check_cycle"](x, 1)
        y = alg["mark"](x)
        del x
        alg["check_cycle"](y, 0)
        imgs.append(alg["project"](y, 0))
    gain = rank(imgs) - ri
    assert gain + ri + ro == n
    return n, ri, ro, gain


def jobs():
    for T, s in [(40, 4), (42, 4), (44, 4), (48, 2), (50, 2), (52, 2)]:

        def system(h, T=T, s=s):
            (v,) = [p for p, _ in lib["profiles"](T, 2, 11, s + h, h) if p.s == s + h]
            return v

        p = system(0)
        w = system(1)
        assert w.q == p.q - 2 and w.D == p.D - 1
        yield T, p, w


def main():
    base = prior["base"]
    assert base["p"] == 251
    for k in range(51):
        for q in range(6):
            base["hom"](q, k)
        base["solve"].cache_clear()
    print(
        "Positive Witt bracket through weight 50 in degrees zero to five at 251",
        flush=True,
    )
    prefix = prior["pair"]["operations"]()
    prev = sorted({v for _, _, w in jobs() for v in lib["pieces"](w)})
    assert max(p.q for p in prev) <= 3
    with lib["build"](lib["here"] / "ranks.cpp") as rankexe:
        ranks = lib["ranks"](rankexe, prefix, prev)
    for n, i, o in ranks.values():
        assert n == i + o
    print(
        "T s q D unmarked-dimension incoming outgoing gain preceding-pieces preceding-max",
        flush=True,
    )
    with lib["build"](lib["src"] / "plane-witt-pair.cpp") as exe:
        for T, p, w in jobs():
            values = [ranks[v][0] for v in lib["pieces"](w)]
            print(
                T,
                p.s,
                p.q,
                p.D,
                *direct(exe, prefix, p),
                len(values),
                max(values),
                flush=True,
            )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    main()
