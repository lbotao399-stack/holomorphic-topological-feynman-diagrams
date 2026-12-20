"""Replay the actual P14 rational witness, including both full dual identities."""

import gzip
import json
from itertools import combinations

from flint import fmpq
from invariants import basis, expand
from operator_ls import (
    C,
    declare_sector,
    derivative,
    gauge,
    he,
    kind,
    q0,
    q1,
    rho,
    theta,
)
from published import LOG14, LOG17, P14, folder, read


def poly(rows):
    f = {tuple(w): fmpq(z) for w, z in rows}
    assert len(rows) == len(f) and all(f.values())
    return f


def dot(poly, dual):
    return sum(poly.get(w, 0) * z for w, z in dual.items())


def degree(P):
    return max(
        sum(theta(kind(i)[0]) for i in part) for w in P for part in combinations(w, 3)
    )


def replay(repo):
    cert = json.loads(gzip.decompress(read(repo, P14)))
    assert (fmpq(cert["rho"]), fmpq(cert["h_e"])) == (rho, he)
    source, correction, lam, mu = (
        poly(cert[field]) for field in ("O0", "O1", "lam", "mu")
    )
    expected = {
        "src": (7, 0, 0, 0, 5),
        "o1": (4, 0, 1, 1, 4),
        "d1": (4, 0, 1, 1, 5),
        "tgt": (1, 0, 2, 2, 4),
        "tgm": (1, 0, 2, 2, 3),
    }
    assert {k: tuple(v) for k, v in cert["sectors"].items()} == expected
    for p, k in zip(
        [source, correction, lam, mu], ["src", "o1", "tgt", "d1"], strict=True
    ):
        assert declare_sector(p) == expected[k]
    for p in [source, correction]:
        assert not any(gauge(C, m, p) for m in range(8))
    print("gauge invariance, eight generators on both cochains")
    assert not q0(source)
    s = q0(correction)
    u = q1(source)
    assert s and s.keys() == u.keys() and all(u[w] == -z for w, z in s.items())
    assert declare_sector(s) == expected["d1"]
    assert degree(source) == 5
    residual = q1(correction)
    assert residual and declare_sector(residual) == expected["tgt"] and not q0(residual)
    overlap = dot(residual, lam)
    assert overlap == dot(s, mu) != 0
    assert overlap == fmpq(cert["checks"]["lam_R"])
    print(
        "P14 support O0,O1,Q1O0,R", len(source), len(correction), len(u), len(residual)
    )
    print("Q2 excluded by maximum input degree", degree(source))
    for key in ("tgm", "o1"):
        n = nonzero = 0
        for words in basis(expected[key]).values():
            for w in words:
                p = expand(w)
                n += 1
                nonzero += bool(p)
                if key == "tgm":
                    assert not dot(q0(p), lam)
                else:
                    assert dot(q1(p), lam) == dot(q0(p), mu)
        assert n == cert["checks"]["words_" + key]
        print("dual check", key, "words", n, "nonzero", nonzero)
    print("dual supports", len(lam), len(mu))
    print("lambda Q1 O1 = mu Q0 O1 =", overlap)
    for file, p in ((LOG14, 0), (LOG17, 1)):
        raw = read(repo, file)
        summary = json.loads(
            raw[raw.index(b'{"hit"') :]
            if b'{"hit"' in raw
            else raw[raw.index(b'{\n "hit"') :]
        )
        assert summary["field"] == "Q"
        assert overlap == fmpq(summary["checks"]["lam_R"])
        if p:
            source, correction, residual = map(
                derivative, (source, correction, residual)
            )
            assert degree(source) == 5
            assert not q0(source)
            h = q0(correction)
            assert h and h == {w: -v for w, v in q1(source).items()}
            assert q1(correction) == residual and not q0(residual)
            print(
                "translated support O0,O1,Q1O0,R",
                len(source),
                len(correction),
                len(h),
                len(residual),
            )
        for z, k in zip([source, correction, residual], ["O0", "O1", "R"], strict=True):
            assert len(z) == summary[k + "_terms"]


if __name__ == "__main__":
    replay(folder())
