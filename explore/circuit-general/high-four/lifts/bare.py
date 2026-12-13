"""Read strict witnesses or compute the bare integral at specified rational sources."""

from collections import Counter
from fractions import Fraction
from functools import cache
from math import lcm, prod
import gzip
import json

from chart import HERE, require, skeletons
from frames import get_row
from integrate import evaluator
from supplement import beta
from tails import chain_indices, suffix


@cache
def catalogue():
    return json.loads(gzip.decompress((HERE.parent / "census/catalogue.json.gz").read_bytes()))


def graph(D, index):
    require(D in (4, 5) and 0 <= index < len(catalogue()[str(D)]), "Dimension or index")
    sk, ls = catalogue()[str(D)][index][:2]
    return get_row(sk, tuple(map(int, ls)))


@cache
def archive():
    out = {}
    with gzip.open(HERE / "frames.jsonl.gz") as frames, gzip.open(
        HERE / "values.jsonl.gz"
    ) as values:
        for f, v in zip(frames, values, strict=True):
            D, i, sk, *_, r = json.loads(f)
            d, j, *coeff = json.loads(v)
            require((D, i) == (d, j), "Ordering")
            out[D, i] = (sk, r, coeff)
    with (HERE / "supplement.jsonl").open() as stream:
        for D, i, sk, *_, r, coeff in map(json.loads, stream):
            require(out[D, i][-1] == ["0"] * 3, "Only replace zero values")
            out[D, i] = (sk, r, coeff)
    return out


def witness(D, index):
    sk, r, coeff = archive()[D, index]
    waves = [[0] * D for _ in skeletons()[sk][0]] + r
    return tuple(map(tuple, waves)), tuple(map(Fraction, coeff))


scalar = cache(evaluator)


def bare(D, index, waves):
    """Input rows in increasing original vertex order. Output multiplies 1, zeta(3), zeta(5)."""
    g = graph(D, index)
    waves = [list(map(Fraction, row)) for row in waves]
    require(
        len(waves) == 4 * D - 2
        and all(len(row) == D for row in waves)
        and not any(map(sum, zip(*waves))),
        "Balanced sources",
    )
    if any(not any(waves[i]) for i in g["bivalent"]):
        return (Fraction(0),) * 3
    m = lcm(*(x.denominator for row in waves for x in row))
    source = [[int(x * m) for x in row] for row in waves]
    p = suffix(g, source, verbose=False)
    chains = chain_indices(g)
    terms = Counter()
    for b, c in p.terms():
        factors = [beta((1,) * len(ids), tuple(int(b[j]) for j in ids)) for ids in chains]
        powers, weights = zip(*factors)
        terms[powers] += int(c) * prod(weights)
    values = [0, 0, 0]
    for powers, n in terms.items():
        if n:
            for j, x in enumerate(scalar(g["sk"], D + 4)(powers)):
                values[j] += n * x
    return tuple(Fraction(str(x)) / m ** (4 * D) for x in values)


if __name__ == "__main__":
    for D, i in ((4, 505), (5, 10604)):
        waves, coeff = witness(D, i)
        require(bare(D, i, waves) == coeff, "Archive")
        scaled = [[Fraction(x, 3) for x in r] for r in waves]
        require(bare(D, i, scaled) == tuple(x / 3 ** (4 * D) for x in coeff), "Rational scaling")
        special = [[r[0]] * D for r in waves]
        require(not any(bare(D, i, special)), "Dependent sources")
        print(D, i, *coeff)
