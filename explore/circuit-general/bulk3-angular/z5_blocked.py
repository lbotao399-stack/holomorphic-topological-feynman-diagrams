"""Exact blocking of a large two-star reduction by the outside exponents."""

from collections import Counter
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryDirectory
from zlib import crc32
from flint import fmpq
from z5_squares import star, report


def blocked(edges, values, v, q, steps):
    if len(values) < 240000:
        return star(edges, values, v, q, steps)
    outside = [j for j, edge in enumerate(edges) if v not in edge]
    assert len(outside) == len(edges) - 3 and q < 10
    size = len(values)
    with TemporaryDirectory() as folder:
        paths = [Path(folder) / str(i) for i in range(32)]
        with ExitStack() as ctx:
            files = [ctx.enter_context(path.open("wb")) for path in paths]
            for powers, c in values.items():
                assert len(powers) == len(edges) and min(powers) > 0 and max(powers) < q
                key = bytes(powers[j] for j in outside)
                files[crc32(key) % len(files)].write(powers + str(c).encode() + b"\n")
        if isinstance(values, dict):
            values.clear()
        result = {}
        stats = Counter()
        groups = terms = seen = 0
        E = None
        for path in paths:
            with path.open("rb") as src:
                block = {
                    z[: len(edges)]: fmpq(z[len(edges) : -1].decode()) for z in src
                }
            seen += len(block)
            if not block:
                continue
            records = []
            fresh, out = star(edges, block, v, q, records)
            if E is not None:
                assert E == fresh
            E = fresh
            (rec,) = records
            groups += rec["groups"]
            terms += rec["triangle"]
            stats.update(rec["perimeter_exponents"])
            for k, z in out.items():
                t = result.get(k, 0) + z
                if t:
                    result[k] = t
                else:
                    result.pop(k, None)
        assert seen == size and E
        steps.append(
            dict(
                vertex=v,
                input=seen,
                groups=groups,
                triangle=terms,
                perimeter_exponents={k: stats[k] for k in sorted(stats, key=int)},
                merged=len(result),
            )
        )
        report("merged", v, seen, len(result))
        return E, result


def current(chain, edge, component):
    """Accumulate scalar products against one adjugate entry at a time."""
    engine = chain.engine
    v = engine.flow[edge][component]
    value = chain.context.constant(0)
    if v:
        value = chain.U * chain.base * fmpq(v.numerator, v.denominator)
    for r in range(engine.G.loops):
        if not (c := engine.C[r][edge]):
            continue
        for s in range(engine.G.loops):
            if chain.moments[s][component]:
                value -= chain.adjugate[r][s] * chain.moments[s][component] * c
    return engine._bounded(value)
