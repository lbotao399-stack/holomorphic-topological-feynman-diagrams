"""Distinguish one of ten chains before identifying the 54 subdivision types."""

from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
import sys
from types import SimpleNamespace

from flint import nmod_mat
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import rank as r


def cases():
    permutations_E = [
        tuple(r.EDGES.index(tuple(sorted((p[u], p[v])))) for u, v in r.EDGES)
        for p in permutations(range(5))
    ]
    seen = set()
    for idx, row in enumerate(r.census()):
        L = row["lengths"]
        for mark in range(10):
            labels = {tuple(L[j] for j in pe) for pe in permutations_E if pe[0] == mark}
            # Restore the original labels with the chosen chain at position zero.
            if seen & labels:
                assert labels <= seen
                continue
            seen.update(labels)
            yield idx, mark, min(labels), len(labels)
    assert len(seen) == 4680


def grid():
    plan = r.shape_plan((0, 4, 7))
    ls = plan.lower_set
    # The marked column has exponent zero. Use g1 as unit of scale.
    test = ls.dig[:, 0] == 0
    ex = plan.exponents()[test]
    ex[:, [0, 1]] = ex[:, [1, 0]]
    support = plan.support_mask(ex)
    sub = SimpleNamespace(
        M=len(ex),
        K=ls.K,
        cube=ls.cube[test],
        dig=np.ascontiguousarray(ls.dig[test]),
        stride=ls.stride,
    )
    assert np.array_equal(sub.dig, ex[:, 1:] - ex[:, 1:2] * np.eye(1, 9, dtype=int))
    assert plan.grid_laplacian_bound < r.P and plan.gauge == 0
    return sub, ex[support].astype(np.int32), support


def main(indices=None):
    ls, ex, mask = grid()
    lines = r.prepare_lines(ls)
    tt = r.tt()
    dll = r.lib()
    H = np.empty((ls.M, 37), dtype=np.uint32)
    dll.prepare(ls.M, ls.dig, H)
    S = np.empty(ls.M, dtype=np.uint32)
    table = r.Periods()
    periods = np.asarray((table.integers % r.P).tolist(), dtype=np.int64)
    periods = (
        periods
        * np.array([pow(d, -1, r.P) for d in table.scales], dtype=np.int64)
        % r.P
    )
    seeds = (-1, -2, -3)
    result = dict(
        prime=r.P,
        nodes=ls.M,
        supported=len(ex),
        period_sha256=table.digest,
        matrices=[r.sources(seed) for seed in seeds],
        cases=[],
    )
    for i, (idx, mark, L, size) in enumerate(cases()):
        if indices and i not in indices:
            continue
        powers = 5 + np.asarray(L, dtype=np.int32) - ex
        assert powers.min() > 0 and powers.max() < 9
        vectors = periods[table.shifted(table.halves(powers), ())]
        found = []
        digest = sha256()
        for seed in seeds:
            coeff, factor = r.blocks(L, seed)
            dll.values(ls.M, H, coeff, factor, S)
            dll.transform(len(lines), lines, tt, S)
            assert not np.any(S[~mask])
            reduced = S[mask]
            digest.update(reduced.astype("<u4").tobytes())
            found.append(((reduced.astype(np.int64) @ vectors) % r.P).tolist())
        det = int(nmod_mat(found, r.P).det())
        print(i, idx, mark, L, det, found, file=sys.stderr, flush=True)
        result["cases"].append(
            dict(
                index=idx,
                mark=mark,
                lengths=L,
                orbit=size,
                residues=found,
                det=det,
                sha256=digest.hexdigest(),
            )
        )
    assert all(row["det"] for row in result["cases"])
    if not indices:
        assert len(result["cases"]) == 437
    return result


if __name__ == "__main__":
    print(json.dumps(main(list(map(int, sys.argv[1:]))), indent=2))
