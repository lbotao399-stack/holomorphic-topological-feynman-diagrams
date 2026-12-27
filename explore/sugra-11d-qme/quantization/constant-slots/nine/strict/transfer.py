"""Ranks with a last ordered wave in strict degrees four and five."""

import os, sys, subprocess, tempfile
from pathlib import Path
from collections import Counter
import numpy as np
from preceding import F, P, src, prev, delta, worker, ensure, prodL
import work


def blocks(w, inc, h, s, sources, cells, folder, keep):
    later = work.layer(h, s)
    selected = set(later)
    for mu in sources:
        selected.update(prodL(mu, s - sum(mu) + 1))
    mats = {}
    for nu in sorted(selected):
        if not any(
            work.choices(nu, sum(t) + 1 - s, t)
            for t, state in cells.items()
            if state[0] or nu in later
        ):
            continue
        item = work.block(w, inc, h, nu, sources, folder, keep)
        u, d, a, r, keys, rows, path = item
        print("block", h, s, *nu, d, a, r, u, len(keys), rows.shape[0], flush=True)
        mats[nu] = item
    return mats


def top(w, inc, s, folder):
    h = 4

    def get(mu, old, keep):
        u, d, a, r, keys, rows, path = work.block(w, inc, h, mu, old, folder, keep)
        print("upper", s, *mu, d, a, r, u, len(keys), len(rows), flush=True)
        return u, d, a, r, keys, rows, path

    leading = work.layer(h, s)
    old = {}
    for mu in leading:
        u, _, _, _, _, _, path = get(mu, {}, True)
        old[mu] = u, path
    targets = {t for mu in old for t in prodL(mu, 2)}
    if s == 8:
        targets = {(5, 3, 1)}
    mats = {t: get(t, old, False) for t in sorted(targets)}
    tot = 0
    gain = 0
    for t in sorted(F["candidates"](leading, 0, 9, 12)):
        states = {
            mu: {j: [] for j in range(len(work.choices(mu, sum(t) + 1 - s, t)))}
            for mu in leading
        }
        n = sum(leading[mu] * len(J) for mu, J in states.items())
        I = np.eye(n, dtype=np.int64)
        k = 0
        for mu, J in states.items():
            for j in J:
                J[j] = I[k : k + leading[mu]]
                k += leading[mu]
        assert k == n
        # New cohomology columns are free in their own level.
        v, _, m = work.convolve(
            (n, {mu: J for mu, J in states.items() if J}), mats, h, t, s + 1, False
        )
        gain += m - v
        tot += n
        assert m - v <= n
        print("action", s, *t, n, m - v)
    print("total", s, tot, gain, flush=True)


def compress_after_nine(states):
    rng = np.random.default_rng(235)
    out = {}
    for t, (n, Y) in states.items():
        k = n - delta(5, t)
        assert k >= 0
        if not k or sum(t) < 9:
            continue
        T = np.concatenate(
            [np.eye(k, dtype=np.int64), rng.integers(0, P, (n - k, k))], axis=0
        )
        out[t] = (
            k,
            {mu: {j: (L @ T) % P for j, L in mats.items()} for mu, mats in Y.items()},
        )
    return out


def five(w, inc, folder):
    h = 5
    states = {t: (0, {}) for t in sorted(F["candidates"](prev(h), 0, 9, 12))}
    sources = {}
    for s in range(6, 12):
        if s >= 10:
            states = {t: z for t, z in states.items() if z[0] and sum(t) + 1 >= s}
        assert states
        keep = s < 11
        mats = blocks(w, inc, h, s, sources, states, folder, keep)
        for mu, (u, d, a, r, keys, rows, path) in mats.items():
            if d and (u or keys):
                sources[mu] = u + len(keys), path
        initial = final = count = 0
        for t, z in states.items():
            v, Y, n = work.convolve(z, mats, h, t, s, keep)
            states[t] = v, Y
            print("cell", h, s, *t, n, v)
            initial += n
            final += v
            count += int(v > 0)
        print("quotient", h, s, initial, final, count, flush=True)
        if s == 9:
            states = compress_after_nine(states)
        if keep:
            sources = work.prepare(s, states, sources, folder)
            print(
                "compressed",
                h,
                s,
                len(sources),
                sum(v[0] for v in sources.values()),
                max((v[0] for v in sources.values()), default=0),
                flush=True,
            )
    assert not final


def run(mode):
    ensure()
    origin = Path.cwd()
    with tempfile.TemporaryDirectory() as tmp:
        try:
            os.chdir(tmp)
            subprocess.run(
                [sys.executable, "-B", str(src / "build.py"), str(P)], check=True
            )
            if mode == "4":
                work.run_chain(4, 7)
                return
            folder = Path("rows")
            folder.mkdir()
            with work.worker() as w, worker() as inc:
                if mode == "top":
                    top(w, inc, 7, folder)
                    top(w, inc, 8, folder)
                else:
                    assert mode == "5"
                    five(w, inc, folder)
                w.stdin.close()
                inc.stdin.close()
                assert w.wait() == inc.wait() == 0
        finally:
            os.chdir(origin)


if __name__ == "__main__":
    run(sys.argv[1])
