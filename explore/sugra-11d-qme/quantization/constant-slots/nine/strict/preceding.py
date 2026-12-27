"""Earlier highest weights, direct ranks, and the Euler correction for the last label."""

from collections import Counter
from functools import cache
from pathlib import Path
from runpy import run_path
import subprocess, sys

assert __debug__
root = Path(__file__).resolve().parent
base = root.parent
src = base / "three/transfer"
sys.path.insert(0, str(src))
from pieri import F, prodL, P


def ensure():
    if not (base / "compact1009").exists() or not (base / "compact.cpp").exists():
        subprocess.run(
            [sys.executable, "-B", str(base / "compact.py"), "1009"], check=True
        )


def worker():
    ensure()
    return subprocess.Popen(
        [str(base / "compact1009")],
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        text=True,
    )


def transcript(name, h):
    for row in (root / name).read_text().splitlines():
        _, j, *v = row.split()
        if int(j) == h:
            yield tuple(map(int, v))


@cache
def lower(h):
    data = {z[:3]: z[3:] for z in transcript("low.log", h)}
    assert len(data) == len(list(transcript("low.log", h)))
    if h == 4:
        tests = F["candidates"](F["PREVIOUS"][4], 0, -5, 8)
    else:
        tests = {
            k: v
            for k, v in F["candidates"](F["PREVIOUS"][4], 2, -5, 9).items()
            if sum(k) <= 8
        }
    assert set(data) == set(tests), (h, set(tests) - set(data), set(data) - set(tests))
    for a, (S, d, x, y, u) in data.items():
        if h == 4:
            assert max(tests[a]) <= S <= sum(a) + 1
            assert not u or S == sum(a) + 1
            if sum(a) >= 9:
                assert S <= sum(a) - 1 and not u
        else:
            assert S == sum(a)
        assert d - x - y == u and u >= 0
        assert d == sum(F["msize"](a, m, h) for m in F["Mprofiles"](a, h, 5 - h, S, 0))
    return data


@cache
def prev(h):
    earlier = {a: t[-1] for a, t in lower(h).items() if t[-1]}
    if h == 4:
        earlier[(9, 0, -4)] = 1
        earlier.update(dict.fromkeys(F["MARKED_FOUR"], 1))
    else:
        earlier.update(dict.fromkeys(F["STRICT_FIVE"], 1))
    out = {}
    for z in transcript("adj45.log", h):
        mu = z[:3]
        a, b, c, d, e, f, g, k, l, m, n = z[3:]
        assert (c - b - d, e - d - f, g - f - k) == (l, m, n) and min(l, m, n) >= 0
        assert earlier[mu] == m
        out[mu] = (e, d, f, m)
    assert len(out) == len(earlier) == {4: 49, 5: 46}[h]
    return out


def gain(h, mu):
    s = sum(mu)
    dims = [
        sum(F["msize"](mu, m, i) for m in F["Mprofiles"](mu, i, 5 - h, s + 1, 0))
        for i in range(h + 1)
    ]
    return sum((-1) ** (h - 1 - i) * v for i, v in enumerate(dims[:-1])), dims[-1]


def weights(h):
    for s in range(h - 5, {4: 5, 5: 7}[h] + 1):
        for i in range(-5, 14):
            for j in range(-5, i + 1):
                k = s - i - j
                if -5 <= k <= j:
                    yield (i, j, k)


@cache
def prec(h):
    entries = list(transcript("prev.log", h))
    assert [v[:3] for v in entries] == list(weights(h))
    small = {}
    for z in entries:
        mu = z[:3]
        a, d, y, u, x = z[3:]
        assert gain(h, mu) == (a, d)
        assert prev(h).get(mu, (0,))[-1] == u
        assert 0 <= y <= d - u and x == a - d + y + u
        if x:
            small[mu] = x
    return small


@cache
def delta(h, t):
    old = (
        {(9, -2, -3): 2}
        if h == 4
        else {a: q[-1] for a, q in prev(4).items() if a[0] >= 9}
    )
    total = sum(
        b * prodL(k, sum(t) + 1 - sum(k)).get(t, 0)
        for k, b in prec(h).items()
        if sum(k) <= sum(t) + 1
    )
    return total - old.get(t, 0)


def check(w, h, section):
    if section in ("all", "inputs"):
        for i, (mu, (S, *data)) in enumerate(sorted(lower(h).items())):
            assert F["check"](w, mu, h, 5 - h, S) == tuple(data), (mu, data)
            if i % 20 == 0:
                print("checked", h, i, mu, flush=True, file=sys.stderr)
    if section in ("all", "adjacent"):
        for z in transcript("adj45.log", h):
            mu = z[:3]
            assert (
                tuple(
                    x
                    for i in range(h - 2, h + 2)
                    for x in F["rank"](w, mu, i, 5 - h, sum(mu) + 1, 0)
                )
                == z[3:11]
            ), mu
    if section in ("all", "euler"):
        for z in transcript("prev.log", h):
            mu = z[:3]
            assert F["rank"](w, mu, h, 5 - h, sum(mu) + 1, 0) == z[4:6], mu


if __name__ == "__main__":
    for h in (4, 5):
        cells = F["candidates"](prev(h), 0, 9, 12)
        counts = Counter()
        for mu, q in prev(h).items():
            counts[sum(mu)] += q[-1]
        print(
            "earlier",
            h,
            len(lower(h)),
            len(prev(h)),
            sorted(counts.items()),
            len(cells),
            sum(delta(h, a) for a in cells),
            flush=True,
        )
        if len(sys.argv) > 1:
            assert sys.argv[1] in ("inputs", "adjacent", "euler", "all")
            with worker() as w:
                check(w, h, sys.argv[1])
                w.stdin.close()
                assert w.wait() == 0
            print("verified", h, sys.argv[1], flush=True)
