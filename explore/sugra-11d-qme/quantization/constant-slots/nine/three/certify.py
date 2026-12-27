"""Audit the degree-three transfer bounds and the small remaining direct ranks."""

from argparse import ArgumentParser
from base import *
from incoming import load, correction
from check_preceding import verify


def extract(path):
    result = {}
    for line in path.read_text().splitlines():
        z = line.split()
        if z and z[0] == "cell":
            h, S, i, j, k, n, v = map(int, z[1:])
            assert h == 3 and (S, (i, j, k)) not in result
            result[S, (i, j, k)] = n, v
    return result


def multiplicity(l, A, S):
    if sum(l) + 1 < S:
        return 0
    return sum(
        v * f["prodL"](k, sum(l) + 1 - S).get(l, 0)
        for k, v in A.items()
        if v and sum(k) == S
    )


def report(log, bench=False):
    verify()
    E = load()
    A = prev()
    U = groups(A)
    assert len(U) == 324 and len(E) == 29
    T = extract(log)
    assert len(T) == 5 * len(U)
    totals = []
    for S in range(1, 6):
        cells = []
        for l in U:
            n, r = T[S, l]
            assert (
                n == T.get((S - 1, l), (0, 0))[1] + multiplicity(l, A, S)
                and 0 <= r <= n
            )
            cells.append((n, r))
        totals.append(tuple(sum(x) for x in zip(*cells)))
    print("transferred", totals, flush=True)
    Z = {}
    for l in U:
        raw = T[5, l][1]
        gain = correction(l, E)
        top = multiplicity(l, A, 5)
        assert raw >= gain + top and gain >= 0
        Z[l] = raw, gain, top, raw - gain - top
    recorded = list(rows("transfer.tsv"))
    assert len(recorded) == len(Z) and {r[:3]: r[3:] for r in recorded} == Z
    print(
        "raw incoming top remaining",
        [sum(v[i] for v in Z.values()) for i in range(4)],
        flush=True,
    )
    R = {l: v[-1] for l, v in Z.items() if v[-1]}
    direct = list(rows("direct.tsv"))
    assert len(direct) == 9 and {l for l in R if sum(l) >= 5} == {r[:3] for r in direct}
    assert {l: v for l, v in R.items() if sum(l) <= 4} == {
        (9, -3, -3): 6,
        (9, -2, -4): 6,
        (9, -2, -3): 6,
        (10, -3, -3): 3,
    }
    with worker() as w:
        for i, j, k, S, n, x, y, r in direct:
            l = i, j, k
            assert S >= max(U[l]) and S <= sum(l) + 1
            pair = f["check"](w, l, 3, 3, S)
            assert pair == (n, x, y, r) and r == int(l == (10, -2, -3))
            print("direct", *l, S, *pair, flush=True)
        benchmarks = list(rows("benchmarks.tsv"))
        assert len(benchmarks) == 81
        for i, j, k, S, n, x, y, r in benchmarks:
            l = i, j, k
            assert 3 <= S <= 5 and n - x - y == r
            assert T[S, l][1] - correction(l, E) == r, (S, l, r)
            if bench:
                assert f["check"](w, l, 3, 3, S) == (n, x, y, r)
        print("direct comparisons", len(benchmarks), flush=True)
        w.stdin.close()
    L = extract(here / "transfer/long3.log")
    cases = {k for k in U if k[0] == 12 and 6 <= sum(k) <= 8}
    assert len(cases) == 12 and len(L) == 6 * len(cases)
    for k in cases:
        assert L[6, k][1] == correction(k, E)
    print(
        "six-level check",
        len(cases),
        sum(L[5, k][1] for k in cases),
        sum(L[6, k][1] for k in cases),
        flush=True,
    )


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("--log", default="transfer/test3.log")
    p.add_argument("--frames", action="store_true")
    p.add_argument("--low", action="store_true")
    p.add_argument("--benchmarks", action="store_true")
    args = p.parse_args()
    report(here / args.log, args.benchmarks)
    if args.low:
        check_low()
    if args.frames:
        check_cup()
        for prime in (1009, 1013):
            subprocess.run(
                [sys.executable, "-Bu", "frame.py", "--prime", str(prime)],
                cwd=here,
                check=True,
            )
