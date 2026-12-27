"""Rank bounds in the two symmetries of the preceding labelled fields."""

from fixed import *
from itertools import combinations
from functools import cache


def build():
    src = (base / "compact.cpp").read_text()
    src = src.replace(
        "          if (!by.count(ord))",
        """          for(int swaplabel=0;swaplabel<2;swaplabel++){
          if(swaplabel){swap(q[n-2],q[n-1]);swap(ord[n-2],ord[n-1]);}
          if (!by.count(ord))""",
    )
    src = src.replace(
        "terms.push_back({x, y, k, s, map0, &S});",
        """if(swaplabel)s*=-LABEL;
            terms.push_back({x, y, k, s, map0, &S});
          }""",
    )
    (here / "exchange.cpp").write_text(src)
    for k in [-1, 1]:
        subprocess.run(
            [
                "c++",
                "-O3",
                "-std=c++20",
                "-DPRIME=1009",
                f"-DLABEL={k}",
                str(here / "exchange.cpp"),
                "-o",
                str(here / f"exchange{k}"),
            ],
            check=True,
        )


@cache
def adams(m):
    A = Counter()
    for i in range(m + 1):
        for j in range(m + 1 - i):
            for k in range(3):
                A[
                    tuple(2 * (x - (l == k)) for l, x in enumerate((i, j, m - i - j)))
                ] += 1
    for i in range(m):
        for j in range(m - i):
            A[2 * i, 2 * j, 2 * (m - i - j - 1)] -= 1
    return +A


def trace(mu, h):
    total = 0
    for m in f["Mprofiles"](mu, h, 2, sum(mu) + 1, 0):
        if m[-1] != m[-2]:
            continue
        A = f["coeff"](m[:h])
        for a, x in A.items():
            for b, y in adams(m[-1]).items():
                z = tuple(v + w + 2 - j for j, (v, w) in enumerate(zip(a, b)))
                if len(set(z)) != 3:
                    continue
                i, j, k = sorted(z, reverse=True)
                if (i - 2, j - 1, k) != mu:
                    continue
                total += x * y * (-1) ** sum(v < w for v, w in combinations(z, 2))
    return total


def run():
    if not (here / "exchange1").exists():
        build()
    for k in (1, -1):
        with subprocess.Popen(
            [str(here / f"exchange{k}")],
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            text=True,
        ) as p:
            for line in (here / "adjacent.log").read_text().splitlines():
                if not line.startswith("adj "):
                    continue
                *a, r2, r3, r4 = map(int, line.split()[1:])
                if not r4:
                    continue
                mu = tuple(a[:3])
                A = [f["rank"](p, mu, j, 2, sum(mu) + 1, 0) for j in range(1, 5)]
                dims = [(d + k * trace(mu, j)) // 2 for j, (d, x) in enumerate(A, 1)]
                R = [dims[i] - A[i][1] - A[i - 1][1] for i in (1, 2, 3)]
                assert min(R) >= 0, (mu, k, R, A, dims)
                print(
                    "sector",
                    *mu,
                    k,
                    *[v for i, (d, x) in enumerate(A) for v in (dims[i], x)],
                    *R,
                    flush=True,
                )
            p.stdin.close()


if __name__ == "__main__":
    run()
