"""Compare neighboring ranks at each nonzero preceding type, h=3,a=2."""

from fixed import *


def run():
    with subprocess.Popen(
        [str(base / "compact1009")],
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        text=True,
    ) as p:
        for k, d in sorted(prev().items(), key=lambda item: (sum(item[0]), item[0])):
            if not d:
                continue
            A = [f["rank"](p, k, j, 2, sum(k) + 1, 0) for j in range(1, 5)]
            R = [A[i][0] - A[i][1] - A[i - 1][1] for i in (1, 2, 3)]
            assert R[1] <= d and min(R) >= 0, (k, d, R)
            print("adj", *k, *[a for t in A for a in t], *R, flush=True)
        p.stdin.close()


if __name__ == "__main__":
    run()
