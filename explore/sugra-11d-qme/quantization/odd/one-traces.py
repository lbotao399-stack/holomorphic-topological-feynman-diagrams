"""Two trace multiplicities and the singular rank in one-traces.md."""

from pathlib import Path
from runpy import run_path

characters = run_path(str(Path(__file__).with_name("one-image.py")))
mon, vec, mp = (characters[name] for name in ("mon", "vec", "mp"))


def nodal_rank():
    # Q=z (y_1^2+y_2^2+y_3^2)+y_1^3+y_2^3+y_3^3.
    basis = mon(4)
    rows = {}
    P = 1009
    for i in range(4):
        if i < 3:
            derivative = [
                (3, tuple(2 * (r == i) for r in range(4))),
                (2, tuple((r == i) + (r == 3) for r in range(4))),
            ]
        else:
            derivative = [(1, tuple(2 * (r == j) for r in range(4))) for j in range(3)]
        for q in mon(2):
            line = [0] * len(basis)
            for c, u in derivative:
                line[basis.index(vec(q, u))] += c
            for j, h in enumerate(line):
                if h % P == 0:
                    continue
                if j not in rows:
                    rows[j] = [a * pow(h, -1, P) % P for a in line]
                    break
                for t in range(j, len(line)):
                    line[t] = (line[t] - h * rows[j][t]) % P
    return len(rows)


if __name__ == "__main__":
    rank = nodal_rank()
    assert rank == 34
    print("singular cubic rank modulo 1009", rank)
    quadratic = mp(11, 4, (7, 7, 7, 6), 2)
    print("quadratic trace", quadratic)

    linear = mp(11, 4, (7, 7, 7, 5), 1) - mp(11, 3, (7, 7, 7, 7), 1)
    print("linear trace", linear)
    upper = quadratic + linear + 1
    print("fourth-degree upper", upper)
    print("total upper", upper + 21 + 21 + 4)
    print("unreachable lower", 1516 - (upper + 21 + 21 + 4))
    assert (quadratic, linear, upper) == (39, 38, 78)
