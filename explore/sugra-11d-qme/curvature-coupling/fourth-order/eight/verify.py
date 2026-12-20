"""Rebuild the 1067 by 1067 minor from integer plane waves and seed masks."""

from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
from subprocess import run
from sys import argv

from flint import nmod_mat

if not __debug__:
    raise RuntimeError("This replay needs assertions.")


def read(name):
    data = Path(name + ".txt").read_bytes()
    print(name, sha256(data).hexdigest(), flush=True)
    return data.splitlines(keepends=True)


def rational_test(row):
    w, *v = map(int, row.split())
    assert w == 1 and len(v) == 90
    for j in range(5):
        assert sum(v[j::10]) == 0
    for j in range(0, 90, 10):
        p, u = v[j : j + 5], v[j + 5 : j + 10]
        assert any(p) and sum(u) == 1 and set(u) <= {0, 1}
        if j < 80:
            assert sum(x * y for x, y in zip(p, u)) == 0
        else:
            assert any(x and not y for x, y in zip(p, u))


def compute(job):
    binary, data, width, rows = job
    part = run([binary, data + ".txt"], input=b"".join(rows), stdout=-1, check=True)
    block = [list(map(int, line.split())) for line in part.stdout.splitlines()]
    assert len(block) == len(rows)
    for line in block:
        assert len(line) == width and all(0 <= x < 251 for x in line)
    return block


def matrix_data(binary, name, n, waves, pool):
    assert len(read(name)) == n
    jobs = [(binary, name, n, waves[j : j + 33]) for j in range(0, len(waves), 33)]
    return [line for block in pool.map(compute, jobs) for line in block]


def main():
    _, first, last, *workers = argv
    waves = read("waves")
    assert len(waves) == 1067
    for w in waves:
        rational_test(w)
    with ThreadPoolExecutor(int(workers[0]) if workers else 3) as pool:
        a = matrix_data(first, "one", 933, waves, pool)
        b = matrix_data(last, "seven", 134, waves, pool)
    rows = [x + y for x, y in zip(a, b)]
    data = "".join(" ".join(map(str, line)) + "\n" for line in rows)
    print("matrix", sha256(data.encode()).hexdigest())
    leading = nmod_mat(a[:933], 251)
    schur = nmod_mat(b[933:], 251) - nmod_mat(a[933:], 251) * leading.solve(
        nmod_mat(b[:933], 251)
    )
    m = nmod_mat(rows, 251)
    det1, det2, det, rank = int(leading.det()), int(schur.det()), int(m.det()), m.rank()
    print("leading and Schur determinants mod 251", det1, det2)
    print("determinant mod 251", det, "rank", rank)
    assert (det1, det2, det, rank) == (212, 209, 132, 1067)
    assert det == det1 * det2 % 251
    print("nullity after the 23 incoming pivots", 1090 - 23 - rank)


if __name__ == "__main__":
    main()
