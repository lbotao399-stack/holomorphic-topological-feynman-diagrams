"""Replay the two-wave ranks and the highest quadratic cup on the remaining type."""

from argparse import ArgumentParser
from contextlib import chdir
from pathlib import Path
from runpy import run_path
from shutil import copyfile
import subprocess
import sys
from tempfile import TemporaryDirectory

assert __debug__
here = Path(__file__).resolve().parent
normal = here.parents[1] / "normal"
sys.path.insert(0, str(here.parent))
from cup import compile_cup
from first9 import f

prime = 1009


def incoming():
    def polynomial(highest, q):
        p = 31 - sum(highest) - q
        return sum(
            n * f["prodL"](v, q).get((10, 10, 9), 0)
            for v, n in f["prodL"](highest, p).items()
        )

    def frame(highest, q):
        p = 31 - sum(highest) - q
        total = 0
        for u in (0, 2):
            for v in (0, 1):
                a, b, _ = sorted(
                    (9 + (u == 0) + (v == 0), 10 - p + (v == 1), 10 - q + (u == 2)),
                    reverse=True,
                )
                i, j, k = highest
                total += max(0, 1 + min(i, a + b - k) - max(j, a + b - j, a))
        return total

    marked = [(9, 0, -4), (10, -2, -3), (11, -2, -3), (12, -2, -3)]
    for s, raw, poly in [(5, 13, 13), (6, 16, 10), (7, 24, 4)]:
        got = [
            sum(op(v, q) for v in marked if sum(v) == s for q in range(32 - s))
            for op in (frame, polynomial)
        ]
        assert got == [raw, poly]
        print("degree-four", s, "frame", raw, "polynomial", poly)
    for op in (frame, polynomial):
        assert [(q, op((9, 0, 0), q)) for q in range(23) if op((9, 0, 0), q)] == [(11, 1)]
    print("degree-five (9,0,0) p 11 q 11 multiplicity 1")


def rational():
    detect = run_path(str(normal / "five-witness.py"))["detect"]
    detect(4, 1, (12, -2, -3), False)
    detect(5, 1, (15, -3, -3), True)
    sys.stdout.flush()


def first_action():
    # Repeat the first frame test of ../joint9.py over the rationals.
    # Load only the Taylor bases, differential, elimination and action.
    path = here.parents[1] / "ten/two_waves.py"
    src = path.read_text()
    code = (
        src[src.index("from collections"):src.index("from flint")]
        + src[src.index("AX = range(3)"):src.index("def rank(B)")]
        + src[src.index("def states("):src.index("def preimage(")]
    )
    code = code.replace(" % P", "")
    for a in ("w[2] + 1", "d[key]"):
        old = f"pow({a}, -1, P)"
        assert code.count(old) == 1
        code = code.replace(old, f"Fraction(1, {a})")
    scope = {"D": 10, "marked": True}
    exec(compile("from fractions import Fraction\n" + code, str(path), "exec"), scope)

    def rank(rows):
        return len(scope["span"]([{i: x for i, x in enumerate(r) if x} for r in rows]))

    pair = scope["pair"]

    def frame(h, s, side):
        top = 12 + h
        for q in range(31 - s - top, top + 1):
            for u, v, w in scope["states"](h, s, q):
                X, Y = scope["cohom"](h, w)
                assert len(X) == len(Y) == rank([[pair(x, y) for x in X] for y in Y])
                for field in (X, Y)[side]:
                    yield q, {(u, v, t): c for t, c in field.items()}

    source = list(frame(4, 5, 0))
    rows = []
    for q, y in frame(5, 6, 1):
        row = [0] * len(source)
        for i in (1, 2):
            for t, c in y.items():
                z = scope["extra"](t, i, 1)
                for j, (r, x) in enumerate(source):
                    if r == q + (i == 2):
                        row[j] += c * pair(z, x)
        rows.append(row)
    got = (len(rows), len(source), rank(rows))
    assert got == (10, 13, 5)
    print("rational first-action rows columns rank", *got, flush=True)


def build():
    # Reuse the profile basis and cup code of the five-input calculation.
    # Keep generated C++ sources, profile files and executables temporary.
    Path("normal").mkdir()
    Path("nine").mkdir()
    copyfile(normal / "five.cpp", "normal/five.cpp")
    copyfile(here.parent / "compact.py", "nine/compact.py")
    subprocess.run([sys.executable, "-IB", "nine/compact.py", str(prime)], check=True)
    compile_cup(prime)
    compact = Path("nine/compact.cpp").read_text()
    cup = Path("cup.cpp").read_text()
    Path("joint.cpp").write_text(
        compact[: compact.index("int main()")] + cup[cup.index("int main()") :]
    )
    subprocess.run(
        ["c++", "-O3", "-std=c++20", f"-DPRIME={prime}", "joint.cpp", "-o", "joint"],
        check=True,
    )


def profiles(highest, cutoff):
    text, dim = f["mdata"](highest, 5, 1, cutoff, 0)
    lines = text.splitlines()
    n, h, count, tests, d = map(int, lines[0].split())
    assert (n, h, d) == (6, 5, dim) and tests > 0
    return count, tests, d, lines[1:-tests], lines[-tests:]


def cup_test():
    build()
    mu, nu = (9, 0, 0), (11, 0, -1)
    with subprocess.Popen(
        ["./nine/compact1009"], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True
    ) as program:
        for weight in ((10, 0, 0), (9, 1, 0)):
            assert f["prodL"](weight, 0)[mu] == 1
            check = f["check"](program, weight, 5, 0, 10)
            assert check[-1] == 0
            print("tail", weight, *check, flush=True)
        x = f["rank"](program, mu, 4, 1, 9, 0)
        y = f["rank"](program, nu, 4, 1, 10, 0)
        assert (x, y) == ((2592, 1863), (4846, 3593))
        program.stdin.close()
        assert program.wait() == 0

    a, b, d, src, tests = profiles(mu, 9)
    c, e, z, dst, rows = profiles(nu, 10)
    header = " ".join(map(str, (6, 5, a + c, b + e, d + z, d, b)))
    text = "\n".join([header, *src, *dst, *tests, *rows]) + "\n"
    out = subprocess.check_output(["./joint"], input=text, text=True)
    n, total, rank = map(int, out.split())
    assert (n, d, z, total, rank) == (6, 3971, 8687, d + z, 7202)
    assert total == rank + x[1] + y[1]
    print("cup", mu, nu, d, z, x[1], y[1], rank, "remaining 0", flush=True)


def frame_test():
    subprocess.run(
        ["c++", "-O3", "-std=c++20", str(here / "frame.cpp"), "-o", "frame"],
        check=True,
    )
    subprocess.run(["./frame", "."], check=True)


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--only", choices=("cup", "frame"))
    args = parser.parse_args()
    incoming()
    rational()
    first_action()
    with TemporaryDirectory() as folder, chdir(folder):
        if args.only != "frame":
            cup_test()
        if args.only != "cup":
            frame_test()
