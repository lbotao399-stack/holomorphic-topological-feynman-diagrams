"""Two translations, six ideal arguments and simultaneous line and shear tests."""

from math import comb
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent


def test(program, inputs, tmp):
    app = Path(tmp) / program
    subprocess.run(
        [os.environ.get("CXX", "c++"), "-std=c++20", "-O3",
         str(here / (program + ".cpp")), "-o", app], check=True
    )
    lines = "".join(" ".join(map(str, t)) + "\n" for t in inputs)
    rows = subprocess.check_output([app], text=True, input=lines).splitlines()
    for w, row in zip(inputs, rows, strict=True):
        data = tuple(map(int, row.split()))
        assert data[:len(w)] == w
        print(row, flush=True)
        yield data[len(w):]


def run(tmp):
    # Upper bounds on the generator degrees for the nonzero positions.
    starts = {
        (18, 0): 6, (18, 1): 3, (18, 2): 0,
        (19, 0): 6, (19, 1): 3, (19, 2): 0,
        (20, 0): 3, (20, 1): 3,
        (21, 0): 3, (21, 1): 0,
    }
    positions = [(m, b) for m in range(18,24) for b in range(7) if m+b < 24 or m < 22]
    inputs = sorted(
        {(m, b, 8-b) for m,b in positions}
        | {(m,b,s) for (m,b),s in starts.items()}
        | {(21,0,0), (21,0,2)}
    )
    args = [(6, m, b, d, 7, 0, 1) for m, b, d in inputs]
    print("N m b d cap extra positive dimension outgoing incoming remainder")
    size = {}
    for (m,b,d), (dim, left, right, rem) in zip(
        inputs, test("mixed-ideal", args, tmp), strict=True
    ):
        assert left + right + rem == dim
        assert rem >= 0
        size[m,b,d] = rem
    for m,b in positions:
        if (m,b) not in starts:
            assert size[m,b,8-b] == 0
            continue
        s = starts[m,b]
        assert 0 < size[m,b,8-b] == size[m,b,s]
    assert size[21,0,0] == size[21,0,2] == 1

    needed = []
    for (m,b), top in sorted(starts.items()):
        for k in range(17,m):
            n = m-k
            for s in range(top+1):
                if (m,b) == (21,0) and s in (1,2):
                    continue
                if 8-b-s <= comb(n,2):
                    needed.append((k,m,b,s))
    assert needed == [(17,21,0,3)]
    print("k m b s slots p u twice-weight columns rows rank remainder")
    for n,d,u,wt,cols,rows,rank,rem in test("mixed-six-shear", needed, tmp):
        assert (n,d,u,wt) == (4,5,26,48)
        assert (cols,rows,rank,rem) == (20887,41543,20887,0)
    print("All zero in frame degree zero from order seventeen")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    with TemporaryDirectory() as tmp:
        run(tmp)
