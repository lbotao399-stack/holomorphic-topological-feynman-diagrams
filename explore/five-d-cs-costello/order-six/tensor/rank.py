"""Upper bounds and a matching independent-point certificate, without integration."""

from collections import Counter
from hashlib import sha256
from io import StringIO
from itertools import permutations
import json
from pathlib import Path
import runpy
import subprocess
from tempfile import TemporaryDirectory

from flint import fmpz_mat, nmod_mat

BASE = Path(__file__).resolve().parents[1]
CHECK = runpy.run_path(str(BASE / "color-spans/verify.py"))
P = CHECK["PRIME"]
INDICES = (
    655,
    896,
    925,
    1043,
    1333,
    1337,
    1351,
    1394,
    1733,
    1783,
    1920,
    2024,
    2082,
    2455,
    2500,
    3038,
    3162,
    3283,
    3745,
    3846,
    3900,
    4304,
    4397,
)
PERMS = list(permutations(range(4)))


def color(table, shifts):
    """Each row indexes a matching, each column one rank exponent."""
    a = [None] * 3
    b = [None] * 3
    c = [None] * 3
    for r in table:
        words = r["trace"]
        assert sorted(sum(words, [])) == [0, 1, 2, 3]
        if len(words) == 1:
            start, l, m, n = words[0]
            assert start == 0
            dest = a if l < n else b
        else:
            assert len(words) == 2 and len(words[0]) == 2 and words[0][0] == 0
            m = words[0][1]
            dest = c
        assert dest[m - 1] is None
        z = Counter()
        for power, coefficient in r["rank_coefficients"]:
            for d, scale in shifts.items():
                z[power + d] += coefficient * scale
        assert all(0 <= d <= 6 and d % 2 == len(words) - 1 for d, h in z.items() if h)
        dest[m - 1] = [z[i] for i in range(7)]
    assert a == b
    out = []
    for x, y in zip(a, c):
        out.append([i + j for i, j in zip(x or [0] * 7, y or [0] * 7)])
    return out


def check(rows):
    sums = set()
    differences = set()
    for a in rows:
        s = tuple(map(sum, zip(*a)))
        assert s[0] == 0 and s[1] == 6 * s[2]
        sums.add(s)
        for b in a[1:]:
            d = tuple(y - x for x, y in zip(a[0], b))
            assert d[0] + d[1] == 0
            differences.add(d)
    ranks = [fmpz_mat([list(t) for t in r]).rank() for r in (sums, differences)]
    return dict(records=len(rows), nonzero=sum(any(map(any, a)) for a in rows), ranks=ranks)


def align(w):
    # w maps old slots to labels. Transport each of the three matchings.
    target = [None] * 3
    for i in range(1, 4):
        j, k = w[0], w[i]
        target[(j + k if j * k == 0 else 6 - j - k) - 1] = i - 1
    assert sorted(target) == [0, 1, 2]
    return target


def witness(rows):
    # Run the same heat coefficient with arbitrary input momenta. Change
    # only the fixed-source declaration and the driver's loop over inputs.
    src = (BASE / "color-spans/values.cpp").read_text().split("int main()")[0]
    fixed = "    constexpr int source[4][2]={{1,0},{0,1},{1,1},{-2,-2}};"
    assert src.count(fixed) == 1
    src = src.replace(fixed, "").replace(
        "F density(const int *perm)", "F density(const int *perm,const int source[4][2])"
    )
    src += """
int main() {
    prepare();
    int permutations[24][4], id;
    for(auto &p:permutations) for(int &i:p) std::cin>>i;
    while(std::cin>>id) {
        for(auto &r:cycle) for(auto &x:r) { int n; std::cin>>n; x=n; }
        for(auto &r:flow) for(auto &x:r) { int n; std::cin>>n; x=n; }
        assert(std::cin);
        for(auto &x:t) x=1;
        solve();
        std::cout<<id;
        for(int k:{1,2}) {
            const int source[4][2]={{1,0},{0,1},{k,k*k+1},{-k-1,-k*k-2}};
            for(auto &p:permutations) std::cout<<' '<<density(p,source).v;
        }
        std::cout<<'\\n';
    }
}
"""
    out = StringIO()
    for w in PERMS:
        print(*w, file=out)
    for i in INDICES:
        _, cycle, flow = CHECK["setup"](i)
        print(i, file=out)
        for r in cycle + flow:
            print(*r, file=out)
    with TemporaryDirectory() as tmp:
        tool = Path(tmp) / "chart"
        subprocess.run(
            ["g++", "-std=c++17", "-O2", "-o", str(tool), "-xc++", "-"],
            text=True,
            input=src,
            check=True,
        )
        raw = subprocess.run(
            [str(tool)], input=out.getvalue(), check=True, text=True, capture_output=True
        ).stdout
    matrix = []
    for i, line in zip(INDICES, raw.splitlines(), strict=True):
        ident, *values = map(int, line.split())
        assert i == ident and len(values) == 48
        coefficients = []
        for w in PERMS:
            sign = (-1) ** sum(a > b for k, a in enumerate(w) for b in w[k + 1 :])
            coefficients.append([sign * z % P for k in align(w) for z in rows[i][k]])
        block = nmod_mat([values[:24], values[24:]], P) * nmod_mat(coefficients, P)
        matrix.append([int(t) for t in block.entries()])
    a, b = nmod_mat(matrix, P).rref()
    assert b == len(INDICES) == 23
    piv = [next(k for k in range(42) if a[i, k] != 0) for i in range(b)]
    minor = nmod_mat([[m[k] for k in piv] for m in matrix], P)
    assert minor.det() != 0
    return dict(
        prime=P,
        graphs=INDICES,
        unit_resistance=True,
        color_momentum_rank=b,
        zero_based_columns=piv,
        determinant=int(minor.det()),
        raw_sha256=sha256(raw.encode()).hexdigest(),
    )


def run():
    graphs = json.loads((BASE / "census/six_loop_colors.json").read_text())
    assert [g["graph"] for g in graphs] == list(range(4420))
    raw = [color(g["bare"], {0: 1}) for g in graphs]
    four = json.loads((BASE / "census/four_loop_quadratic_colors.json").read_text())
    square = [color(r["tensor"], {0: 10, 2: 3}) for g in four for r in g["one_order_two"]]
    pairs = [color(r["tensor"], {2: 5}) for g in four for r in g["two_order_one"]]
    assert (len(square), len(pairs)) == (500, 2250)
    facts = dict(
        six=check(raw),
        four_square=check(square),
        four_pair=check(pairs),
        four=check(square + pairs),
    )
    assert facts["six"]["ranks"] == facts["four"]["ranks"] == [5, 6]
    return dict(colors=facts, witness=witness(raw))


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
