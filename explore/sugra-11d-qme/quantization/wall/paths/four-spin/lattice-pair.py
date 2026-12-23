"""Third bracket and rank-four stabilizer calculations for lattice-pair.md."""

from collections import defaultdict
from itertools import combinations_with_replacement
from pathlib import Path
import runpy
import subprocess
from tempfile import TemporaryDirectory

WALL = Path(__file__).resolve().parents[2]
# Reuse the three-to-four differential of pairrank.cpp. The incoming
# multiplicity follows from the quadratic presentation.
DRIVER = r"""
int main() {
  init();
  fact[0] = 1;
  for (int i = 1; i < 12; i++)
    fact[i] = fact[i - 1] * i % P;
  while (cin >> shape[0] >> shape[1] >> shape[2] >> e1 >> e2 >> rankgoal) {
    shape[3] = 0;
    assert(shape[0] <= width && shape[0] >= shape[1] &&
           shape[1] >= shape[2] && shape[2] >= 0);
    assert(e1 >= e2 && e2 >= 0 && e1 + e2 <= 3 && rankgoal > 0);
    for (int i = 0; i < shape[0]; i++) {
      heights[i] = 0;
      for (auto s : shape)
        heights[i] += s > i;
    }
    cout << solve(3, 5, rankgoal) << endl;
  }
  return 0;
}
"""


def run(src, data, tmp):
    cpp = tmp / "rank.cpp"
    cpp.write_text(src)
    exe = tmp / "rank"
    subprocess.run(["c++", "-std=c++17", "-O3", str(cpp), "-o", str(exe)], check=True)
    return subprocess.check_output([str(exe)], input=data, text=True).splitlines()


def bracket(tmp):
    m = runpy.run_path(str(WALL / "pairrank.py"))
    shifts = {h: m["shifts"](h) for h in (1, 2, 3)}
    inputs = []
    cases = []
    zeros = 0
    for a, b, c in combinations_with_replacement(range(10), 3):
        for e1, e2 in ((0, 0), (1, 0), (1, 1), (2, 0), (2, 1), (3, 0)):
            lam = c, b, a, -e2, -e1
            if sum(lam) < 4:
                continue
            x, y, z = (m["size"](lam, shifts[h], h) for h in (1, 2, 3))
            r = z - y + x
            assert y >= x and r >= 0
            if not r:
                zeros += 1
                continue
            cases.append((e1 + e2, z, y - x, r))
            inputs.append(" ".join(map(str, (c, b, a, e1, e2, r))) + "\n")
    src = (WALL / "pairrank.cpp").read_text()
    assert src.count("int main() {") == 1
    src = src.split("int main() {")[0] + DRIVER
    print("third bracket. weights with zero required rank", zeros)
    for prime in (127, 113):
        # Only sparse elimination is used at three inputs.
        assert src.count("constexpr int P = 127,") == 1
        code = src.replace("constexpr int P = 127,", f"constexpr int P = {prime},")
        out = run(code, "".join(inputs), tmp)
        assert len(out) == len(cases)
        sums = defaultdict(lambda: [0] * 4)
        for (e, z, i, r), y in zip(cases, out):
            assert int(y) == r and i + r == z
            sums[e] = [x + y for x, y in zip(sums[e], (1, z, i, r))]
        print("prime", prime, "negative size, sectors, middle, incoming, outgoing")
        for e in sorted(sums):
            print(e, *sums[e])


def stabilizer(tmp):
    path = WALL / "paths" / "coupled-nine"
    # The earlier character series stopped at total polynomial degree 29.
    # The largest stabilizer degree here is 35. Only increase that cutoff.
    source = (path / "open.py").read_text()
    assert source.count("30 // n") == source.count("s + t < 30") == 1
    source = source.replace("30 // n", "36 // n").replace("s + t < 30", "s + t < 36")
    m = {"__name__": "stabilizer_characters"}
    exec(compile(source, str(path / "open.py"), "exec"), m)
    inputs = []
    cases = []
    for n in (1, 2):
        todo = set()
        for v in range(n + 1):
            h = n - v
            for s in range(4 + 2 * h + v, 32 + 2 * h + v):
                for a in range(s + 1):
                    for j in range(min(a, s - a) + 1):
                        todo.add((h, v, s, a, j))
        for t in sorted(todo):
            d = m["dimension"](*t)
            if not d:
                continue
            h, v, s, a, j = t
            x = m["picks"](h - 1, v, s - 2, a, j)
            y = m["picks"](*t)
            assert len(y) >= d > 0
            cases.append((*t, d))
            inputs += [" ".join(map(str, (*t, d, len(x), len(y)))), *x, *y]
    print("rank-four stabilizer")
    for prime in (1009, 1013):
        code = f"#define PRIME {prime}\n" + (path / "open.cpp").read_text()
        out = run(code, "\n".join(inputs) + "\n", tmp)
        assert len(cases) == len(out)
        sums = defaultdict(lambda: [0] * 4)
        for t, row in zip(cases, out):
            *label, i, r, left = map(int, row.split())
            assert tuple(label) == t and i + r == t[-1] and left == 0
            n = t[0] + t[1]
            sums[n] = [x + y for x, y in zip(sums[n], (1, t[-1], i, r))]
        print("prime", prime, "degree, sectors, middle, incoming, outgoing")
        for n in sorted(sums):
            print(n, *sums[n])


if __name__ == "__main__":
    assert __debug__
    with TemporaryDirectory() as work:
        bracket(Path(work))
        stabilizer(Path(work))
