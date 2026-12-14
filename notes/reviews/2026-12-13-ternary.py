"""Recheck the fixed triangle solely from the advertised prices and lower A4."""
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import permutations, combinations
from math import factorial as fac, comb
from pathlib import Path
from subprocess import run, check_output
from tempfile import TemporaryDirectory
import json

HERE = Path(__file__).resolve()
SRC = HERE.parents[2] / 'explore/five-d-cs-costello/order-six/planar/triangle'


def turn(word, order):
    letters = iter(word)

    def visit():
        if next(letters) == "0":
            return "0"
        kids = [visit() for _ in order]
        return "1" + "".join(kids[i] for i in order)

    return visit()


def probability(word):
    letters = iter(word)

    def visit():
        if next(letters) == '0':
            return 0, F(1)
        count, mass = 1, F(1)
        for _ in range(3):
            n, p = visit()
            count += n
            mass *= p
        return count, 2 * mass / (count * (count + 1))

    n, p = visit()
    assert n == 6
    return p


def price_table():
    prices = list(map(int, (SRC / "ternary.txt").read_text().split()))
    shapes = {"0"}
    for _ in range(6):
        shapes = {s[:i] + "1000" + s[i + 1:] for s in shapes for i in range(len(s)) if s[i] == "0"}
    rep = {s: min(turn(s, p) for p in permutations(range(3))) for s in shapes}
    costs = dict(zip(sorted(set(rep.values())), prices[731:], strict=True))
    assert len(shapes) == 1428 and len(costs) == 244
    assert sum(map(probability, shapes)) == 1
    avg = sum(probability(s) * costs[t] for s, t in rep.items()) * 720
    args = " ".join(map(str, prices[:731])) + "\n"
    args += "".join(f"{int(s, 2)} {costs[t]}\n" for s, t in rep.items())
    return args, [F(sum(prices[:720]), 720), sum(a * b for a, b in zip(prices[720:731], area(6), strict=True)), avg]


def area(h):
    # Three free-point area moments from conditioning on sorted abscissae.
    moments = [F(1, 12), F(1, 72), F(31, 9000)]
    laws = [moments, [F(8, (k+1)*(k+2)**3) for k in range(1, 5)],
            [F(2, (k+1)*(k+2)) for k in range(1, 6)]]
    return [comb(3, a) * comb(h, 3-a) * comb(h-3+a, k) * row[k-1]
            for a, row in enumerate(laws) for k in range(1, h-2+a) if (a, k) != (2, 1)]


def replay(args):
    with TemporaryDirectory() as tmp:
        prog = Path(tmp) / "edges"
        run(["g++", "-O3", "-std=c++17", "-fsanitize=signed-integer-overflow",
             "-fno-sanitize-recover=all", str(HERE.with_suffix(".cpp")), "-o", str(prog)], check=True)
        out = check_output([str(prog)], input=args, text=True)
    rows = [tuple(map(int, line.split())) for line in out.splitlines()]
    result = {}
    for h in [4, 6]:
        data = sorted((k, d, p, a, t) for g, k, d, p, a, t in rows if h == g)
        scores = [(d - 7 - a if h == 4 else 10000*d - p - 6*a - 6*t, k)
                  for k, d, p, a, t in data]
        gap, key = max(scores)
        tight = sum(g == gap for g, k in scores)
        assert (len(data), gap, tight) == ((268, 0, 41) if h == 4 else (55239, 478, 1))
        result[str(h)] = dict(count=len(data), total_marks=sum(r[1] for r in data), gap=gap,
                              tight=tight, witness=next(r for r in data if r[0] == key),
                              sha256=sha256(json.dumps(data).encode()).hexdigest())
    return result


def pm(a, b, j):
    """Coefficient of z^j in (1+z)^a (1-z)^b."""
    return sum((-1)**(j-i)*comb(a, i)*comb(b, j-i) for i in range(max(0, j-b), min(a, j)+1))


@cache
def fourier(a, b):
    n = a+b
    cc = [sum(pm(2*a, 2*b, n+j)*pm(n-abs(j), n+abs(j), k)
              for j in range(-n, n+1)) for k in range(2*n+1)]
    assert cc[0] == 0
    return [F((-1)**b*t, 4**n) for t in cc[1:]]


def moment(p):
    a, b, c, d, e = p
    value = F(0)
    for i in range(a+1):
        for j in range(b+1):
            line = F(fac(d+i)*fac(e+j), fac(d+e+i+j+1))
            w = a+b-i-j
            face = F(fac(a-i)*fac(b-j)*fac(1+c+d+e), fac(3+w+c+d+e))
            s = sum(f * (-1)**k * comb(w, k) / (1+l+2*(i+j+k))
                    for l, f in enumerate(fourier(c+1, d+e+2)) for k in range(w+1))
            value -= 6*line*face*s*comb(a, i)*comb(b, j)
    return value


def marked(n, size):
    return sum(moment(tuple(n*int(i in subset) for i in range(5)))
               for subset in combinations(range(5), size))


def driver():
    args, prices = price_table()
    rows = replay(args)
    A, B = map(F, json.loads((SRC/"low.json").read_text())["A4"])
    assert B < 0
    # pi/4 = arctan(1/2)+arctan(1/3)
    def half(k):
        return sum(F(4*(-1)**j, (2*j+1)*p**(2*j+1)) for p in (2, 3) for j in range(k))
    low, high = A+B*half(27)**2, A+B*half(26)**2
    four = (7+sum(x*y for x, y in zip([3, 6, 3, -4, 4], area(4), strict=True)))/384
    six = (sum(prices)+F(rows["6"]["gap"], 6))/(10000*64*720)
    assert four == F(461, 7680) and six == F(7022017087, 5806080000000)
    one, x, y, z = marked(0, 0), marked(2, 1), marked(4, 1), marked(2, 2)
    assert one == marked(1, 1) == -F(1, 20)
    low4 = ((4*low+x/40)*5-4*four)/9
    hi4 = ((4*high+x/40)*5+4*four)/9
    off = z/9600-F(1, 11520)
    lo = -six-hi4/240+high*(y/6-F(1, 8))+off
    hi = six-low4/240+low*(y/6-F(1, 8))+off
    assert -F(1, 696) < lo < hi < F(1, 829)
    checks = dict(rows=rows, prices=list(map(str, prices)), area=list(map(str, area(6))),
                  D2=list(map(str, (one, x, y, z))), D4_bound=str(four), D6_over_six_bound=str(six),
                  floors=[q*10**12//1 for q in (lo, hi)])
    saved = json.loads((SRC/"ternary.json").read_text())
    assert saved["prices"] == checks["prices"]
    assert [saved[name+"_floor_1e12"] for name in ("lower", "upper")] == checks["floors"]
    return checks


if __name__ == "__main__":
    print(json.dumps(driver(), indent=2))
