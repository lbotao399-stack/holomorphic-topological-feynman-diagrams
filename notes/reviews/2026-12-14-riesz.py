"""Independent small controls for the Riesz sign certificate, without a grid run."""

from fractions import Fraction as F
from functools import cache
from itertools import combinations, permutations, product
from math import comb, prod, factorial, ceil
from pathlib import Path
import json
import subprocess
from hashlib import sha256
import struct
import sys
from flint import fmpz_mat, nmod_mat
from sympy import isprime, symbols, Rational as Q, expand

root = Path(__file__).resolve().parents[2] / "explore/five-d-cs-costello/order-six"
here = root / "cartan"
sys.path.insert(0, str(root / "planar/triangle"))
import tri


def data(name):
    return json.loads((here / (name + ".json")).read_text())


def coverage(tris):
    # Remove a candidate separator's three vertices and test connectivity.
    assert len(tris) == 2530
    bare, cut = set(), set()
    for i, T in enumerate(tris):
        E = set(tri.diags(T)) | {(0, 1), (1, 2), (0, 2)}
        assert len(E) == 21
        separating = []
        for C in combinations(range(9), 3):
            if not all(e in E for e in combinations(C, 2)) or C == (0, 1, 2):
                continue
            x = set(range(3)) - set(C)
            while True:
                extra = {b for a, b in E if a in x} | {a for a, b in E if b in x}
                y = x | (extra - set(C))
                if x == y:
                    break
                x = y
            if len(x) < 6:
                separating.append((C, 6 - len(x)))
        if not separating:
            bare.add(i)
        elif len(separating) == 1:
            C, h = separating[0]
            if 1 in C and 0 not in C and h % 2:
                cut.add(i)
    signs = data("signs")["classes"]

    def group(name):
        return {i for s in signs.values() for i in s.get(name, [])}

    p, n, c = map(group, ["positive", "negative", "changing"])
    assert (len(bare), len(cut)) == (52, 45)
    assert len(p) + len(n) + len(c) == 97 and p | n | c == bare | cut
    assert list(map(lambda x: len(x & bare), [p, n, c])) == [14, 15, 23]
    assert c <= bare
    s = data("signed64")
    neg = {1153: s["negative_0"] - s["positive_0"] - s["positive_1"]}
    for name in ("signed1196", "signed1095"):
        for j, x in data(name).items():
            neg[int(j)] = sum(
                y["negative_magnitude_lower"] - y["positive_upper"] for y in x["bounds"]
            )
    assert set(neg) <= c and all(v > 0 for v in neg.values())
    assert {str(k): v for k, v in neg.items()} == data("riesz")["other_negative13"]
    assert set(map(int, data("atlas")["disks"])) == bare - (n | set(neg))
    return dict(bare=len(bare), cuts=len(cut), margins=sum(neg.values()))


def weight_solutions(E):
    # Consume a vertex at a time in a small-degree ordering. Interior
    # residuals admit exactly one diagonal exponent iff they are even.
    left = set(range(9))
    order = []
    neighbors = [{j for j in left if tuple(sorted((i, j))) in E} for i in left]
    while left:
        v = min(left, key=lambda i: (i >= 3, len(neighbors[i] & left), i))
        left.remove(v)
        order.append(v)
    w = tuple(((5, 7, 6)[i] if i < 3 else 12) - len(neighbors[i]) for i in order)
    lo = tuple(
        tuple(j - i - 1 for j in range(i + 1, 9) if order[j] in neighbors[order[i]])
        for i in range(9)
    )

    @cache
    def ways(state):
        if not state:
            return 1
        i = 9 - len(state)
        t = list(state[1:])

        def fan(j, r):
            if j == len(lo[i]):
                return ways(tuple(t)) if (r == 0 if i < 3 else r % 2 == 0) else 0
            k = lo[i][j]
            cap = t[k]
            value = 0
            for a in range(min(cap, r) + 1):
                t[k] = cap - a
                value += fan(j + 1, r - a)
            t[k] = cap
            return value

        return fan(0, state[0])

    result = ways(w)
    ways.cache_clear()
    return result


def atlas(tris):
    a = data("atlas")
    primes = a["primes"]
    height = (
        comb(17, 6) * 15 * 484**3 * 28**11 * 6 * 2**5 * F(3, 2) ** 16 * 64**18 * 8**9
    )
    assert height == a["height"] and prod(primes) > height + 2**15
    assert len(set(primes)) == 9 and all(
        isprime(p) and (p - 1) % 16384 == 0 for p in primes
    )
    r = data("riesz")
    unit = {
        i: m["value"] for group in data("factorial").values() for i, m in group.items()
    }
    assert a["disks"].keys() == r["disks"].keys()
    for key, entry in a["disks"].items():
        E = tri.diags(tris[int(key)])
        assert weight_solutions(E) == entry["candidates"]
        H = {(i - 3, j - 3) for i, j in E if i >= 3}
        S = {j - 3 for i, j in E if i < 3}
        assert max(sum(v in e for e in E if e[0] < 3) for v in range(3, 9)) <= 2
        assert min(sum(v in e for e in E) for v in range(3, 9)) >= 4
        centers = set(range(6)) - S
        assert any(
            all(tuple(sorted(p)) in H for p in zip(centers, t))
            for t in permutations(S, len(centers))
        )
        rec = r["disks"][key]
        assert rec["group"] == sum(
            all(tuple(sorted((v[i], v[j]))) in H for i, j in H)
            for v in permutations(range(6))
        )
        assert (
            rec["positive_weight"] - rec["negative_weight"]
            == entry["unit_value"]
            == unit[key]
        )
        assert (
            rec["positive_weight"] + rec["negative_weight"]
            <= rec["expanded_variation"]
            < 2**61
        )
        assert rec["sha256"] == entry["sha256"]
        assert rec["upper14"] == ceil(
            F(10**14 * rec["upper96"], 2**96 * 512) * F(100000, 314159) ** 3
        )
        assert entry["verified_samples"] == entry["order"] * 16 * 9 * (
            (entry["frequency_sizes"][1] + 15) // 16
        )
    return {
        k: sum(row[k] for row in a["disks"].values())
        for k in [
            "candidates",
            "unit_value",
            "factorial_terms",
            "verified_samples",
            "lift_terms",
        ]
    }


def assemble():
    # Rebuild A_6 and the coefficients of exp(bz) A(z) directly.
    # X denotes pi^2 and Y the unweighted sum of 2,530 disks.
    X, Y = symbols("X Y")
    T4 = Q(760321, 13608000) - Q(130727, 23224320) * X
    T42 = Q(494769851900713, 6178761388800000) - Q(2325967248413, 286941118464000) * X
    A2 = -Q(1, 40)
    A4 = (T4 - A2 * Q(95, 4536)) / 4
    A6 = (Y + A2 * T42 - A4 * Q(6287, 900900) - A2**2 * Q(1681, 1247400)) / 6

    def top(k):
        return expand(
            sum(
                a * (-Q(1, 4)) ** (k // 2 - i) / factorial(k - 2 * i)
                for i, a in enumerate((1, A2, A4, A6))
            )
        )

    k6, k7 = top(6), top(7)
    assert expand(k7 - k6) == Q(50851, 40824000) - Q(130727, 1114767360) * X
    assert k6.coeff(Y) == k7.coeff(Y) == Q(1, 6) and min(k6.coeff(X), k7.coeff(X)) > 0

    def machin(t):
        def arc(a):
            return sum(F((-1) ** i, (2 * i + 1) * a ** (2 * i + 1)) for i in range(t))

        return 16 * arc(5) - 4 * arc(239)

    assert F(314159, 100000) < machin(6) < machin(7) < F(355, 113)
    d = data("riesz")
    subtotal = sum(row["upper14"] for row in d["disks"].values())
    assert subtotal == d["subtotal14"]
    for key in ("positive", "negative"):
        assert sum(row[key] for row in d["disks"].values()) == d[key]
    a = data("height_upper")
    neg = 244940050512641742485146905928 - 10**24 * sum(
        row["upper11"] for row in a["classes"]
    )
    assert neg == a["all_one_plus_five_negative_floor35"]
    cut = F(neg, 10**15) * F(7, 22) ** 2 + 116825872196 + 303044260 * 10**4
    assert -int(cut) == d["cut20"]
    y = subtotal * 10**6 - int(cut) - sum(d["other_negative13"].values()) * 10**7
    assert y == d["total20"]
    out = [
        ceil((10**12 * k).subs({X: Q(355, 113) ** 2, Y: Q(y, 10**20)}))
        for k in (k6, k7)
    ]
    assert out == [d["coefficient12"], d["seventh12"]] and max(out) < 0
    return dict(total20=y, upper12=list(map(int, out)))


# Independent curvature expansion, omitting the *first* length.
P = 1000000007


def determinant_test(T, directory=None):
    sys.path.insert(0, str(here))
    import factorial as moments

    E = tri.diags(T)
    I = [j - 3 for i, j in E if i < 3]
    H = [(i - 3, j - 3) for i, j in E if i >= 3]
    R = [[int(i == k) - int(j == k) for k in range(3, 9)] for i, j in E]
    # Same auxiliary orientation as the disk enumeration.
    sigma = tri.orientation(T)

    def M(rows):
        return nmod_mat(rows, P)

    Rmat = M(R)
    BT = M([[int(i == b) for b in (1, 2)] for i, j in E])
    minors = []
    for S in combinations(range(1, 18), 6):
        d = int(M([R[i] for i in S]).det())
        if d:
            sign = (-1) ** ((sum(S) - sum(range(12, 18))) % 2)
            minors.append((S, sign * d, [i for i in range(1, 18) if i not in S]))

    def pairings(W):
        if not W:
            yield ()
            return
        for j in range(1, len(W)):
            for u in pairings(W[1:j] + W[j + 1 :]):
                yield ((W[0], W[j]),) + u

    def calc(t):
        A = M([[(x * y) % P for x in row] for row, y in zip(R, t)])
        G = Rmat.transpose() * A
        J = BT - Rmat * G.inv() * A.transpose() * BT
        V = [
            [int(x) for x in row]
            for row in (Rmat * G.inv() * Rmat.transpose()).tolist()
        ]
        motion = [
            sum(t[i] * R[i][k] for i in range(18) if E[i][0] == 1) % P for k in range(6)
        ] + [0] * 6
        forces = [
            [int(J[i, b]) * s % P for b in range(2) for s in R[i]] for i in range(18)
        ]
        res = 0
        for S, sgn, U in minors:
            d = int(M([motion] + [forces[i] for i in U]).det())
            if d:
                haf = sum(prod(V[i][j] for i, j in u) for u in pairings(S))
                res += sgn * d * haf
        return -sigma * res * pow(int(G.det()), 5, P) * pow(t[0], -1, P) % P

    # Vary every independent length away from the unit control.
    hh = [i + 2 for i in range(len(H))]
    rr = [2 * i + 1 for i in range(6)]
    dd = [r + sum(h for h, e in zip(hh, H) if i in e) for i, r in enumerate(rr)]
    D = M(
        [
            [
                dd[i] if i == j else -dict(zip(H, hh)).get(tuple(sorted((i, j))), 0)
                for j in range(6)
            ]
            for i in range(6)
        ]
    )
    weights = [12 - sum(i in e for e in E) for i in range(3, 9)]
    rules = [
        moments.cub(sum(i in e for e in E), s - sum(i in e for e in E))
        for i, s in enumerate((5, 7, 6))
    ]
    res = count = 0
    for item in product(*rules):
        B = sum((u for u, w in item), ())
        w = prod(v for u, v in item)
        rhs = M([[sum(z for z, j in zip(B, I) if j == i)] for i in range(6)])
        v = [int(y) for y in (D.inv() * rhs).entries()]
        t = [v[i] * z % P for i, z in zip(I, B)] + [
            v[i] * v[j] * z % P for (i, j), z in zip(H, hh)
        ]
        den = prod(pow(z, c, P) for z, c in zip(v, weights))
        res = (res + calc(t) * w.numerator * pow(w.denominator * den, -1, P)) % P
        count += 1
    assert res == 299574069
    if directory is not None:
        blob = subprocess.check_output(["zstd", "-dc", str(directory / "2033.bin.zst")])
        assert sha256(blob).hexdigest() == data("atlas")["disks"]["2033"]["sha256"]
        words = struct.iter_unpack("<" + "i" * (len(H) + 7), blob)
        scalar = sum(
            row[-1] * prod(x**r for x, r in zip(hh + dd, row[:-1])) for row in words
        )
        assert scalar % P == res, (scalar % P, res)
    return {
        "section": 0,
        "minors": len(minors),
        "cubature_points": count,
        "modulus": P,
        "evaluation": res,
    }


def prices():
    sys.path.insert(0, str(here))
    # Re-evaluate the Gamma entries by log of Gamma at higher precision.
    # Price a network through an independent sequence of exact split checks.
    import array
    from tempfile import TemporaryDirectory
    from flint import arb as ball, ctx
    import riesz

    N = 65536
    script = r"""
#include "riesz.cpp"
using namespace riesz;
int main(int argc,char** argv){
  init(argv[1]);
  Matrix A{};
  int i,j,w;
  while(scanf("%d%d%d",&i,&j,&w)==3)
    A[i][j]=A[j][i]=w*scale;
  int sum=-low[q];
  for(i=0;i<7;i++)for(j=0;j<i;j++)sum+=high[A[i][j]];
  for(int n=7;n>3;n--){
    bool ok=false;
    for(int pass=0;pass<3&&!ok;pass++)for(i=0;i<n;i++){
      int s=accumulate(A[i].begin(),A[i].begin()+n,0);
      if(s<=q||s>=2*q)continue;
      Split x;
      x.prepare(A,n,i,s,nullptr);
      if(pass&&!x.repair(pass==1?64:1))continue;
      Matrix B;
      int val=x.value(B);
      if(val==fail||estimate(B,n-1,true)==fail)continue;
      printf("%d",i);
      for(int k=0;k<x.d;k++)printf(" %d",x.edges[k].w);
      puts("");
      sum+=val;
      A=B;
      ok=true;
      break;
    }
    assert(ok);
  }
  int last=estimate(A,3,false);
  assert(last!=fail);
  printf("%d\n",sum+last);
}"""
    E = [(0, 1), (0, 2), (0, 3), (0, 4), (0, 5), (1, 3), (2, 4), (3, 5), (4, 5)] + [
        (i, 6) for i in range(6)
    ]
    A = dict(zip(E, [4, 3, 1, 1, 1, 3, 2, 7, 3, 3, 3, 3, 3, 5, 3]))
    assert sum(A.values()) == 45
    payload = "".join(f"{i} {j} {v}\n" for (i, j), v in A.items())
    with TemporaryDirectory() as tmp:
        tbl = Path(tmp) / "gamma"
        exe = Path(tmp) / "evaluate"
        riesz.tables(tbl)
        subprocess.run(
            [
                "g++",
                "-O2",
                "-I",
                str(here),
                "-std=c++17",
                "-x",
                "c++",
                "-",
                "-o",
                str(exe),
            ],
            input=script,
            text=True,
            check=True,
        )
        rows = subprocess.check_output(
            [str(exe), str(tbl)], text=True, input=payload
        ).splitlines()
        with tbl.open("rb") as f:
            lo, hi, ent = [array.array("i", f.read(4 * 7681)) for _ in range(3)]
            exp = array.array("Q", f.read(8 * N))
    ctx.prec = 208
    log2 = ball(2).log()

    def rational(u):
        return ball(u.numerator) / u.denominator

    for i in range(1, 7681):
        x = ball(i) / 1024
        y = N * x.gamma().log() / log2
        z = N * x * x.log() / log2
        assert lo[i] <= y <= hi[i] and ent[i] - 2 <= z <= ent[i]
    for j, m in enumerate(exp):
        assert m >= (1 << 48) * (log2 * j / N).exp()

    def gamma(v):
        return rational(v).gamma()

    q = F(15, 2)
    value = prod(gamma(a) for a in A.values()) / gamma(q)
    count = 0
    for n, row in zip(range(7, 3, -1), rows):
        i, *nums = map(int, row.split())

        def perm(u):
            return i if u == n - 1 else n - 1 if u == i else u

        A = {tuple(sorted(map(perm, e))): w for e, w in A.items()}
        h = {i: a for (i, j), a in sorted(A.items()) if j == n - 1}
        A = {e: w for e, w in A.items() if n - 1 not in e}
        T = sum(h.values()) - q
        assert 0 < T < q and sum(nums) == 1024 * T and len(nums) == comb(len(h), 2)
        count += len(nums)
        value *= gamma(T) / gamma(q - T) / prod(gamma(u) for u in h.values())
        for (a, b), v in zip(combinations(h, 2), nums):
            share = F(v, 1024)
            assert share >= 0
            A[a, b] = A.get((a, b), 0) + share
            h[a] -= share
            h[b] -= share
            if v:
                value *= rational(share / T) ** rational(share)
        assert (
            min(h.values()) > 0
            and max(A.values()) < q
            and sum(A.values()) == (n - 2) * q
        )
        value *= prod(gamma(u) for u in h.values())
    assert len(A) == 3 and min(A.values()) > 0
    value *= prod(gamma(q - u) / gamma(u) for u in A.values())
    y = int(rows[-1])
    assert value <= (log2 * y / N).exp() < value * 101 / 100
    return dict(positive_shapes=7680, mantissas=N, split_pairs=count, checked_log=y)


if __name__ == "__main__":
    tris = tri.tri(6)
    out = dict(
        assembly=assemble(),
        coverage=coverage(tris),
        atlas=atlas(tris),
        direct=determinant_test(
            tris[2033], Path(sys.argv[1]) if len(sys.argv) > 1 else None
        ),
        tables=prices(),
    )
    print(json.dumps(out, indent=2, sort_keys=True))
