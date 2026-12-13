"""Exact central sample at unit resistances in every pending rank channel."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from math import prod, comb, isqrt
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import subprocess
import sys

from flint import fmpz, fmpz_mat

HERE = Path(__file__).resolve().parent
ORDER = HERE.parent
sys.path.insert(0, str(ORDER / "color-spans"))
from verify import setup, original
from assembly import representatives

RANKS = (0, 2, 4, 6)
PRIMES = (
    1000000007,
    1000000009,
    1000000021,
    1000000033,
    1000000087,
    1000000093,
    1000000097,
    1000000103,
    1000000123,
    1000000181,
    1000000207,
)
MOD = prod(PRIMES)
CRT = [MOD // p * pow(MOD // p, -1, p) for p in PRIMES]
REAL = 15 * comb(12, 6) * 2**12 // 8


def read(stream):
    data = stream.read_bytes()
    meta = json.loads((ORDER / "links" / "repeated.json").read_text())
    assert sha256(data).hexdigest() == meta["remaining_sha256"]
    rows = defaultdict(dict)
    for line in data.splitlines():
        i, p, seq = json.loads(line)
        assert tuple(p) not in rows[i]
        rows[i][tuple(p)] = {k: Q(w) for k, w in seq}
    mixed = {(i, p): w for (i, p), w in representatives()[0].items() if i >= 55}
    assert len(mixed) == 8 and not rows.keys() & {i for i, p in mixed}
    for (i, p), w in mixed.items():
        rows[i][p] = w
    assert len(rows) == 4024 and sum(map(len, rows.values())) == 37126
    return rows, meta


def build(tmp):
    # Reuse the signed six-cycle evaluator, changing only its fixed modulus and driver.
    src = (ORDER / "color-spans" / "values.cpp").read_text()
    old = "constexpr int prime = 1000000007;"
    assert src.count(old) == 1 and src.count("int main()") == 1
    body = src.split("int main()")[0].replace(old, "int prime;")
    body += """
int main(){
    prepare();
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    int i,n,len,p[32];
    std::cin>>n;
    for(int j=0;j<n;++j) std::cin>>p[j];
    while(std::cin>>i>>len){
        int perms[24][4],basis[9][19];
        for(int j=0;j<len;++j) for(int &x:perms[j])std::cin>>x;
        for(auto &row:basis)for(int &x:row)std::cin>>x;
        std::cout<<i;
        for(int j=0;j<n;++j){
            prime=p[j];
            for(int e=0;e<19;++e){
                t[e]=1;
                for(int h=0;h<6;++h)cycle[h][e]=basis[h][e];
                for(int h=0;h<3;++h)flow[h][e]=basis[h+6][e];
            }
            solve();
            for(int k=0;k<len;++k)std::cout<<' '<<density(perms[k]).v;
        }
        std::cout<<'\\n';
    }
}
"""
    target = tmp / "central"
    subprocess.run(
        ["c++", "-std=c++17", "-O3", "-x", "c++", "-o", str(target), "-"],
        input=body,
        text=True,
        check=True,
    )
    return target


def squarefree(u):
    x = 1
    for j in range(2, isqrt(u) + 1):
        while u % (j * j) == 0:
            u //= j * j
            x *= j
    return x, u


def evaluate(rows):
    assert len(set(PRIMES)) == len(PRIMES) and all(fmpz(p).is_prime() for p in PRIMES)
    tree_bound = comb(19, 6)
    assert tree_bound < min(PRIMES) and 16 * REAL * tree_bound**18 < MOD
    determinants = {}
    with TemporaryDirectory() as root:
        tmp = Path(root)
        exe = build(tmp)
        with (tmp / "input").open("w") as f:
            print(len(PRIMES), *PRIMES, file=f)
            for i in sorted(rows):
                _, cycles, flow = setup(i)
                C = fmpz_mat(cycles)
                U = int((C * C.transpose()).det())
                assert 1 <= U <= tree_bound
                determinants[i] = U
                print(i, len(rows[i]), file=f)
                for p in rows[i]:
                    print(*p, file=f)
                for c in cycles + flow:
                    print(*c, file=f)
        with (tmp / "input").open() as src, (tmp / "output").open("w") as out:
            subprocess.run([str(exe)], stdin=src, stdout=out, check=True)
        with (tmp / "output").open() as f:
            for expected, line in zip(sorted(rows), f, strict=True):
                i, *terms = map(int, line.split())
                U = determinants[i]
                assert i == expected and len(terms) == len(rows[i]) * len(PRIMES)
                den = 8 * U**17
                for j, p in enumerate(rows[i]):
                    r = (
                        sum(x * y for x, y in zip(terms[j :: len(rows[i])], CRT, strict=True))
                        * den
                        % MOD
                    )
                    if 2 * r > MOD:
                        r -= MOD
                    assert abs(r) <= 8 * REAL * U**18
                    yield i, p, Q(r, den), U


def compute(stream):
    rows, meta = read(stream)
    weights = Counter()
    radicals = defaultdict(Counter)
    counts = Counter()
    digest = sha256()
    checks = {}
    for i, p, value, U in evaluate(rows):
        key = f"{i}-{''.join(map(str,p))}"
        digest.update(f"{key} {U} {value}\n".encode())
        counts["placements"] += 1
        if value:
            counts["nonzero"] += 1
        if i in (59, 62, 78, 1307, 2287, 4000, 4418) and (
            i not in checks or (not checks[i]["value"] and value)
        ):
            edges = setup(i)[0]
            old, metric = original.density(edges, [Q(1)] * 19, [original.P[j] for j in p])
            assert value == old and U == metric
            checks[i] = dict(order=p, value=str(value) if value else None, U=U)
        x, d = squarefree(U)
        for rank, w in rows[i][p].items():
            weights[rank] += abs(w)
            radicals[d][rank] += w * value / x
            counts["coefficients"] += 1
    table = [
        [d, *[str(row[r]) for r in RANKS]] for d, row in sorted(radicals.items()) if any(row.values())
    ]
    return dict(
        graphs=len(rows),
        counts=dict(counts),
        source_sha256=meta["remaining_sha256"],
        raw_sha256=digest.hexdigest(),
        mass=[str(weights[r]) for r in RANKS],
        checks=checks,
        radicals=table,
    )


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("stream", type=Path)
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    out = compute(args.stream)
    dest = HERE / "sample.json"
    text = json.dumps(out, indent=1, sort_keys=True) + "\n"
    if args.write:
        dest.write_text(text)
    else:
        assert dest.read_text() == text
    print(out["counts"], out["mass"], len(out["radicals"]))
