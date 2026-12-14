"""Direct triangle controls and independent special-function checks of both bounds."""

from collections import defaultdict
from hashlib import sha256
from itertools import combinations
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import struct
import subprocess
import sys

import networkx as nx
import sympy as sy
from flint import arb, ctx, fmpq

here = Path(__file__).resolve().parent
src = here.parents[1] / "explore/five-d-cs-costello/order-six/cartan"
sys.path.insert(0, str(src))
import fold, gaussian, holder

ctx.prec = 256


def physical(path):
    raw = path.read_bytes()
    assert (
        sha256(raw).hexdigest()
        == json.loads((src / "fold.json").read_text())["outputs_sha256"]
    )
    five = [d for line in raw.splitlines() if isinstance((d := json.loads(line)), dict)]
    reps, groups = fold.marked_groups(five)
    rep = reps[3]
    chosen = {0, 1, 5, 8}
    G = nx.Graph(rep)
    maps = list(nx.algorithms.isomorphism.GraphMatcher(G, G).isomorphisms_iter())
    assert len(maps) == 4
    assert all(
        {rep.index(tuple(sorted((z[rep[i][0]], z[rep[i][1]])))) for i in chosen}
        == chosen
        for z in maps
    )
    x = sy.symbols("x")
    v = sy.Poly.from_list(
        json.loads((src / "triangle_sign.json").read_text())["signed_slice"][::-1],
        gens=x,
    )
    assert v.count_roots(0, sy.oo) == 1 and v.gcd(v.diff()).degree() == 0
    assert v(sy.Rational(96, 173)) > 0 > v(sy.Rational(5, 9))
    samples = []
    for n in range(1, 53):
        T = [fmpq(n * n if i in chosen else 1) for i in range(12)]
        total = 0
        for r, h, *_ in groups[3]:
            if r["terms"][0]["j"] not in (204, 286, 292, 232, 295):
                continue
            vals, U = fold.point(r, rep, h, T)
            total += vals[2] * U**7 * 1596672000
        assert total == int(v(n))
        samples.append(int(v(n)))
    return dict(
        tests=len(samples),
        digest=sha256(json.dumps(samples).encode()).hexdigest(),
        signs=[int(sy.sign(v(sy.Rational(p, q)))) for p, q in [(96, 173), (5, 9)]],
    )


def executables(temp):
    # Expose the proposed discrete law, order and Gaussian trial.
    upper = (src / "holder.cpp").read_text().split("int main(")[0] + r"""
int main(){
 Solver s;
 s.init();
 int code;
 while(cin>>code){
   W u=s.bound(code);
   double best=1e10;
   int pos=-1;
   for(int j=0;j<(int)s.plans.size();j++){
     double v=s.trial(s.plans[j]);
     if(v<best) best=v,pos=j;
   }
   cout<<U(u>>64)<<" "<<U(u);
   auto &p=s.plans[pos];
   assert(u==s.certify(p));
   for(auto v:p.order) cout<<" "<<v;
   for(auto t:s.T) cout<<" "<<t.mask<<" "<<t.value;
   cout<<"\n";
 }
}
"""
    lower = (
        (src / "gaussian.cpp")
        .read_text()
        .split("std::vector<std::pair<int, U>> records;")[0]
        + r"""
 int a[12];
 while(std::cin>>a[0]){
    for(int i=1;i<12;i++)std::cin>>a[i];
    Trial t;
    mpz_class q=0;
    assert(propose(a,t)&&verify(a,1596672000,t,q));
    std::cout<<q;
    for(auto i:t.t)std::cout<<" "<<i;
    for(auto i:t.d)std::cout<<" "<<i;
    for(auto &r:t.B)for(auto i:r)std::cout<<" "<<i;
    std::cout<<"\n";
 }
}
"""
    )
    for name, cpp in [("up", upper), ("lo", lower)]:
        out = temp / name
        subprocess.run(
            [
                "g++",
                "-O3",
                "-std=c++17",
                "-ffp-contract=off",
                "-x",
                "c++",
                "-",
                "-o",
                str(out),
                "-lgmpxx",
                "-lgmp",
            ],
            input=cpp.encode(),
            check=True,
        )


def beta(line, bases, a):
    hi, lo, *rest = map(int, line.split())
    order = rest[:12]
    assert sorted(order) == list(range(12))
    law = {
        frozenset(i for i in range(12) if mask >> i & 1): v
        for mask, v in zip(rest[12::2], rest[13::2])
    }
    assert set(law) == bases and all(x > 0 for x in law.values())
    total = sum(law.values())
    assert all(
        sum(w for C, w in law.items() if i in C) * 15 == a[i] * total for i in range(12)
    )
    log = arb(0)
    for i in range(11):
        prefix = defaultdict(lambda: [0, 0])
        for C, w in law.items():
            prefix[C.intersection(order[:i])][int(order[i] in C)] += w
        active = [(l, r) for l, r in prefix.values() if l and r]
        parts = [arb(l * r) / (l + r) for l, r in active]
        z = sum(parts)
        for (l, r), u in zip(active, parts):
            p = u / z
            x = arb(15 * l) / (2 * total * p)
            y = arb(15 * r) / (2 * total * p)
            log += p * (x.lgamma() + y.lgamma() - (x + y).lgamma())
    U = arb((hi << 64) + lo) / (1 << 100)
    exact = log.exp()
    assert exact < U
    return exact


def normal(line, bases, a):
    floor, *raw = map(int, line.split())
    t = raw[:12]
    d = [arb(i) / 4096 for i in raw[12:23]]
    B = [[arb(i) / 4096 for i in raw[k : k + 11]] for k in range(23, len(raw), 11)]
    assert len(B) == 11 and all(B[i][i] > 0 for i in range(11))
    assert all(B[i][j] == 0 for i in range(11) for j in range(i + 1, 11))
    z = arb(0)
    for C in bases:
        v = [int(i in C) - arb(a[i]) / 15 for i in range(11)]
        w = sum(sum(r[j] * y for r, y in zip(B, v)) ** 2 for j in range(11))
        z += prod(t[i] for i in C) * ((w - sum(u * y for u, y in zip(d, v))) / 15).exp()
    det = prod(B[i][i] for i in range(11))
    exact = (
        det
        * (
            (4 * arb.pi() * arb(1).exp() / 15) ** 11
            * prod(x**k for x, k in zip(t, a))
            / z**15
        ).sqrt()
    )
    assert arb(floor) / 10**35 < exact
    return exact


def checks(ref, source, rep, temp, numerics):
    raw = source.read_bytes()
    assert sha256(raw).hexdigest() == ref["digest"] and len(raw) == 12 * ref["terms"]
    bases = {
        frozenset(C)
        for C in combinations(range(12), 5)
        if nx.is_connected(
            nx.Graph(
                [(v, v) for v in range(8)]
                + [e for i, e in enumerate(rep) if i not in C]
            )
        )
    }
    assert len(bases) in (336, 384)
    j = ref["placement"]
    M = ref.get("markers", [0, 10, 11] if j == 97 else [2, 7, 8])
    S = ref.get("section", 1)
    exps = []
    codes = []
    for pos in [0, ref["terms"] // 2, ref["terms"] - 1]:
        code = struct.unpack_from("<i", raw, 12 * pos)[0]
        e = [code // (5**k) % 5 for k in range(11)]
        e.append(22 - sum(e))
        e[S], e[11] = e[11], e[S]
        a = [
            2 * (x + 1 + (k in M)) + (k == ref["distinguished"])
            for k, x in enumerate(e)
        ]
        exps.append(a)
        codes.append(code)
    lo = subprocess.check_output(
        [str(temp / "lo"), "probe"],
        input=gaussian.payload(ref)
        + b" "
        + (" ".join(str(q) for row in exps for q in row)).encode(),
    ).splitlines()
    up = subprocess.check_output(
        [str(temp / "up")],
        input=holder.payload(ref, numerics) + (" ".join(map(str, codes))).encode(),
    ).splitlines()
    for a, l, h in zip(exps, lo, up, strict=True):
        assert normal(l, bases, a) < beta(h, bases, a)
    return dict(placement=j, codes=codes)


def main(path, triangle, cube):
    numerics = (" ".join(map(str, holder.constants())) + "\n").encode()
    reps, _ = fold.marked_groups(
        [
            d
            for line in path.read_bytes().splitlines()
            if isinstance((d := json.loads(line)), dict)
        ]
    )
    probes = []
    with TemporaryDirectory() as tmp:
        temp = Path(tmp)
        executables(temp)
        for name in ("triangle", "cube"):
            inputs = json.loads((src / (name + "_sign.json")).read_text())["placements"]
            for i, ref in enumerate(inputs):
                p = (
                    triangle / str(ref["placement"]) / "full-0.bin"
                    if name == "triangle"
                    else cube / f"cube-sign-{i}.bin"
                )
                probes.append(
                    checks(ref, p, reps[3 if name == "triangle" else 1], temp, numerics)
                )
    return dict(probes=probes, physical=physical(path))


if __name__ == "__main__":
    print(json.dumps(main(*map(Path, sys.argv[1:])), indent=2))
