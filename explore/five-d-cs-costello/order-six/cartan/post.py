"""Exact finite-field tests after integrating six variables on core 64."""

from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import sys

from flint import fmpq as Q, nmod_mat
from orbits import CHECK, helper, setup
from tripod import indices, tripod, moments, quadrature

here = Path(__file__).resolve().parent
p = helper["p"]


def field(x):
    x = Q(x)
    return int(x.numerator) * pow(int(x.denominator), -1, p) % p


def terms(path, g):
    stream = Path(path).read_bytes()
    assert (
        sha256(stream).hexdigest()
        == json.loads((here / "star.json").read_text())["outputs_sha256"]
    )
    terms = []
    for line in stream.splitlines():
        y = json.loads(line)
        if isinstance(y, list) and y[1] == g:
            terms.append([y[0], *y[2:], None])
    return terms


def run_engine(terms, g, E):
    src = CHECK.with_suffix(".cpp").read_text()
    a = src.index("    for (int n = 1; n <= 3; n++)")
    b = src.index("      invert();", a)
    src = (
        src[:a]
        + """    for(int i=1;i<=13;i++)for(int j=1;j<=13;j++)for(int k=1;k<=13;k++){
       if(i+j+k>26)continue;
       T[0]=i;T[1]=j;T[2]=k;
       for(int e=3;e<15;e++)T[e]=e+1;
 """
        + src[b:]
    )
    lines = [" ".join(map(str, helper["nodes"] + helper["weights"]))] + setup(
        E, g, terms
    )
    with TemporaryDirectory() as temp:
        file = Path(temp) / "post.cpp"
        exe = Path(temp) / "post"
        file.write_text(src)
        subprocess.run(
            ["c++", "-std=c++17", "-O3", "-march=native", str(file), "-o", str(exe)],
            check=True,
        )
        return subprocess.run(
            [str(exe)],
            input=("\n".join(lines) + "\n").encode(),
            capture_output=True,
            check=True,
        ).stdout


def main(path, g=64):
    cores = json.loads((here.parent / "census/receipt_10.json").read_text())["census"][
        "core_rows"
    ]
    for graph in json.loads((here / "core.json").read_text())["ranks"]:
        edges = cores[int(graph)]["edges"]
        neighbours = {b for a, b in edges if a == 0}
        interior = set(range(1, 10)) - neighbours
        assert len(interior) == 6
        seen = {min(interior)}
        for _ in interior:
            for a, b in edges:
                if a in interior and b in interior and (a in seen or b in seen):
                    seen.update((a, b))
        assert all(
            any(v in e and sum(e) - v in seen for e in edges) for v in neighbours
        )
    E = cores[g]["edges"]
    t = terms(path, g)
    raw = run_engine(t, g, E)
    star, U, a = tripod(E, list(range(1, 16)), 0)
    assert star == [0, 1, 2]
    W = quadrature(a, moments(a))
    values = []
    for k in indices:
        x, y, z = [i + 1 + field(v) for i, v in zip(k, a)]
        factor = pow(field(U) * (x * y + y * z + x * z), 13, p)
        values.append([factor * field(c) % p for c in W[k]])
    matrix = nmod_mat(values, p).transpose()
    total = nmod_mat(4, 3, p)
    pergraph = {}
    for row, s in zip(raw.splitlines(), t, strict=True):
        c, j, *v = map(int, row.split())
        assert c == g and j == s[0] and len(v) == 3 * len(indices)
        coeff = matrix * nmod_mat(len(indices), 3, v, p)
        total += coeff
        pergraph[j] = [[int(z) for z in r] for r in coeff.tolist()]
    assert total.rank() == 3
    return dict(
        core=g,
        placements=len(t),
        rank=total.rank(),
        matrix=[[int(z) for z in r] for r in total.tolist()],
        per_graph=pergraph,
        digest=sha256(raw).hexdigest(),
    )


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1]), indent=2))
