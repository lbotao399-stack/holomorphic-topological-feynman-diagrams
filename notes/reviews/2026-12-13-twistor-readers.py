"""Check the first six nested edge sets by component cuts and symbolic minors."""

from pathlib import Path
from math import lcm
import json
import sympy as sp
import networkx as nx

ROOT = (
    Path(__file__).resolve().parents[2] / "explore/circuit-general/twistor-completion"
)
z = sp.Symbol("z")


def primitive(Y, edges):
    f = sp.Poly(
        sp.Matrix(
            [[Y[e, 2 * k] + z * Y[e, 2 * k + 1] for k in range(3)] for e in edges]
        ).det(),
        z,
    )
    assert f.degree() >= 0
    v = f.primitive()[1]
    if next(x for x in v.all_coeffs()[::-1] if x) < 0:
        v = -v
    return v


def check(case, rec, arch):
    E = case["original_edges"]
    source = sp.Matrix(case["full_balanced_sources"])
    S = arch["six"]
    T = arch["triple"]
    J = arch["other"]
    assert len(set(T) | set(J)) == 4 and set(T) | set(J) <= set(S) and len(set(S)) == 6
    G = nx.Graph()
    G.add_nodes_from(range(12))
    G.add_edges_from(e for j, e in enumerate(E) if j not in S)
    comps = list(nx.connected_components(G))
    assert len(comps) == 4
    cuts = sp.Matrix(
        [[int(E[j][0] in c) - int(E[j][1] in c) for j in S] for c in comps[:-1]]
    )
    charges = sp.Matrix(
        [[sum(source[i, k] for i in c) for k in range(3)] for c in comps[:-1]]
    )
    assert charges.det() and cuts.rank() == 3
    Y = sp.Matrix(
        [[sp.Rational(x) for pair in row for x in pair] for row in rec["all_currents"]]
    )
    D = lcm(*(int(x.q) for x in Y))
    assert D == int(arch["scale"])
    W = Y[S, :]
    assert (W * D).det() == int(arch["det"]) != 0
    for j, b in enumerate(map(sp.Rational, rec["bare"])):
        assert cuts * W[:, j::2] == b * charges
    constants = charges.inv() * cuts
    f = primitive(D * Y, T)
    g = primitive(D * Y, J)
    for poly, name in [(f, "cubic"), (g, "second_cubic")]:
        assert [str(poly.nth(i)) for i in range(4)] == arch[name]
    assert f.degree() == 3 and f.is_irreducible
    res = sp.resultant(f.as_expr(), g.as_expr(), z)
    assert res
    # Dual functionals annihilating the bare span need rank three.
    a, b = map(sp.Rational, rec["bare"])
    H = b * W[:, 0::2] - a * W[:, 1::2]
    assert H.rank() == 3
    return dict(
        index=rec["index"],
        components=[sorted(c) for c in comps],
        cut_determinant=int(charges.det()),
        constant_rows=[[str(x) for x in row] for row in constants.tolist()],
        resultant_bits=abs(int(res)).bit_length(),
    )


def main():
    path = ROOT / "first"
    from argparse import ArgumentParser

    parser = ArgumentParser()
    parser.add_argument("--moments", type=Path, default=path / "first.json")
    parser.add_argument("--readers", type=Path, default=path / "readers.json")
    parser.add_argument("--all", action="store_true")
    opts = parser.parse_args()
    census = json.loads((ROOT / "kernels.json").read_text())
    rows = json.loads(opts.moments.read_text())
    cert = json.loads(opts.readers.read_text())
    out = []
    targets = [x["index"] for x in cert] if opts.all else [56, 58, 60, 61, 62, 63]
    rows = {x["index"]: x for x in rows}
    cert = {x["index"]: x for x in cert}
    for i in targets:
        rec, arch = rows[i], cert[i]
        i = rec["index"]
        assert i == arch["index"] == census[i]["index"]
        out.append(check(census[i], rec, arch))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
