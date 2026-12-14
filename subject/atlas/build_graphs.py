"""graphs.json: all admissible graphs for the bounds BOUNDS, canonical IDs, flags, cross-checks.

python3 build_graphs.py            (writes graphs.json; log on stdout)
"""
import json
import sys
import time
from pathlib import Path

import networkx as nx

import atlas_lib as A
from htk import catalog

HERE = Path(__file__).resolve().parent
BOUNDS = {2: 7, 3: 5, 4: 4, 5: 3, 6: 3}
COUNT_ONLY = [(5, 4), (6, 4)]
COUNTS_TXT = A.REPO / "results" / "graph_counts.txt"


def parse_counts():
    out = {}
    for line in COUNTS_TXT.read_text().splitlines():
        if line.startswith("d=") and "total=" in line and "theta" not in line and "graphs of Q_n" not in line:
            head, tail = line.split(":", 1)
            d = int(head.split()[0][2:])
            n = int(head.split()[1][2:])
            fields = dict(tok.split("=") for tok in tail.split("[")[0].split())
            out[(d, n)] = {k: int(v) for k, v in fields.items()}
    return out


def ref_atlas_census():
    """(D,n) -> (graphs, SP) from explore/circuit-general/atlas/REPORT.md §2 table."""
    out = {}
    for line in (A.REPO / "explore/circuit-general/atlas/REPORT.md").read_text().splitlines():
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cells) == 13 and cells[0].isdigit() and cells[1].isdigit():
            out[(int(cells[0]), int(cells[1]))] = (int(cells[2]), int(cells[3]))
    return out


def main():
    t0 = time.time()
    ref = parse_counts()
    census = ref_atlas_census()
    red = A.Reducer()
    graphs, counts, checks = [], {}, []
    for D in sorted(BOUNDS):
        for n in range(1, BOUNDS[D] + 1):
            t = time.time()
            recs = A.enumerate_admissible(D, n)
            nv, ne = (D - 1) * n + 2, D * n + 1
            rows = []
            for k, r in enumerate(recs, 1):
                assert r["nv"] == nv and len(r["edges"]) == ne
                G = A.to_nx(nv, r["edges"])
                sp = catalog.is_sp(G)
                ch = red.chain_reducible(G, D)
                yd = red.yd_reducible(G) if D == 2 else None
                rows.append(dict(
                    id="D%dn%d-%d" % (D, n, k), D=D, n=n, nv=nv, ne=ne,
                    edges=[list(e) for e in r["edges"]], aut=r["aut"],
                    sp=sp, chain_reducible=ch, yd_reducible=yd,
                    max_degree=max(d for _, d in G.degree()),
                    skeleton=catalog.describe(G),
                    chains=None if r["skeleton"] is None else [list(c) for c in r["skeleton"]]))
            # independent admissibility: htk.bulk_kernels._check_admissible on every graph
            adm = all(A.branch_check(D, nv, x["edges"]) for x in rows)
            # brute-force subset bound (catalog.sparse_ok) when |V| <= 12
            brute = all(catalog.tight_ok(A.to_nx(nv, x["edges"]), D) for x in rows) if nv <= 12 else None
            c = dict(total=len(rows), SP=sum(x["sp"] for x in rows), CH=sum(x["chain_reducible"] for x in rows),
                     cubic=sum(x["max_degree"] <= 3 for x in rows))
            c["nonSP"] = c["total"] - c["SP"]
            if D == 2:
                c["YD"] = sum(x["yd_reducible"] for x in rows)
            counts["D%dn%d" % (D, n)] = c
            msg = "D=%d n=%d |V|=%d |I|=%d: %s  admissible(_check_admissible)=%s sparse_ok(brute)=%s  %.1fs" % (
                D, n, nv, ne, " ".join("%s=%d" % kv for kv in c.items()), adm, brute, time.time() - t)
            print(msg, flush=True)
            assert adm and brute is not False
            if (D, n) in ref:
                agree = all(ref[(D, n)][k] == c[k] for k in ref[(D, n)] if k in c)
                checks.append(("graph_counts.txt", D, n, agree))
                print("    = results/graph_counts.txt:", agree, {k: ref[(D, n)][k] for k in ref[(D, n)] if k in c}, flush=True)
            if (D, n) in census:
                agree = census[(D, n)] == (c["total"], c["SP"])
                checks.append(("atlas/REPORT.md", D, n, agree))
                print("    = explore/circuit-general/atlas/REPORT.md §2 (graphs, SP):", agree, census[(D, n)], flush=True)
            if nv <= 8:
                # same isomorphism classes as htk.catalog.enumerate_tight; flags equal to catalog's
                old = catalog.enumerate_tight(D, n)
                certs = {}
                for G in old:
                    idx = {v: i for i, v in enumerate(G.nodes())}
                    cert = A.canon(nv, [(idx[a], idx[b]) for a, b in G.edges()])[0]
                    certs[cert] = G
                mine = {tuple(map(tuple, x["edges"])): x for x in rows}
                same = set(certs) == set(mine)
                flags = all(catalog.is_sp(G) == mine[cert]["sp"] and catalog.chain_reducible(G, D) == mine[cert]["chain_reducible"]
                            and (D != 2 or catalog.yd_reducible(G) == mine[cert]["yd_reducible"]) for cert, G in certs.items())
                auts = all(sum(1 for _ in nx.algorithms.isomorphism.GraphMatcher(G, G).isomorphisms_iter()) == mine[cert]["aut"]
                           for cert, G in certs.items())
                checks.append(("catalog.enumerate_tight", D, n, same and flags and auts))
                print("    = htk.catalog.enumerate_tight classes: %s; catalog flags: %s; |Aut| (GraphMatcher): %s" % (same, flags, auts), flush=True)
            if D == 2 and n >= 2:
                # Henneberg I/II from the previous level gives the same classes
                prev = [x for x in graphs if x["D"] == 2 and x["n"] == n - 1]
                hen = set()
                for x in prev:
                    for E in A.henneberg_extensions(x["nv"], [tuple(e) for e in x["edges"]]):
                        hen.add(A.canon(nv, E)[0])
                same = hen == {tuple(map(tuple, x["edges"])) for x in rows}
                checks.append(("Henneberg", D, n, same))
                print("    = Henneberg I/II extensions of D=2 n=%d: %s (%d classes)" % (n - 1, same, len(hen)), flush=True)
            if (D, n) == (3, 5):
                enum = json.loads((A.REPO / "explore/circuit-general/fiveloop/enum_d3.json").read_text())
                b3 = {A.canon(g["nv"], [tuple(e) for e in g["edges"]])[0] for g in enum["bulk3"]}
                cub = {tuple(map(tuple, x["edges"])) for x in rows if x["max_degree"] <= 3}
                same = b3 == cub
                checks.append(("fiveloop/enum_d3.json bulk3", D, n, same))
                print("    = explore/circuit-general/fiveloop/enum_d3.json bulk3 (410) = max degree 3 subset:", same, len(b3), len(cub), flush=True)
            graphs.extend(rows)
    counts_only = {}
    for D, n in COUNT_ONLY:
        t = time.time()
        recs = A.enumerate_admissible(D, n)
        nv = (D - 1) * n + 2
        Gs = [A.to_nx(nv, r["edges"]) for r in recs]
        c = dict(total=len(recs), SP=sum(catalog.is_sp(G) for G in Gs),
                 cubic=sum(max(d for _, d in G.degree()) <= 3 for G in Gs))
        c["nonSP"] = c["total"] - c["SP"]
        adm = all(A.branch_check(D, nv, r["edges"]) for r in recs)
        counts_only["D%dn%d" % (D, n)] = c
        print("count only D=%d n=%d |V|=%d |I|=%d: %s  admissible(_check_admissible)=%s  %.1fs" % (
            D, n, nv, D * n + 1, " ".join("%s=%d" % kv for kv in c.items()), adm, time.time() - t), flush=True)
        assert adm
    out = dict(
        schema="see README.md",
        bounds={"D%d" % D: BOUNDS[D] for D in BOUNDS},
        certificate="min over individualization-refinement leaves of the sorted edge list; edges below = certificate",
        counts=counts,
        counts_only=counts_only,
        graphs=graphs)
    with open(HERE / "graphs.json", "w") as f:
        f.write("{\n")
        for key in ("schema", "bounds", "certificate", "counts", "counts_only"):
            f.write(json.dumps(key) + ": " + json.dumps(out[key]) + ",\n")
        f.write('"graphs": [\n')
        f.write(",\n".join(json.dumps(g, separators=(",", ":")) for g in graphs))
        f.write("\n]}\n")
    print("checks:", sum(c[3] for c in checks), "/", len(checks), "agree")
    print("graphs.json: %d graphs, %.1fs" % (len(graphs), time.time() - t0))
    if not all(c[3] for c in checks):
        sys.exit(1)


if __name__ == "__main__":
    main()
