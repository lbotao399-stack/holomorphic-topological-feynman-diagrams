"""Full-source polynomial certificates for every fourth-order ratio chart.

Every source coefficient is checked before choosing its four holomorphic
components. The density comparison is a unit triangular identity of all
polynomial differential rows, rather than a fitted determinant at points.
"""

from collections import Counter
import argparse
import hashlib
import gzip
import json
from types import SimpleNamespace

import networkx as nx
import sympy
from flint import fmpq_mpoly_ctx

from integrate import HERE, Graph, SPReduction, inputs, to_flint
from rational_block import BlockTriangular
from htk.spred import _apply
from htk.series import series_chains


def block_certificate(red):
    graph = red.G
    outputs = [v for v in range(graph.root) if graph.degree(v) == 2]
    symbols = {v: [sympy.Symbol(f"l{v}_{a}") for a in range(4)] for v in outputs}
    names = [str(x) for row in symbols.values() for x in row]
    adapter = SimpleNamespace(H=4, red=red, outputs=outputs, lam_sym=symbols,
                              lam_index={name: i for i, name in enumerate(names)})
    block = BlockTriangular(adapter, npoints=1)
    assert block.sign == red.orientation
    loops = []
    for move, (_, selected) in zip(red.moves, block.choice):
        loops.append([(move.chains[i][j], move.signs[i][j], i) for i, j in selected])
    selected_edges = {edge for row in loops for edge, sign, i in row}
    tree = nx.Graph()
    tree.add_nodes_from(range(graph.nv))
    tree.add_edges_from(edge for i, edge in enumerate(graph.edges) if i not in selected_edges)
    assert nx.is_tree(tree) and len(selected_edges) == 4
    derivative = {
        (edge, coordinate, source): sign * red.resp[edge][source].diff(red.ring.gens[coordinate])
        for row in loops for edge, sign, i in row
        for coordinate in range(16) for source in range(graph.root)
    }
    cur = dict(enumerate(graph.edges))
    comparisons = 0
    local_comparisons = 0
    for step, move in enumerate(red.moves):
        cur = _apply(cur, move.chains, move.p, move.q, move.new_edge)
        later = [(edge, sign, i) for row in loops[step+1:] for edge, sign, i in row]
        later_edges = {edge for edge, sign, i in later}
        tree = nx.Graph()
        tree.add_nodes_from(v for endpoints in cur.values() for v in endpoints)
        tree.add_edges_from(endpoints for edge, endpoints in cur.items()
                            if edge not in later_edges and edge != move.new_edge)
        side = nx.node_connected_component(tree, move.p)
        assert move.q not in side
        coefficients = {
            edge: -sign * (int(graph.edges[edge][0] in side) - int(graph.edges[edge][1] in side))
            for edge, sign, i in later
        }
        for local, (edge, sign, chain) in enumerate(loops[step]):
            row = block.rows[block.rowblocks[step][4*local]][0]
            weight = red._bpoly[move.wblock.bary[chain]]
            for coordinate in range(16):
                for source in range(graph.root):
                    expected = derivative[edge, coordinate, source] - weight * sum(
                        (coefficient * derivative[later_edge, coordinate, source]
                         for later_edge, coefficient in coefficients.items()), red.ring.zero)
                    assert expected == row[coordinate][source], (step, edge, coordinate, source)
                    comparisons += 1
            if red.tight_plan:
                # Native local determinants omit chain zero. Changing the
                # omitted chain is a unimodular loop-row transformation. Its
                # determinant is raised to the fourth power in C^4.
                local_rows = []
                for retained in range(1, len(move.chains)):
                    columns = [move.yred if j == retained else [red.ring.zero]*graph.root
                               for j in range(1,len(move.chains))]
                    for j, edges in enumerate(move.chains):
                        multiplier = red._bpoly[move.wblock.bary[retained]] - int(retained == j)
                        columns.extend([[multiplier * coefficient for coefficient in move.Q[j][l]]
                                        for l in range(1,len(edges))])
                    local_rows.append(columns)
                if chain:
                    native = local_rows[chain-1]
                else:
                    native = [[-sum((r[j][v] for r in local_rows), red.ring.zero)
                               for v in range(graph.root)] for j in range(len(block.colblocks[step]))]
                for column, actual in enumerate(block.colblocks[step]):
                    for source in range(graph.root):
                        assert native[column][source] == row[actual][source]
                        local_comparisons += 1
    return comparisons, local_comparisons, len(block.terms)


def calculate(record):
    graph = Graph(record["nv"], record["edges"])
    red = SPReduction(graph, D=4)
    chains = series_chains(graph)
    core = nx.MultiGraph()
    core.add_edges_from((chain.vertices[0], chain.vertices[-1]) for chain in chains)
    bulk = core.copy()
    bulk.remove_node(graph.root)
    assert len(chains) == 7 and sorted(dict(bulk.degree()).values()) == [1,1,2]
    assert sorted(core.degree(v) for v in bulk) == [3,3,3]
    assert core.degree(graph.root) == 5
    assert sum(len(chain.edges) for chain in chains) == 17
    ctx = fmpq_mpoly_ctx.get(tuple(red.coords))
    response = [[to_flint(poly, ctx) for poly in row] for row in red.resp]
    assert all(max(power, default=0) <= 1 for row in red.resp for poly in row for power in poly)
    conservation = 0
    for vertex in range(graph.nv):
        for source in range(graph.root):
            total = sum(((int(u == vertex)-int(v == vertex)) * response[edge][source]
                         for edge, (u,v) in enumerate(graph.edges)), ctx.constant(0))
            expected = -1 if vertex == graph.root else int(vertex == source)
            assert total == expected
            conservation += 1
    barycentric = {name: to_flint(poly, ctx) for name,poly in red._bpoly.items()}
    voltage = 0
    for cycle in graph.fundamental_cycles():
        edges = [edge for edge,sign in enumerate(cycle) if sign]
        common = {name: -min(red.texp[edge].get(name,0) for edge in edges) for name in red.bary}
        scaled_times = {}
        for edge in edges:
            polynomial = ctx.constant(cycle[edge])
            for name in red.bary:
                polynomial *= barycentric[name] ** (red.texp[edge].get(name,0)+common[name])
            scaled_times[edge] = polynomial
        for source in range(graph.root):
            assert not sum((polynomial * response[edge][source]
                            for edge,polynomial in scaled_times.items()), ctx.constant(0))
            voltage += 1
    row_comparisons, local_comparisons, laplace_terms = block_certificate(red)
    chart = {
        "index": record["index"], "nv": graph.nv, "edges": record["edges"], "aut": record["aut"],
        "coordinates": red.coords, "blocks": [block.indep for block in red.blocks],
        "barycentric_blocks": [block.bary for block in red.blocks],
        "orientation": red.orientation, "cotree": graph.cotree(),
        "times": [red.texp[edge] for edge in range(graph.ne)],
        "source_coefficients": [[[[list(power), str(coefficient)] for power,coefficient in sorted(poly.items())]
                                 for poly in row] for row in red.resp],
    }
    checks = {"index": record["index"], "conservation": conservation, "voltage": voltage,
              "row_comparisons": row_comparisons, "local_comparisons": local_comparisons,
              "laplace_terms": laplace_terms,
              "source_coefficients": graph.ne*graph.root,
              "source_monomials": sum(len(poly) for row in red.resp for poly in row)}
    return chart, checks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--indices", type=int, nargs="*")
    args = parser.parse_args()
    records = inputs()
    if args.indices:
        records = [record for record in records if record["index"] in args.indices]
    charts, checks = [], []
    for record in records:
        chart, check = calculate(record)
        charts.append(chart)
        checks.append(check)
        print(f"Graph {record['index']}: all source identities pass", flush=True)
    serialized = json.dumps(charts, separators=(",", ":"), sort_keys=True) + "\n"
    result = {"charts_sha256": hashlib.sha256(serialized.encode()).hexdigest(), "graphs": checks,
              "totals": dict(sum((Counter({k:v for k,v in row.items() if k != 'index'})
                                   for row in checks), Counter()))}
    if args.indices:
        print(json.dumps(result, indent=2))
    elif args.write:
        (HERE / "charts.json.gz").write_bytes(gzip.compress(serialized.encode(), compresslevel=9, mtime=0))
        (HERE / "algebra.json").write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert gzip.decompress((HERE / "charts.json.gz").read_bytes()).decode() == serialized
        assert json.loads((HERE / "algebra.json").read_text()) == result
    print(result["totals"])


if __name__ == "__main__":
    main()
