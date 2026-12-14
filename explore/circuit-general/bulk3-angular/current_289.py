"""Push a marked flow through the two-star transformation on bulk3 graph 289."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations
from math import factorial, lcm, prod
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import sys

import networkx as nx
from flint import fmpq, fmpz_mpoly_ctx
from direct import (ROWS, CurrentRelations, certify, digest, encoded,
                    finish, star)
from path_minor import JoinedEngine
from path_bare import SKEL, paired, save

HERE = Path(__file__).resolve().parent
REF, = (r for r in json.loads((HERE/'more_bare.json').read_text())['rows']
        if r['index'] == 289)
ROUTE = REF['route']
EDGES = tuple(map(tuple, ROUTE['edges']))
SLOTS = ROUTE['target_slot']


def report(*args):
    print(*args, file=sys.stderr, flush=True)


def shares(folder):
    """Scalar powers with no mark, first share and second share."""
    obj = JoinedEngine(ROWS[289], tree=tuple(REF['tree']), max_terms=5000000)
    chains = [tuple(ch.edges) for ch in obj._chains]
    edges = tuple(tuple(sorted(e)) for e in obj._core)
    assert all(set(p) in [set(ch) for ch in chains] for p in [(11,14),(13,15)])
    assert [ROWS[289]['edges'][i] for i in (11,14,13,15)] == [
        [5,10],[7,10],[6,11],[7,11]]
    assert len(obj._bare) == REF['original']['terms']
    report("minor",len(obj._bare))
    # Integrate the four shares before eliminating either star.
    sums = [{}, {}, {}]
    facts = [factorial(i) for i in range(9)]
    for powers, val in obj._bare.terms():
        p = tuple(map(int,powers))
        alpha = tuple(sum(1+p[j] for j in ch) for ch in chains)
        assert 0 < min(alpha) <= max(alpha) < 8
        b = val * fmpq(prod(facts[i] for i in p), prod(facts[i-1] for i in alpha))
        for data,w in zip(sums, (b, b*fmpq(1+p[11],2+p[11]+p[14]),
                                 b*fmpq(1+p[13],2+p[13]+p[15]))):
            data[alpha] = data.get(alpha,0) + w
    del obj
    result = []
    for j in range(3):
        data = {p:v for p,v in sums[j].items() if v}
        sums[j].clear()
        steps = []
        current = edges
        size = len(data)
        report("series",j,size)
        for vertex in ROUTE['centers']:
            current, data = star(current,data,vertex,8,steps)
        assert tuple(sorted(current)) == EDGES
        order = [current.index(e) for e in EDGES]
        den = lcm(*(int(v.q) for v in data.values()))
        terms = sorted([[p[i] for i in order], int(v*den)] for p,v in data.items())
        if j == 0:
            dual = sorted([[8-a[SLOTS.index(i)] for i in range(11)],v] for a,v in terms)
            trial = dict(target='V7_2',core_edges=SKEL['V7_2'],q=8,terms=dual,denominator=den)
            assert digest(trial) == REF['scalar_sha256']
        result.append(dict(series=size, stars=steps, terms=len(terms),
                           denominator=den, sha256=digest(terms)))
        save(folder/f'share{j}.json',terms)
        report("terminal",j,len(terms))
    save(folder/'shares.json',result)
    return result


def transfer(ctx):
    """Numerators on 6 to 7 in the two grounded terminal dipoles."""
    U, a, b = {}, {}, {}
    for indices in combinations(range(11),5):
        g = nx.Graph(EDGES[j] for j in indices)
        if len(g) != 6 or not nx.is_tree(g):
            continue
        key = tuple(int(i not in indices) for i in range(11))
        U[key] = 1
        if (6,7) in g.edges:
            g.remove_edge(6,7)
            part = nx.node_connected_component(g,7)
            # Flow toward 6 on the tree is negative on 6 -> 7.
            if 5 in part:
                a[key] = -1
            b[key] = -1
    assert len(U) == ROUTE['trees']
    return tuple(ctx.from_dict(d) for d in (U,a,b))


def combine(folder, meta):
    ctx = fmpz_mpoly_ctx.get(tuple(f't{i}' for i in range(11)))
    den = lcm(*(m['denominator'] for m in meta))
    U, a, b = transfer(ctx)
    info = dict(shares=meta, cotrees=[len(v) for v in (U,a,b)])
    top = ctx.constant(0)
    for j, f in enumerate((-a, a-b, U+b)):
        terms = json.loads((folder/f'share{j}.json').read_text())
        assert digest(terms) == meta[j]['sha256']
        P = ctx.from_dict({tuple(u-1 for u in p):w for p,w in terms})
        assert len(P) == len(terms)
        top += (den // meta[j]['denominator']) * (P*f)
        report("marked", j, len(top))
        del P, terms
    assert top.total_degree() == 43
    info.update(denominator=den,scalar_terms=len(top))
    return top,info


def plane(folder, meta):
    from hashlib import sha256
    import gzip
    top,info = combine(folder,meta)
    hasher = sha256()
    order = tuple(SLOTS.index(i) for i in range(11))

    def terms():
        with gzip.open(folder/'marked.jsonl.gz','wb',compresslevel=1) as out:
            for p,v in top.terms():
                alpha = [8-int(p[i]) for i in order]
                w = int(v)
                data = (json.dumps([alpha,w],separators=(',',':'))+'\n').encode()
                out.write(data)
                hasher.update(data)
                yield alpha,w

    target = dict(q=9, core_edges=SKEL['V7_2'], terms=terms())
    reflected, weights = paired.aggregate(target)
    del top
    info.update(rows_sha256=hasher.hexdigest(), grouped=len(weights))
    report("grouped",len(weights))
    save(folder/'weights.json',[[a,b,c,w] for (a,b,c),w in weights.items()])
    save(folder/'info.json',info)
    return info,weights


def evaluate(folder, info, weights):
    _, reflected = paired.layout(SKEL['V7_2'])
    rows = list(paired.rows(*paired.sum_products(9,reflected,weights,info['denominator'])))
    save(folder/'plane.json',rows)
    report("plane",len(rows))
    finish(rows,68,info)
    assert info['diagonal_terms'] == 0
    rel = CurrentRelations(ROWS[289])
    assert rel.free == [47]
    bare, value = [{k:Q(v) for k,v in r['channels'].items()} for r in (REF,info)]
    values = rel.reconstruct(bare,{47:value})
    return dict(index=289, bare=encoded(bare), marked=info, rank=rel.rank,
                equations=len(rel.rows), automorphisms=len(rel.automorphisms),
                currents=[[encoded(v) for v in row] for row in values],
                checks=certify([v for row in values for v in row]))


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--export', type=Path)
    parser.add_argument('--resume',choices=['shares','weights'])
    opt = parser.parse_args()
    if opt.resume and not opt.export:
        parser.error('--resume requires --export')
    with TemporaryDirectory() as tmp:
        dest = opt.export or Path(tmp)
        dest.mkdir(parents=True,exist_ok=True)
        if opt.resume == 'weights':
            data = json.loads((dest/'info.json').read_text())
            coef = {(tuple(a),tuple(b),c):w for a,b,c,w in json.loads((dest/'weights.json').read_text())}
        else:
            source = json.loads((dest/'shares.json').read_text()) if opt.resume else shares(dest)
            data,coef = plane(dest,source)
        print(json.dumps(evaluate(dest,data,coef),indent=2))
