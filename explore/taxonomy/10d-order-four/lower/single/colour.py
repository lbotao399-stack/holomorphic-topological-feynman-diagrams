"""Three paired traceless projectors and two disjoint directed triples on Q4 Q0."""

from itertools import product, permutations, combinations
from types import SimpleNamespace
from pathlib import Path
import sys

from flint import fmpz_mpoly_ctx

HERE = Path(__file__).resolve().parent
CORE = HERE.parents[3] / 'circuit-general'
sys.path[:0] = [str(CORE / 'high-four/lifts'), str(CORE / 'assembly')]
from chart import system, current_minor
from enumerate_four import skeletons, decorations, record, parity

# The colour polynomial uses nine chain totals and the four individual
# segment times immediately after the retained bivalent vertices.
CTX = fmpz_mpoly_ctx.get(tuple(f'x{i}' for i in range(13)))


def catalogue():
    for index, skeleton in enumerate(skeletons()):
        if skeleton[0] == (3,)*6:
            for j, row in enumerate(decorations(3, skeleton)):
                yield record(3, j, index, skeleton, row)


def prepare(g):
    """Orient each chain from the smaller to the larger cubic vertex."""
    edges = [e for c in g['chains'] for e in zip(c, c[1:])]
    core = [(p[0], p[-1]) for p in g['chains']]
    chains = []
    k = 0
    for path in g['chains']:
        chains.append(list(range(k, k+len(path)-1)))
        k += len(path)-1
    src = [[0,0,0]]*6 + [[1,0,0], [0,1,0], [0,0,1], [-1,-1,-1]]
    graph, flow = system(dict(edges=edges), src)
    C = [tuple(row[c[0]] for row in graph.C) for c in chains]
    flags = []
    for v in range(10):
        row = [j for j, e in enumerate(edges) if v in e]
        if v >= 6:
            row.insert(1, 7+v)
        assert len(row) == 3
        flags.append(tuple(row))
    a = [(v,k) for v,row in enumerate(flags) for k in row]
    b = [(v,k) for k,row in enumerate(edges) for v in row] + [(v,v+7) for v in range(6,10)]
    chi = parity([a.index(v) for v in b])
    legs = [[k for k,e in enumerate(core) if v in e] for v in range(6)]
    return SimpleNamespace(g=g, edges=edges, core=core, chains=chains, C=C,
                           model=(graph,flow), leg=legs, chi=chi, src=src)


def planar(p):
    """Return exactly those cyclic orders at the cubic vertices giving five faces."""
    for switches in product((0,1), repeat=6):
        steps = {}
        for i, row in enumerate(p.leg):
            for k, e in enumerate(row):
                steps[i,e] = row[(k+(-1)**switches[i]) % 3]
        faces = []
        while steps:
            v,e = next(iter(steps))
            order = []
            while (v,e) in steps:
                j = steps.pop((v,e))
                a,b = p.core[j]
                order.append((j, 1 if a == v else -1))
                v,e = a+b-v, j
            faces.append(order)
        if len(faces) == 5:
            yield (-1)**sum(switches), faces


def pieces(p, faces):
    """Record potential q sites and the open intervals for the eight removed letters."""
    for row in faces:
        seq = []
        for j, s in row:
            c = p.chains[j]
            for k, a in enumerate(c[::s]):
                if k:
                    v = p.edges[a][int(s < 0)]
                    assert v >= 6
                    seq.append((v-6, s, j, 'q'))
                seq.append((a, s, j, 'e'))
        yield seq


def times(p):
    x = CTX.gens()
    t = []
    for j, c in enumerate(p.chains):
        offset = [x[p.edges[a][0]+3] for a in c[1:]]
        t.extend([x[j]-sum(offset)] + offset)
    return t


def paired_faces(p, faces):
    return [[sum(s*CTX.gen(j)*p.C[j][i] for j,s in row) for i in range(4)] for row in faces]


def triple(p, row, t):
    """Starting the directed triple between the two q sites exchanges them."""
    ids = [i for i, (_,_,_,w) in enumerate(row) if w == 'q']
    for a, b in combinations(ids, 2):
        u,x,_,_ = row[a]
        v,y,_,_ = row[b]
        vec = [sum(s*t[k]*(-1 if a < l < b else 1)*p.C[j][i]
                   for l,(k,s,j,w) in enumerate(row) if w == 'e') for i in range(4)]
        yield (u,v), x*y, vec


def colour(p):
    """The signed sum of products of two cotree determinants."""
    t = times(p)
    acc = CTX.constant(0)
    count = possible = 0
    for orientation, faces in planar(p):
        count += 1
        normal = paired_faces(p, faces)
        sequence = list(pieces(p, faces))
        for b,c in permutations(range(5), 2):
            others = [normal[j] for j in range(5) if j not in (b,c)]
            for u, x, v1 in triple(p, sequence[b], t):
                for v, y, v2 in triple(p, sequence[c], t):
                    if set(u) & set(v):
                        continue
                    first = current_minor.polynomial_det([*others, v1], CTX)
                    second = current_minor.polynomial_det([*others, v2], CTX)
                    possible += 1
                    acc += orientation*parity(u+v)*x*y*first*second
    return 6*p.chi*acc, count, possible
