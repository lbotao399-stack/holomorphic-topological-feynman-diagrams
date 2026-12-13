"""Exact source and color reductions before six-loop scalar integration."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations, permutations
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
GRAPHS = HERE.parent/'census/graphs_10.json'
COLORS = HERE.parent/'census/six_loop_colors.json'
PROBE = ((1,0),(0,1),(1,1),(-2,-2))


def minors(perm):
    return tuple(PROBE[i][0]*PROBE[j][1]-PROBE[i][1]*PROBE[j][0]
                 for i,j in combinations(perm[:3],2))


def sign(perm):
    return (-1)**sum(i>j for i,j in combinations(perm,2))


def cyclic(perm):
    # Positions of the ordered matrix units in a source assignment.
    return tuple(perm.index(i) for i in range(4))


def modes():
    data = {}
    for p in permutations(range(4)):
        v = minors(p)
        data.setdefault(max(v,tuple(-k for k in v)),[]).append(p)
    assert len(data) == 12
    for a,b in data.values():
        assert b == tuple((1,0,2,3)[i] for i in a)
        assert sign(a) == -sign(b)
        assert all(PROBE[i] == PROBE[j][::-1] for i,j in zip(a,b))
    return list(data.values())


def calculate():
    groups = modes()
    graphs = json.loads(GRAPHS.read_text())
    colors = json.loads(COLORS.read_text())
    assert len(graphs) == len(colors) == 4420
    empty = []
    direct = Counter()
    after = Counter()
    for index,(graph,color) in enumerate(zip(graphs,colors)):
        assert color['graph'] == index
        if not color['bare']:
            continue
        coeff = {}
        for row in color['bare']:
            if len(row['trace'])==1:
                word = tuple(row['trace'][0])
                for i in range(4):
                    coeff[word[i:]+word[:i]] = dict(row['rank_coefficients'])
        assert any(coeff.values())
        pairs = [tuple(v-10 for v in chain[1:-1]) for chain in graph['chains'] if len(chain)==4]
        assert all(len(chain)<=4 for chain in graph['chains'])
        n = m = 0
        for a,b in groups:
            if coeff.get(cyclic(a),{}) == coeff.get(cyclic(b),{}):
                continue
            n += 1
            if not any({a[i],a[j]}=={2,3} for i,j in pairs):
                m += 1
        direct[n] += 1
        after[m] += 1
        if m == 0:
            empty.append(index)
            assert n == 0 and len(coeff) == 24
            assert all(v == {2:(-12 if index==1844 else 12)} for v in coeff.values())
    assert empty == [1844,2030]
    assert sum(after.values()) == 4373
    return dict(nonzero_full_colors=sum(after.values()),zero_on_original_detector=empty,
                remaining_bare_graphs=sum(after.values())-len(empty),
                histogram_after_color_pairs=dict(sorted(direct.items())),
                histogram_after_splitting_columns=dict(sorted(after.items())),
                surviving_source_modes=sum(k*v for k,v in after.items()),
                input_sha256={p.name:sha256(p.read_bytes()).hexdigest()
                              for p in [Path(__file__),GRAPHS,COLORS]})


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    content = json.dumps(calculate(),indent=2,sort_keys=True)+'\n'
    target = HERE/'bare_detector.json'
    if args.write:
        target.write_text(content)
    else:
        assert target.read_text() == content
    print(content,end='')
