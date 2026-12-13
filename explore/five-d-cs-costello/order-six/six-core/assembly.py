"""Compare the 53 direct colour sums with every surviving signed representative."""
from argparse import ArgumentParser
from collections import Counter,defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import permutations
from pathlib import Path
import json

from classify import HERE,IDS,GRAPHS,reduce,colors,require
from original import P,color_weights
from two import BASES,cross

RANKS = (0,2,4,6)
PERMS = tuple(permutations(range(4)))
KEY = 'known_detector_divided_by_64_epsilon_pi_nu_cubed'


def read(name):
    return json.loads((HERE/name).read_text())


def compact(data):
    return {key:q for key,q in data.items() if q}


def representatives(archive=None):
    weights = defaultdict(Counter)
    before = Counter()
    for i in sorted(IDS):
        rows = reduce.old.representatives(GRAPHS[i],colors()[i]['bare'])[2]
        before['single' if i<55 else 'double'] += len(rows)
        target,swaps = reduce.moves(i)
        require(target in IDS,'Six-vertex closure')
        for perm,mult,terms in rows:
            for p,c in reduce.expand(perm,swaps):
                key,sign = reduce.canonical(target,p)
                if sign:
                    for rank,x in terms:
                        weights[target,key][rank] += Q(x*sign*mult,GRAPHS[i]['aut'])*c
    small = {key:compact(row) for key,row in weights.items() if any(row.values())}
    if archive:
        text = archive.read_bytes()
        require(sha256(text).hexdigest()==read('../bubbles/reduction.json')['remaining_stream_sha256'],
                'Full reduced stream')
        previous = {(i,tuple(p)):{k:Q(v) for k,v in r}
                    for i,p,r in map(json.loads,text.splitlines()) if i in IDS}
        require(previous==small,'Terms changed')
    return small,before


def invariant(perm,a,b):
    x,y,z,w = [P[t] for t in perm]
    return cross(x,y)**(6-a-b)*cross(w,z)**a*cross(x,z)**b


def vectors(single,mixed):
    for i in range(11,55):
        row = single[str(i)]
        for perm in PERMS:
            pair = tuple(sum(invariant(perm,a,b)*Q(t[j]) for a,b,*t in row['polynomial'])
                         for j in range(2))
            require(list(map(str,pair))==row['values'][''.join(map(str,perm))],'Homogeneous value')
            yield (i,perm),pair
    for base in BASES:
        data = mixed[str(base)]
        for which in range(3):
            matrix = [tuple(map(Q,r[which+1])) for r in data['rows']]
            for perm in PERMS:
                terms = [invariant(perm,a,b) for a,b in data['basis']]
                yield (base+which,perm),tuple(sum(c*v for c,v in zip(terms,row) if c) for row in matrix)


def total(values,weights):
    out = Counter()
    for key,terms in weights.items():
        i,perm = key
        base = 0 if i<55 else max(g for g in BASES if g<=i)
        for slot,v in enumerate(values[key]):
            if v:
                for k,w in terms.items():
                    out[base,slot,k] += v*w
    return out


def verify(stream):
    single = read('single.json') | read('single_mixed.json')
    mixed = read('two.json')
    require(set(map(int,single))==set(range(11,55)),'Single census')
    values = dict(vectors(single,mixed))
    full = {(i,p):w for i in IDS for p,w in color_weights(i).items()}
    require(len(values)==1272 and values.keys()==full.keys(),'Original placements')
    checks = Counter()
    for (i,p),row in values.items():
        stage = 'single' if i<55 else 'double'
        require(row==values[i,tuple(1-j if j<2 else j for j in p)],'Exchange of components')
        for action,sign in reduce.actions(i):
            q = tuple(p[action.index(j)] for j in range(4))
            require(all(a==sign*b for a,b in zip(row,values[i,q],strict=True)),'Signed automorphism')
            checks[stage] += 1
    reduced,before = representatives(stream)
    direct = total(values,full)
    require(compact(direct)==compact(total(values,reduced)),'Rank channels after exchange')
    for base in BASES:
        for slot,row in enumerate(mixed[str(base)]['rows']):
            require([str(direct[base,slot,k]) for k in RANKS]==row[-1],'Mixed channel')
    plain = {str(k):[str(direct[0,j,k]) for j in range(2)] for k in RANKS}
    prior = read('../k4/verified.json')['checkpoint']
    known = {k:[str(Q(a)+Q(b)/64) for a,b in zip(prior[KEY][k],vals,strict=True)]
             for k,vals in plain.items()}
    after = Counter('single' if i<55 else 'double' for i,p in reduced)
    ids = {i for i,p in reduced}
    require(sum(before.values())==247 and after=={'single':164,'double':8}
            and len(ids)==25 and {i for i in ids if i>=55}==set(BASES),'Representative counts')
    old = prior['remaining_after_exchange']
    return dict(assignments=len(values),original_representatives=dict(before),
                signed_automorphisms=dict(checks),surviving=dict(after),
                single_before_divisor=plain,finite_channels=known,
                mixed_powers={k:len(v['rows']) for k,v in mixed.items()},
                mixed_multiplier='1/(64*pi)',pending_finite_evaluations=dict(
                    graphs=old['graphs']-len(ids)+3,
                    representatives=old['representatives']-after['single']),
                outside_six_vertex_formulas=dict(graphs=old['graphs']-len(ids),
                    representatives=old['representatives']-len(reduced)),full_i6_computed=False)


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    parser.add_argument('--stream',type=Path)
    args = parser.parse_args()
    result = verify(args.stream)
    text = json.dumps(result,indent=2)+'\n'
    if args.write:
        (HERE/'assembly.json').write_text(text)
    else:
        require(text==(HERE/'assembly.json').read_text(),'Six-vertex assembly')
    print(text,end='')
