"""Original rational densities and colour weights for the twelve six-loop K4 contacts.

The two entries returned by original are the numerator and the determinant
under its square root, after the absolute projective Jacobian. The common
six-loop heat factor is (epsilon*pi*nu)^3/pi^3, as for the nested ladders.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT/'explore/ht-families/verify'))
import vcore

IDS = (*range(3,11), *range(55,59))
GRAPHS = json.loads((HERE.parent/'census/graphs_10.json').read_text())
P = ((1,0),(0,1),(1,1),(-2,-2))
EXAMPLES = (
    ((2,3,5,7,11,1), ((F(1,3),F(1,5),F(1,4)),(F(2,5),F(1,3),F(3,7)),
                      (F(1,4),F(1,6),F(2,3))),
     (F(4,5),F(2,5),F(3,4),F(1,3)), ((1,0),(1,1),(0,1),(-2,-2))),
    ((F(1,2),F(2,3),F(3,4),F(4,5),F(5,6),1),
     ((F(1,5),F(1,6),F(2,7)),(F(1,3),F(1,7),F(2,9)),(F(2,7),F(1,5),F(1,3))),
     (F(3,5),F(1,3),F(4,7),F(1,7)), ((2,1),(1,-1),(-1,3),(-2,-3)))
)


def require(test, label):
    if not test:
        raise ArithmeticError(label)


def parity(values):
    return (-1)**sum(x > y for x,y in combinations(values,2))


def chart(index, times, arms, tails):
    """Map K4 parameters to original ordered segments, absolute Jacobian and loop factor."""
    if index not in IDS or len(times)!=6 or times[-1]!=1 or len(arms)!=3 or len(tails)!=4:
        raise ValueError('Expected a K4 index, six resistances ending at one, three triples and four tails.')
    chains = GRAPHS[index]['chains']
    vertices = (3,4,5,6) if index<11 else (2,5,6,7)
    lengths = {}
    volume = metric = 1

    def add(a,b,r):
        require(frozenset((a,b)) not in lengths, 'Repeated segment')
        lengths[frozenset((a,b))] = r

    def split(ch,r):
        nonlocal volume
        f = [1]+[tails[v-10] for v in ch[1:-1]]+[0]
        volume *= r**(len(ch)-2)
        for j,(a,b) in enumerate(zip(ch,ch[1:])):
            add(a,b,r*(f[j]-f[j+1]))

    def arm(r, levels, params):
        nonlocal volume,metric
        for i,((a,b,c,d),(x,s,u)) in enumerate(zip(levels,params,strict=True)):
            add(a,b,r*(1-x-s))
            add(c,d,r*s)
            middle = x*r
            volume *= r**2*middle/(u**2*(1-u)**2)
            metric *= middle/(u*(1-u))
            if i+1<len(levels):
                add(b,c,middle/u)
                r = middle/(1-u)
            else:
                pair = [ch for ch in chains if (ch[0],ch[-1])==(b,c)]
                require([len(ch) for ch in pair] in ([2,4],[3,3]),'Unexpected innermost pair')
                split(pair[0],middle/u)
                split(pair[1],middle/(1-u))

    for edge,r in zip(combinations(vertices,2),times,strict=True):
        if edge == (3,6):
            arm(r, ((6,2,7,3),(2,8,1,7),(8,0,9,1)), arms)
        elif edge == (2,7):
            arm(r, ((2,8,1,7),(8,0,9,1)), arms[:2])
        elif index>=55 and edge == (5,6):
            arm(r, ((6,3,4,5),), arms[2:])
        else:
            ch, = [ch for ch in chains if (ch[0],ch[-1])==edge]
            split(ch,r)
    edges = [(a,b) for ch in chains for a,b in zip(ch,ch[1:])]
    require(len(edges)==len(lengths)==19, 'Incomplete chart')
    return edges,[lengths[frozenset(e)] for e in edges],volume,metric


@lru_cache(None)
def net_and_cycles(edges, vertices):
    net = vcore.Net(vertices,edges)
    return net,net.cycle_basis()


def cycle_sign(index,edges):
    """Change from a positive integral cycle basis to the three arm and three chord currents."""
    def start(a,b):
        chain = next(ch for ch in GRAPHS[index]['chains'] if (ch[0],ch[-1])==(a,b))
        return chain[0],chain[1]
    if index<11:
        oriented = [(2,7),(8,1),start(0,9),start(4,5),start(4,6),start(5,6)]
    else:
        oriented = [(8,1),start(0,9),start(3,4),(6,3),(5,7),(6,7)]
    _,cycles = net_and_cycles(tuple(edges),14)
    slots = [[row[edges.index((a,b))] if (a,b) in edges else -row[edges.index((b,a))]
              for a,b in oriented] for row in cycles]
    value = int(vcore.det_fr(slots))
    require(abs(value)==1,'Selected cycle coordinates')
    return value


def determinant(cycles,t):
    return vcore.det_fr([[sum(a*b*x for a,b,x in zip(left,right,t))
                          for left in cycles] for right in cycles])


def density(edges,t,sources,omit=18):
    """Original signed coefficient on a time facet, with only the square root of U omitted."""
    net,C = net_and_cycles(tuple(edges),14)
    currents = net.currents(t,[(0,0)]*10+list(sources[:3]))
    keep = [e for e in range(19) if e!=omit]
    psi = [[C[i][e]*currents[e][a] for e in keep] for a in range(2) for i in range(6)]
    # Eliminate the twelve one-forms, preserving the signed leading minor.
    scale = F((-1)**omit,t[omit])
    pivots = []
    for j in range(18):
        k = len(pivots)
        i = next((i for i in range(k,12) if psi[i][j]), None)
        if i is None:
            continue
        if i!=k:
            psi[i],psi[k] = psi[k],psi[i]
            scale *= -1
        pivots.append(j)
        p = psi[k][j]
        scale *= p
        psi[k] = [v/p for v in psi[k]]
        for l,row in enumerate(psi):
            if l!=k and row[j]:
                psi[l] = [x-row[j]*y for x,y in zip(row,psi[k])]
    if len(pivots)<12:
        return F(0),determinant(C,t)
    free = [j for j in range(18) if j not in pivots]
    scale *= parity(pivots+free)
    dts = [{} for _ in edges]
    for i,j in enumerate(pivots):
        dts[keep[j]] = vcore.oneform([-psi[i][u] for u in free])
    for i,j in enumerate(free):
        dts[keep[j]] = {1<<i:F(1)}
    pf,U,_ = vcore.rho_forms(C,t,dts)
    return scale*pf.get(63,F(0))/U**2,U


def original(index, times, arms, tails, sources, *, omit=18):
    """The density is c/sqrt(U). The order of the triples is outer to inner."""
    times = tuple(map(F,times))
    sources = tuple(tuple(map(F,p)) for p in sources)
    if len(sources)!=4 or any(len(p)!=2 for p in sources) or any(map(sum,zip(*sources))):
        raise ValueError('Expected four balanced pairs in the order of vertices 10 to 13.')
    if min(times)<=0 or not 0<=omit<19:
        raise ValueError('Invalid time or gauge slot.')
    edges,t,volume,metric = chart(index,times,[tuple(map(F,a)) for a in arms],tuple(map(F,tails)))
    if min(t)<=0 or volume<=0:
        raise ValueError('Outside the positive chart.')
    c,U = density(edges,t,sources,omit)
    _,core = net_and_cycles(tuple(combinations(range(4),2)),4)
    require(U==metric*determinant(core,times),'Completed-square determinant')
    return c*volume,U


@lru_cache(None)
def colors():
    return json.loads((HERE.parent/'census/six_loop_colors.json').read_text())


def color_weights(index):
    """All 24 alternated defining-trace weights, including 1/Aut, before the divisor 64."""
    tensor = colors()[index]
    require(tensor['graph']==index,'Graph order in six-loop colour archive')
    result = {}
    for perm in permutations(range(4)):
        weights = Counter()
        for term in tensor['bare']:
            if all((perm[i]+1)%4==perm[j] for word in term['trace']
                   for i,j in zip(word,word[1:]+word[:1])):
                for degree,value in term['rank_coefficients']:
                    weights[degree] += value
        result[perm] = {d:F(parity(perm)*v,GRAPHS[index]['aut']) for d,v in weights.items() if v}
    return result


def reduced_weights():
    """Recover just the tetrahedral requests from the original orientation audit."""
    from collections import defaultdict
    sys.path.insert(0,str(HERE.parent/'bubbles'))
    import reduce
    pairs = json.loads((HERE.parent/'bubbles/reduction.json').read_text())['replacements']
    require(all((i in IDS)==(j in IDS) for i,j,_ in pairs), 'A replacement crosses terminal classes')
    outputs = defaultdict(Counter)
    counts = {}
    for i in IDS:
        rows = reduce.old.representatives(GRAPHS[i],colors()[i]['bare'])[2]
        counts[i] = len(rows)
        target,exchange = reduce.moves(i)
        if exchange:
            require([i,target,list(map(list,exchange))] in pairs,'Unrecorded exchange')
        for p,n,terms in rows:
            for q,factor in reduce.expand(p,exchange):
                key,sign = reduce.canonical(target,q)
                if sign:
                    for degree,c in terms:
                        outputs[target,key][degree] += sign*factor*n*c/GRAPHS[i]['aut']
    result = {key:{d:c for d,c in val.items() if c} for key,val in outputs.items() if any(val.values())}
    require(list(counts.values())==[10,5,5,2,4,2,2,2,2,2,2,2],'Original representative count')
    require(Counter(i for i,p in result)=={3:10,4:5,5:5,6:2,55:2},'Reduced representative count')
    return result


def verify_colors():
    """Check the trace rule by ordinary rank-four matrix multiplication."""
    import numpy as np
    units = np.zeros((4,4,4),dtype=int)
    for i in range(4):
        units[i,i,(i+1)%4] = 1
    for index in IDS:
        for p,expected in color_weights(index).items():
            result = Counter()
            for term in colors()[index]['bare']:
                factor = parity(p)
                for word in term['trace']:
                    matrix = np.eye(4,dtype=int)
                    for slot in word:
                        matrix = matrix @ units[p[slot]]
                    factor *= int(np.trace(matrix))
                for degree,c in term['rank_coefficients']:
                    result[degree] += F(c*factor,GRAPHS[index]['aut'])
            require({k:v for k,v in result.items() if v}==expected, 'Defining matrix units')
    require(3*19*18//2%2 == 6*5//2%2 == 1 and (91+78+65)%2==0 and 8**6==64**3, 'Heat and Wick signs')


def verify():
    import sympy as sp
    params = sp.symbols('x0:18')
    arms = [params[i:i+3] for i in (5,8,11)]
    values = {}
    signs = {}
    for i in IDS:
        edges,lengths,_,_ = chart(i,params[:5]+(sp.Integer(1),),arms,params[-4:])
        signs[i] = cycle_sign(i,edges)
        col = sp.Matrix(lengths)
        augmented = col.row_join(col.jacobian(params))
        values[i] = []
        for times,triples,tails,sources in EXAMPLES:
            t = tuple(map(F,times))
            point = t[:5]+sum(triples,())+tails
            J = augmented.subs(dict(zip(params,point)))
            explicit = F(J.det(method='domain-ge'))
            _,_,volume,_ = chart(i,t,triples,tails)
            require(volume==signs[i]*explicit and volume>0,'Signed projective Jacobian')
            c,U = original(i,t,triples,tails,sources)
            require(c and U>0,'Nonsingular sample')
            require((c,U)==original(i,t,triples,tails,sources,omit=0),'Gauge independence')
            values[i].append((c,U))
    for j,(_,arms,_,_) in enumerate(EXAMPLES):
        for i,k,position in [(3,7,2),(4,8,2),(5,9,2),(6,10,2),(55,56,2),
                             (55,57,1),(56,58,1),(57,58,2)]:
            c,U = values[i][j]
            u = arms[position][-1]
            require(values[k][j]==(-c*(1-u)/u,U),'Split-pair factor')
    verify_colors()
    reduced = reduced_weights()
    return dict(cycle_and_chart_signs=signs, samples={i:[[str(c),str(U)] for c,U in rows] for i,rows in values.items()},
                jacobians=24, time_facets=48, split_shares=16, color_checks=288,
                original_representatives=40, after_exchange=len(reduced))


if __name__=='__main__':
    print(json.dumps(verify(),indent=2))
