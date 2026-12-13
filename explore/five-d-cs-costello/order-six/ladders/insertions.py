"""All finite original holomorphic-current words on the three nested ladders."""
from argparse import ArgumentParser
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import prod
from pathlib import Path
import json

from flint import fmpq, fmpq_mpoly_ctx
from calculate import GRAPHS, HERE, POINTS, chart, cross, vcore

CTX = fmpq_mpoly_ctx.get(['a','b']+[f'{name}{j}' for j in range(2)
                                    for name in ('x','s','y','t','v','u','m','n')])
VARIABLES = CTX.gens()
CORES = json.loads(GRAPHS.read_text())[:3]
BARE = json.loads((HERE/'values.json').read_text())['graphs']


def fraction(q):
    return F(int(q.numerator),int(q.denominator))


def add(p,q):
    return tuple(a+b for a,b in zip(p,q))


def scale(k,p):
    return tuple(k*a for a in p)


def currents(index,sources):
    if type(index) is not int or index not in (0,1,2):
        raise ValueError('expected an original ladder index')
    if (len(sources)!=4 or any(len(p)!=2 for p in sources)
            or any(type(c) not in (int,F) for p in sources for c in p)
            or tuple(map(sum,zip(*sources)))!=(0,0)):
        raise ValueError('expected four balanced rational momentum pairs')
    sources = [tuple(CTX.constant(fmpq(c.numerator,c.denominator)) for c in p) for p in sources]
    chains = CORES[index]['chains']
    edges = [pair for chain in chains for pair in zip(chain,chain[1:])]
    oriented = {}
    zero = (CTX.constant(0),)*2
    arms = []
    total = zero
    for i,path in enumerate(((2,8,0,9,1,7),(2,6,4,5,3,7))):
        x,s,y,t,v,u,m,n = VARIABLES[2+8*i:10+8*i]
        p,q = sources[2*i:2*i+2]
        P = add(p,q)
        M = add(scale(m,p),scale(n,q))
        O = add(scale(x,M),scale(s,P))
        R = add(scale(y,O),scale(t,P))
        total = add(total,R)
        arms.append((path,P,M,O,R,v,u,m,p))
    oriented[2,7] = scale(1-VARIABLES[0]-VARIABLES[1],total)
    for i,(path,P,M,O,R,v,u,m,p) in enumerate(arms):
        arm = scale(VARIABLES[i],total)
        Y = add(arm,scale(-1,R))
        W = scale(v,add(Y,O))
        compound = add(Y,scale(-1,W))
        sub = [ch for ch in chains if (ch[0],ch[-1])==path[2:4]]
        first_offset = zero if len(sub[0])==2 else scale(m,p)
        Z = add(scale(u,add(compound,M)),scale(-1,first_offset))
        oriented[path[0],path[1]] = Y
        oriented[path[1],path[-2]] = W
        oriented[path[1],path[2]] = compound
        oriented[path[3],path[4]] = add(compound,P)
        oriented[path[-2],path[-1]] = add(Y,P)
        for ch,current in zip(sub,(Z,add(compound,scale(-1,Z)))):
            for a,b in zip(ch,ch[1:]):
                oriented[a,b] = current
                if b>=10:
                    current = add(current,sources[b-10])
    result = [oriented[a,b] if (a,b) in oriented else scale(-1,oriented[b,a]) for a,b in edges]
    balance = [zero]*14
    for (a,b),current in zip(edges,result):
        balance[a] = add(balance[a],current)
        balance[b] = add(balance[b],scale(-1,current))
    assert balance == [zero]*10+sources
    return result


@cache
def rising(q,n):
    return prod((q+i for i in range(n)),start=F(1))


def tail(i,j):
    return F(2,(j+1)*(j+2)*(j+3)*(i+j+4))


@cache
def moment(index,powers):
    a,b = powers[:2]
    value = rising(F(3,2),a)*rising(F(3,2),b)/rising(F(11,2),a+b)
    for i,shape in enumerate(BARE[index]['shapes']):
        x,s,y,t,v,u,m,n = powers[2+8*i:10+8*i]
        value *= rising(F(5,2),x)*rising(1,s)/rising(F(9,2),x+s)
        value *= F(rising(2,y)*rising(1,t),rising(4,y+t))
        value *= F(5,5+2*v)
        value *= rising(F(5 if shape==[1,3] else 3,2),u)/rising(3,u)
        value *= 12*tail(m,n) if shape==[1,3] else 6*(tail(m,n)+tail(n,m))
    return value


def integrate(index,sources,word=()):
    """Return the signed geometric integral divided by pi^3, before colors."""
    fields = currents(index,sources)
    polynomial = CTX.constant(1)
    for edge,coordinate in word:
        if type(edge) is not int or not 0<=edge<19 or type(coordinate) is not int or coordinate not in (0,1):
            raise ValueError('invalid original current index')
        polynomial *= fields[edge][coordinate]
    return expectation(index,sources,polynomial)


def expectation(index,sources,polynomial):
    weight = F(BARE[index]['geometric_multiplier'])*cross(*sources[:2])**3*cross(*sources[2:])**3
    return weight*sum(fraction(v)*moment(index,tuple(map(int,p))) for p,v in polynomial.to_dict().items())


def calculate():
    result = []
    for index in range(3):
        for coords,sources in POINTS:
            fields = currents(index,sources)
            values = [fmpq(i,j) for i,j in coords]
            edges,times,_ = chart(CORES[index]['chains'],[F(i,j) for i,j in coords])
            net = vcore.Net(14,edges)
            wanted = net.currents(times,[(0,0)]*10+list(sources[:3]))
            assert [[fraction(p(*values)) for p in f] for f in fields] == wanted
            bare = integrate(index,sources)
            assert bare and moment(index,(0,)*18)==1
            first = [[expectation(index,sources,p) for p in f] for f in fields]
            for i,k in product(range(14),range(2)):
                actual = sum(x[k]*((a==i)-(b==i)) for x,(a,b) in zip(first,edges))
                assert actual == (sources[i-10][k]*bare if i>=10 else 0)
            repeated = integrate(index,sources,[(0,0),(0,0),(12,1)])
            result.append(dict(graph=index,sources=sources,bare=str(bare),
                               first=[[str(v) for v in row] for row in first],
                               repeated_0_0_12=str(repeated)))
    return result


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    result = calculate()
    output = json.dumps(result,indent=2,sort_keys=True)+'\n'
    target = HERE/'insertions.json'
    if args.write:
        target.write_text(output)
    else:
        assert target.read_text()==output
    print('PASS',len(result)*38,'original Kirchhoff coordinates and integrated currents')
    print('PASS',len(result)*28,'integrated conservation equations')
    print('Repeated words', [row['repeated_0_0_12'] for row in result])
