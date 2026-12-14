"""All-rank antipodal equation from exact tree, theta and fourth-loop data."""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import permutations
from pathlib import Path
import json
import sys
from flint import fmpq_mat

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'planar'))
from phase import load,sign

D=(0,2,4,6)


def at(n,t):
    k2=-Q(3*n*n+10,20)
    k3=-Q(2*n*n+5,30)
    k4=Q(1,24)+n**2*(Q(1102559,5443200)-Q(35701,1935360)*t)+n**4*(Q(4216,212625)-Q(130727,92897280)*t)
    k5=Q(1,120)+n**2*(Q(64649,21288960)*t-Q(98477,3991680))+n**4*(Q(53281,3402000)-Q(130727,92897280)*t)
    a2=-Q(n*n,4)
    factors={'4':k4,'3+1':a2*k3,'2+2':k2*k2,'2+1+1':a2*k2,'1+1+1+1':a2**2}
    theta=Q()
    for name,terms in load('degree_4.json')['total'].items():
        for word,rank,(i,j,k),num,den in terms['coefficients']:
            if i==0 and word==[[0,1,2,3]]:
                theta+=Q(num,den)*Q(n)**rank*(-1)**k*factors[name]
    P=((1,0),(-1,0),(0,1),(0,-1))
    def bracket(i,j):
        (x,y),(z,w)=P[i],P[j]
        return x*w-y*z
    trees=[]
    for i in range(4):
        val=Q()
        for p in permutations(range(4)):
            if p[p.index(0):]+p[:p.index(0)]==(0,1,2,3):
                val+=Q(sign(p),1+(i==3))*bracket(*p[:2])**i*bracket(*p[2:])**(6-i)
        trees.append(val)
    assert trees[0]==-2
    return (theta+trees[1]*a2*k5+trees[2]*k2*k4+trees[3]*a2*k3*k3)/2


def lower():
    points=range(4,8)
    mat=fmpq_mat([[n**j for j in D] for n in points])
    src=fmpq_mat([[str(at(n,t)) for t in (0,1)] for n in points])
    coeff=mat.inv()*src
    ans={}
    for i,j in enumerate(D):
        x,y=[Q(str(coeff[i,k])) for k in range(2)]
        r,s=map(Q,load('tensor/components.json')['rows'][j][0])
        assert x+r==(-Q(1,720) if not j else 0) and y-x==-s
        ans[j]=[x,y-x,Q(0)]
    return ans


def fourth():
    rows=list(map(json.loads,(HERE/'quadratic_all.jsonl').read_text().splitlines()))
    assert len(rows)==50
    previous=load('planar/squares.json')
    total=Counter()
    hist=Counter()
    for i,r in enumerate(rows):
        assert i==r['graph'] and r['placements']==55
        assert r['combined']['6']==previous.get(str(i),{'total':['0','0']})['total']
        by=Counter()
        for t in r['sectors']:
            h=t['rank']
            for k,value in enumerate(t['normalized']):
                v=Q(value)
                if t['kind']=='square':
                    by[h,k]-=v/2
                    by[h+2,k]-=3*v/20
                else:
                    assert t['kind']=='pair'
                    by[h+2,k]-=v/4
            hist['scalar_orbits']+=t['terms']
        hist['point_checks']+=len(r['mode_checks'])
        for j in D:
            for k in (0,1):
                assert by[j,k]==Q(r['combined'][str(j)][k])
                total[j,k]+=Q(by[j,k],2)
    return {j:[total[j,k] for k in range(3)] for j in D},dict(hist)


def subtract(v,j):
    return v.get(j,0)-(Q(4,3)*v.get(0,0) if j==2 else 0)


def reduce_modes(arc):
    stream=(HERE/'pending.jsonl').read_bytes()
    assert sha256(stream).hexdigest()==arc['ordinary_sha256']
    pending=list(map(json.loads,stream.splitlines()))
    allrows=pending+arc['mixed_modes']
    ratios=Counter()
    direct=[]
    for i,p,w in allrows:
        v={j:Q(t) for j,t in w}
        direct.append(v)
        if v.get(0):
            ratios[tuple(v.get(j,0)/v[0] for j in D[1:])]+=1
    ((top,n),(_,n2))=ratios.most_common(2)
    assert top==(Q(4,3),0,0) and n>n2
    compressed=[]
    by=Counter()
    graph_ids=set()
    for (i,p,w),v in zip(allrows,direct,strict=True):
        q=[[j,str(subtract(v,j))] for j in D[1:] if subtract(v,j)]
        if q:
            compressed.append([i,p,q])
            for j,x in q:
                by[j]+=1
            graph_ids.add(i)
    assert len(compressed)+n==len(allrows)
    output=''.join(json.dumps(row,separators=(',',':'))+'\n' for row in compressed)
    if '--write' in sys.argv:
        (HERE/'short.jsonl').write_text(output)
    else:
        assert (HERE/'short.jsonl').read_text()==output
    return dict(full_modes=len(direct),max_repetitions=n,second_largest=n2,
                proportional_vector=['1',*map(str,top)],short_modes=len(compressed),
                short_graphs=len(graph_ids),short_by_rank=dict(by),
                short_sha256=sha256(output.encode()).hexdigest())


def rational_interval(row):
    def atan(k,count):
        return sum(Q((-1)**j,(2*j+1)*k**(2*j+1)) for j in range(count))
    a,b=[(16*atan(5,count)-4*atan(239,count+1))**2 for count in (20,21)]
    assert 9<a<b<10
    x,y=[sum(min(v*a**i,v*b**i) if j==0 else max(v*a**i,v*b**i) for i,v in enumerate(row))
         for j in (0,1)]
    val=x*10**18
    k=val.numerator//val.denominator
    assert k<x*10**18<=y*10**18<k+1
    return [k,k+1]


def total():
    arc=load('paired/contacts.json')
    terms=lower()
    quadratics,stats=fourth()
    sums={j:[sum(row) for row in zip(terms[j],quadratics[j],map(Q,arc['solved_bare'][str(j)]),strict=True)] for j in D}
    assert list(map(str,sums[6]))==load('planar/detector.json')['finite']
    rest=[-x for x in sums[0]]
    rest[0]-=Q(1,720)
    short={j:sums[j] for j in D[1:]}
    short[2]=[x+Q(4,3)*y for x,y in zip(sums[2],rest)]
    def show(table):
        return {j:list(map(str,row)) for j,row in table.items()}
    return dict(tree_theta=show(terms),four_loop=show(quadratics),checks=stats,
                finite=show(sums),pending_constant=list(map(str,rest)),
                pending_constant_times_10_18=rational_interval(rest),
                short_finite=show(short),reduction=reduce_modes(arc))


if __name__=='__main__':
    print(json.dumps(total(),indent=2))
