"""Exceptional neutral rank tests with the full fourth-order operator."""
from functools import cache
from itertools import combinations, permutations
from pathlib import Path
from math import prod
import json
from derivatives import (R, ONE, ZERO, t, QQ, ring, letters, q0, q2, G, X, Y,
                         odd, perm, append, accumulate, lin, rising, jet, starting_pair)


# Canonical orientation has phi at the tail and psi at the head on each
# consecutive path edge. Its reflection accounts for the divisor two.
@cache
def spoke_terms(ds):
    mon = aa**2 * bb**2 * prod(y**d for y,d in zip(flow,ds))
    out = {}
    for powers,c in mon.items():
        i,j = powers[:2]
        for k in range(1,4):
            m,n = powers[2*k:2*k+2]
            c *= QQ(4-k+1,4-k+1+2*m)*rising(QQ(3,2),n)/rising(QQ(k+3,2),n)
        m,n = powers[-2:]
        c *= QQ.one*rising(QQ(1,2),m)*rising(2,n)/rising(QQ(7,2),m+n)
        out[i,j] = out.get((i,j),QQ.zero)+c/180
    return {k:R(int(c.numerator))/int(c.denominator) for k,c in out.items() if c}


def currents():
    P,a,b,u,r,v,s,w,h,U,T = ring('a,b,u,r,v,s,w,h,U,T',QQ)
    # At the rightmost cut, positive path current runs towards vertex 4.
    g = u*v*w*U*a-T*b
    f = u*v*w*h*a+(1-h)*g
    e = u*v*s*a+(1-s)*f
    d = u*r*a+(1-r)*e
    return a,b,(a-d,d-e,e-f,f-g,g+b)


aa,bb,flow = currents()


def cycle():
    data = json.loads((Path(__file__).resolve().parents[2] /
                       "taxonomy/higher-order-completion/tadpole_moments.json").read_text())
    spokes = [i for i,edge in enumerate(data["edges"]) if edge[1]==5]
    assert len(spokes)==4 and data["complete"]
    for sign,number in ((1,12),(-1,14)):
        order = [2*i+1 if j==5 else 2*(i if sign*(j-i)%5==4 else j)
                 for i,j in data["edges"]] + [1]
        assert sum(i>j for i,j in combinations(order,2))==number
    values = {}
    for row in data["moments"]:
        if set(row["edges"])<=set(spokes):
            counts = tuple(row["edges"].count(i) for i in spokes)
            num,den = map(int,row["value"]["sqrtpi^4"].split("/"))
            values[counts] = R(num)/den
    assert len(values)==15
    return values


TAD = cycle()


@cache
def fourth(w):
    out = {}
    Bslots = [i for i,L in enumerate(w) if L[0]=='B']
    for ij in permutations(Bslots,4):
        powers = tuple(w[i][2] for i in ij)
        if sum(powers)>2:
            # Higher moments occur only in anticommutator checks.
            # The omitted terms are constant B-derivatives times a ghost.
            assert sum(odd(L) for L in w)<2
            continue
        rest = tuple(L for i,L in enumerate(w) if i not in ij)
        append(out,(G(4+sum(powers)),)+rest,TAD[powers]*(1+t**5))
    for mid in permutations(Bslots,3):
        free = [i for i in range(len(w)) if i not in mid]
        for a,b in permutations(free,2):
            left = a in Bslots
            right = b in Bslots
            for h in (0,1):
                if not left and w[a][0]!=X(h)[0]:
                    continue
                if not right and w[b][0]!=Y(h)[0]:
                    continue
                coeff = (ONE,t**5)[h]
                order = [2,int(left),4,3,6,5,8,7,9 if right else 10+b,1-int(left)]
                if not right:
                    order.append(9)
                order.extend(10+i for i,L in enumerate(w) if odd(L) and i!=b)
                coeff *= perm(order)
                indices = (a,)+mid+(b,)
                rest = tuple(L for i,L in enumerate(w) if i not in indices)
                for (x,y),c in spoke_terms(tuple(w[i][2] for i in indices)).items():
                    first = Y(h,x) if left else G(x)
                    last = X(h,y) if right else G(y)
                    append(out,(first,last)+rest,c*coeff)
    return out


@cache
def sixth(w):
    """Pure ghost target R=3, a=0, at J=8."""
    if sum(1 for L in w if L[0]=='B')!=5 or G(1) not in w:
        return {}
    p = [L for L in w if L[0][0]=='p']
    r = [L for L in w if L[0][0]=='s']
    if len(p)!=1 or len(r)!=1 or not p[0][2]+r[0][2]:
        return {}
    h = int(p[0][0][1])
    # Sorted root order c then phi,psi has the extra minus sign.
    value = (ONE,t**7)[h]*(r[0][2]-p[0][2])/1470
    return {(G(1),G(3),G(4)):value}


def nil(J):
    x,y=starting_pair()
    for _ in range(J-6):
        x,y=lin(jet,x),lin(jet,y)
    assert lin(fourth,x)=={m:(t**5-1)*p/225 for m,p in y.items()}
    counts = [0,0,0]
    for (r,k),words in sorted(letters(J).items()):
        if k<4 or r<1:
            continue
        for w in words:
            z = lin(q2,q2(w))
            accumulate(z,lin(q0,fourth(w)))
            accumulate(z,lin(fourth,q0(w)))
            assert not z,(w,z)
            counts[0]+=1
            if k==6 and r==1:
                z=lin(q2,fourth(w))
                accumulate(z,lin(fourth,q2(w)))
                y=lin(sixth,q0(w))
                counts[1]+=1
                if y: counts[2]+=1
                accumulate(z,y)
                assert not z,(w,z)
    return counts


def quotient_rank(columns,f):
    pivots = {}
    row_degree = {}
    for col in columns:
        for row in col:
            row_degree[row] = row_degree.get(row,0)+1
    for col in sorted(columns,key=len):
        w = {a:q for a,p in col.items() if (q:=p%f)}
        while w:
            r = min(w,key=lambda j:(row_degree[j],j))
            if r not in pivots:
                g,c,_=w[r].xgcd(f)
                assert g==1
                pivots[r] = {a:(c*p)%f for a,p in w.items()}
                break
            accumulate(w,pivots[r],-w[r])
            w = {a:q for a,p in w.items() if (q:=p%f)}
    return len(pivots)


def interval(J,case):
    f=R(list(map(int,case['factor'].split(','))))
    sec = letters(J)
    ranks = {}
    def block(a,b):
        if a<b:
            return 0
        key = f'{a},{b}'
        if key not in ranks:
            cols = []
            outputs = set()
            for k in range(b,a+1,2):
                outputs.update(sec.get((3,k),()))
                for w in sec.get((2,k),()):
                    col = dict(q0(w))
                    for step,op in enumerate((q2,fourth,sixth),1):
                        if k-b>=2*step:
                            col.update(op(w))
                    assert col.keys()<=outputs
                    cols.append(col)
            ranks[key] = quotient_rank(cols,f)
        return ranks[key]

    d4={}
    d6=0
    for a,b in ((4,0),(5,1),(6,2),(6,0)):
        n = block(a,b)-block(a,b+2)-block(a-2,b)+block(a-2,b+2)
        assert 0<=n<=case['high'].get(f'2,{a}',0)
        if a-b==4:
            d4[a]=n
        else:
            d6=n
            assert n+d4[a]<=case['high'].get(f'2,{a}',0)
    final=list(case['E3'])
    for i in (2,3):
        final[i]-=sum(d4.values())+d6
    m=final[2]-case['K'][2]
    assert case['defect_bounds'][0]<=m<=case['defect_bounds'][1]
    generic = case['factor']=='-2,1'
    assert d4=={4:int(generic),5:0,6:0} and d6==0
    return dict(factor=case['factor'],ranks=ranks,d4=d4,d6=d6,Einf=final,defect=m)


def replay(data):
    J=data['J']
    tests=nil(J)
    cases=[c for c in data['cases'] if c['factor'] not in ('generic','0,1')]
    control=next(c for c in data['cases'] if c['factor']=='generic')
    cases.append(dict(control,factor='-2,1'))
    return dict(J=J,nilpotency=tests,results=[interval(J,c) for c in cases])


if __name__=='__main__':
    p = Path(__file__).with_name('level_eight.json')
    print(json.dumps(dict(spin6_check=nil(6),spins=[replay(row) for row in json.loads(p.read_text())]),indent=2))
