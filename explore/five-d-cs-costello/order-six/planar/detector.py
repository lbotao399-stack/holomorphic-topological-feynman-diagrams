"""Exact anti-pair detector for the sixth leading rank. No period approximation."""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations
import json
import sys
from phase import load, sign, BASE

sys.path.insert(0,str(BASE/'bubbles'))
from reduce import actions

P=((1,0),(-1,0),(0,1),(0,-1))
ORD=((1,0),(0,1),(1,1),(-2,-2))
GRAPHS=load('census/graphs_10.json')
COLORS=load('census/six_loop_colors.json')
PERMS=list(permutations(range(4)))
G=(0,1,2,3)


def det(x,y):
    return x[0]*y[1]-x[1]*y[0]


def cyclic(w):
    i=w.index(0)
    return w[i:]+w[:i]


def source(k):
    a,b,c={1:(1,2,3),2:(2,3,1),3:(3,1,2)}[k]
    w=[0]*4
    w[a],w[b],w[c]=1,2,3
    return tuple(w)


def key(w):
    return w.index(w[0]^1)


def transport(k,perm):
    w=source(k)
    return key(tuple(w[perm.index(j)] for j in range(4)))


def assignments(i):
    weights=Counter()
    leading={}
    for t in COLORS[i]['bare']:
        if 6 in dict(t['rank_coefficients']):
            word,=t['trace']
            leading[tuple(word)]=dict(t['rank_coefficients'])[6]
    for p in PERMS:
        weights[key(p)]+=sign(p)*sum(v for w,v in leading.items()
                                   if cyclic(tuple(p[j] for j in w))==G)
    m=Counter({w[2]:v for w,v in leading.items()})
    for h,j,k in [(1,2,3),(2,3,1),(3,1,2)]:
        assert weights[h]==4*(m[j]-m[k])
    out=[]
    for k in (1,2,3):
        if not weights[k]:
            continue
        w=source(k)
        if any(len(s)==4 and w[s[1]-10]^w[s[2]-10]==1 for s in GRAPHS[i]['chains']):
            continue
        orbit=set()
        for perm,sgn in actions(i):
            j=transport(k,perm)
            assert weights[j]==sgn*weights[k]
            orbit.add(j)
        if k==min(orbit):
            out.append((w,Q(weights[k]*len(orbit),2*GRAPHS[i]['aut'])))
    return out


def lower():
    part=load('degree_4.json')['total']
    result=[]
    for t in (0,1):
        k2=-Q(3,20)
        k3=-Q(1,15)
        k4=Q(4216,212625)-Q(130727,92897280)*t
        k5=Q(53281,3402000)-Q(130727,92897280)*t
        factors={'4':k4,'3+1':-k3/4,'2+2':k2**2,'2+1+1':-k2/4,'1+1+1+1':Q(1,16)}
        theta=Q(0)
        for key0,v in part.items():
            for traces,d,(i,j,k),a,b in v['coefficients']:
                if traces==[[0,1,2,3]] and d==2 and i==0:
                    assert i+j+k==6
                    theta+=factors[key0]*Q(a,b)*(-1)**k
        terms=[]
        for i in range(4):
            v=sum(sign(w)*det(P[w[0]],P[w[1]])**i*det(P[w[2]],P[w[3]])**(6-i)
                  for w in PERMS if cyclic(w)==G)
            terms.append(Q(v,1+(i==3)))
        assert terms[0]==-2
        total=(theta-terms[1]*k5/4+terms[2]*k2*k4-terms[3]*k3**2/4)/2
        r,s=load('tensor/components.json')['rows'][6][0]
        assert total==-Q(r)-t*Q(s)
        result.append(total)
    return [result[0],result[1]-result[0],Q(0)]


def known():
    table={}
    mult=load('ladders/values.json')['graphs'][0]['geometric_multiplier']
    table[0]=[G,[[3,0,str(-Q(mult))]]]
    for path in ('k4/kernels','six-core/single','six-core/single_mixed'):
        for i,d in load(path+'.json').items():
            if int(i) in {4,25,35,41}:
                table[int(i)]=[G,d['polynomial']]
                assert all(evaluate(*table[int(i)],tuple(ORD[j] for j in w))[:2]==
                           list(map(Q,d['values'][''.join(map(str,w))])) for w in PERMS)
    for path in ('links/cuts','links/repeated','links/parallel'):
        archive=load(path+'.json')
        for i,d in archive['details'].items():
            if int(i) in {2261,2270,4084,4316}:
                table[int(i)]=[d['source_order'],d['polynomial']]
                assert all(evaluate(*table[int(i)],tuple(ORD[j] for j in w))==
                           list(map(Q,archive['original_geometric'][i][''.join(map(str,w))])) for w in PERMS)
    assert len(table)==9
    return table


def evaluate(order,rows,pts):
    a,b,c,d=[pts[j] for j in order]
    ans=[Q(0)]*3
    for i,j,*z in rows:
        assert i+j<=6
        mon=det(a,b)**(6-i-j)*det(d,c)**i*det(a,c)**j
        for l,v in enumerate(z):
            ans[l]+=Q(v)*mon
    return ans


def mixed(terms):
    # Return the coefficient of I(alpha)/pi, with 2 alpha in original order.
    data=load('six-core/two.json')['383']
    rows=[]
    for alpha,val,*other in data['rows']:
        row=[[i,j,v] for (i,j),v in zip([(2,0),(2,1),(2,2),(3,0),(3,1),(4,0)],val)]
        weight=sum(t*evaluate(G,row,[P[j] for j in w])[0] for w,t in terms)
        if weight:
            rows.append([alpha,str(weight)])
    return dict(edges=data['edges'],rows=rows)


def solve():
    H=lower()
    quad=load('planar/squares.json')
    squares=[sum(Q(row['total'][j])/2 for row in quad.values()) for j in range(2)]+[Q()]
    tables=known()
    bare={}
    pending=[]
    phases=load('planar/phase.json')
    for i in phases['planar_graphs']:
        terms=assignments(i)
        assert terms
        if i in tables:
            val=[Q()]*3
            for w,c in terms:
                for j,a in enumerate(evaluate(*tables[i],[P[k] for k in w])):
                    val[j]+=c*a
            bare[i]=val
        elif i==383:
            m=mixed(terms)
        else:
            for w,c in terms:
                pending.append([i,list(w),str(c)])
    assert len({r[0] for r in pending})==58
    finite=[sum(v) for v in zip(H,squares,*bare.values())]
    def rowvec(v):
        return list(map(str,v))
    return dict(trees_and_theta=rowvec(H),four_loop=rowvec(squares),
                solved_bare={i:rowvec(v) for i,v in bare.items()},finite=rowvec(finite),
                ordinary_graphs=58,ordinary_assignments=len(pending),
                ordinary_weight_mass=str(sum(abs(Q(c)) for i,p,c in pending)),
                residual=pending,mixed_count=len(m['rows']),mixed=m)


if __name__=='__main__':
    print(json.dumps(solve(),indent=2))
