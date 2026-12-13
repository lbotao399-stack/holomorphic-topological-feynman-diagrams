"""Independent six-loop tensor reconstruction and Gaussian witness."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from itertools import combinations,permutations
from math import comb
from pathlib import Path
import json
import sys
from flint import fmpz_mat,nmod_mat

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'explore/five-d-cs-costello/order-six'
sys.path.insert(0,str(ROOT/'code'))
from htk.graph import Graph

def read(s):
    return json.loads((BASE/s).read_text())

DATA=read('tensor/components.json')
MOD=1_000_003


def sign(p):
    return (-1)**sum(x>y for j,x in enumerate(p) for y in p[j+1:])


def partner(i,j):
    return i+j if not i*j else 6-i-j


def vector(table,shift):
    out=defaultdict(Counter)
    for r in table:
        word=r['trace']
        if len(word)==1:
            a,b,c,d=word[0]
            assert a==0
            k=c if b<d else -c
        else:
            assert len(word)==2
            k=word[0][1]
        for d,n in r['rank_coefficients']:
            for h,m in shift:
                assert 0<=d+h<=6 and (d+h)%2==len(word)-1
                out[k][d+h]+=n*m
    rows=[]
    for k in (1,2,3):
        assert all(out[k][d]==out[-k][d] for d in range(0,7,2))
        rows.append([out[k][d] for d in range(7)])
    total=[sum(v) for v in zip(*rows)]
    assert total[0]==0 and total[1]==6*total[2]
    assert len({r[0]+r[1] for r in rows})==1
    return rows


def dimensions(tables):
    sums=[[sum(v) for v in zip(*rows)] for rows in tables]
    diffs=[[a-b for a,b in zip(u,v)] for rows in tables for u,v in combinations(rows,2)]
    return [len(tables), fmpz_mat(sums).rank(),fmpz_mat(diffs).rank()]


def pairs(t):
    if not t:
        yield ()
    for j in range(1,len(t)):
        for s in pairs(t[1:j]+t[j+1:]):
            yield ((t[0],t[j]),)+s


PAIRS=list(pairs(tuple(range(6))))
PERMS=[(sign(t),[6*i+j for i,j in enumerate(t)]) for t in permutations(range(6))]


def wick(B,C,W,Linv):
    # Collapse the 12 holomorphic rows by a complementary basis.
    _,rank=W.rref()
    if rank!=12:
        return 0
    V,_=W.rref()
    piv=[next(i for i,c in enumerate(row) if c) for row in V.tolist()]
    free=[i for i in range(18) if i not in piv]
    A=[list(map(int,row)) for row in W.tolist()]
    factor=sign(piv+free)*int(nmod_mat([[r[k] for k in piv] for r in A],MOD).det())
    Z=[[0]*6 for _ in range(19)]
    for j,e in enumerate(free):
        Z[e][j]=1
        for i,k in enumerate(piv):
            Z[k][j]=-int(V[i,e])
    rows=nmod_mat([[int(C[i,e])*Z[e][j] for e in range(19)] for i in range(6) for j in range(6)],MOD)
    # The real one-forms are paired through grounded potential covariance.
    mapped=rows*B
    gram=[[int(v) for v in row] for row in (mapped*Linv*mapped.transpose()).tolist()]
    val=0
    for s,t in PERMS:
        term=0
        for ((a,b),(c,d),(e,f)) in PAIRS:
            term+=gram[t[a]][t[b]]*gram[t[c]][t[d]]*gram[t[e]][t[f]]
        val+=s*term
    return factor*val%MOD


def witness(raw):
    graphs=read('census/graphs_10.json')
    cert=read('tensor/rank.json')['witness']
    table=[]
    for idx in cert['graphs']:
        edges=[e for c in graphs[idx]['chains'] for e in zip(c,c[1:])]
        gr=Graph(14,edges)
        B=nmod_mat(gr.incidence(),MOD)
        C=nmod_mat(gr.cycle_matrix(),MOD)
        M=B.transpose()*B
        det=int(M.det())
        assert det
        inv=M.inv()
        response=B*inv
        row=[0]*42
        for k in (1,2):
            inputs=[(1,0),(0,1),(k,k*k+1),(-1-k,-k*k-2)]
            for w in permutations(range(4)):
                currents=response*nmod_mat([[0,0]]*10+[list(inputs[i]) for i in w[:3]],MOD)
                W=nmod_mat([[int(C[i,e])*int(currents[e,j]) for e in range(18)]
                             for j in range(2) for i in range(6)],MOD)
                value=wick(B,C,W,inv)*sign(w)*pow(8*det**2,-1,MOD)%MOD
                for i,colors in enumerate(raw[idx],1):
                    m=partner(w[0],w[i])
                    for p,c in enumerate(colors):
                        row[(k-1)*21+7*(m-1)+p]+=value*c
        table.append([c%MOD for c in row])
    minor=nmod_mat([[r[j] for j in cert['zero_based_columns']] for r in table],MOD)
    assert minor.rank()==23
    return dict(prime=MOD,rank=minor.rank(),minor=int(minor.det()),assignments=len(table)*48)


def canonical(w):
    k=w.index(0)
    return tuple(w[k:]+w[:k])


def grid():
    # Compare in all nine traces before merging orientations.
    theta=read('degree_4.json')['total']
    checks=0
    for n in range(4,11):
        for t in (0,1):
            k2=-Q(3*n*n+10,20)
            k3=-Q(2*n*n+5,30)
            k4=Q(1,24)+n**2*(Q(1102559,5443200)-Q(35701,1935360)*t)+n**4*(Q(4216,212625)-Q(130727,92897280)*t)
            k5=Q(1,120)+n**2*(Q(64649,21288960)*t-Q(98477,3991680))+n**4*(Q(53281,3402000)-Q(130727,92897280)*t)
            a=-Q(n**2,4)
            scales={'4':k4,'3+1':a*k3,'2+2':k2*k2,'2+1+1':a*k2,'1+1+1+1':a*a}
            base=defaultdict(Q)
            for label,part in theta.items():
                for words,d,(i,j,k),num,den in part['coefficients']:
                    trace=tuple(words[0]) if len(words)==1 else words[0][1]
                    base[trace,j,k]+=Q(num,den)*Q(n)**d*scales[label]
            for y in range(7):
                for z in range(7-y):
                    momenta=[(1,0),(0,1),(-z,y),(z-1,-y-1)]
                    def det(i,j):
                        a,b=momenta[i]
                        c,d=momenta[j]
                        return a*d-b*c
                    out=defaultdict(Q)
                    for (key,j,k),weight in base.items():
                        out[key]+=weight*y**j*z**k
                    for p in permutations(range(4)):
                        x1,x2=det(*p[:2]),det(*p[2:])
                        for i,weight in enumerate((-Q(1,720),a*k5,k2*k4,a*k3**2/2)):
                            val=sign(p)*x1**i*x2**(6-i)*weight
                            out[canonical(p)]+=val
                            if i%2:
                                out[partner(*p[:2])]-=val/n
                    squares=[(1+y-z)**2,(1+y+z)**2,(-1+y+z)**2]
                    for row,coefficients in enumerate(DATA['rows']):
                        A,B,C,S=[Q(r)+Q(s)*t for r,s in coefficients]
                        for j in range(3):
                            u,v,w=squares[j:]+squares[:j]
                            D=-Q(v**3-w**3+15*u*(v*v-w*w)+15*u*u*(v-w),32)
                            T=u*(v*v-w*w)
                            val=n**row*(A*D+B*(T+u*u*(v-w))+C*(T+v*w*(v-w))+S*(u-v)*(v-w)*(w-u))
                            if row%2:
                                out[j+1]+=val
                            else:
                                r,s=[k for k in (1,2,3) if k!=j+1]
                                out[0,r,j+1,s]+=val
                                out[0,s,j+1,r]+=val
                    assert len(out)==9 and not any(out.values()),(n,t,y,z,out)
                    checks+=len(out)
    return checks


def signs():
    # The two positive inverse tangents at 1/2 and 1/3 give pi/4.
    def partial(k,m):
        return sum(Q((-1)**i,(2*i+1)*k**(2*i+1)) for i in range(m))
    lo,hi=[16*(partial(2,m)+partial(3,m))**2 for m in (25,24)]
    assert lo>hi
    lo,hi=hi,lo
    def ab(t):
        rows=[Q(a)+Q(b)*t for row in DATA['rows'] for a,b in [row[3]]]
        return [v if i%2==0 else Q(0) for i,v in enumerate(rows)],[v if i%2 else Q(0) for i,v in enumerate(rows)]
    def val(c,n,j):
        return sum(v*comb(i,j)*n**(i-j) for i,v in enumerate(c) if i>=j)
    def shifted(t):
        a,b=ab(t)
        for n in range(2,6):
            x,y=val(a,n,0),val(b,n,0)
            assert x<0 and 2*(n-1)*x+n*y>0
        terms=[[-v for v in a],[2*x-y for x,y in zip(a,b)]+[0],[0]*9]
        for i,(x,y) in enumerate(zip(a,b)):
            terms[1][i+1]+=y
            terms[2][i]-=6*x
            terms[2][i+1]+=6*x+y
            terms[2][i+2]-=2*x+y
        return [val(c,6,j) for c in terms for j in range(len(c)) if any(c[j:])]
    lower=[min(x,y) for x,y in zip(shifted(lo),shifted(hi))]
    assert len(lower)==23 and min(lower)>0
    a,b=ab(0)
    x,y=ab(1)
    pol=[Q(0)]*13
    for i in range(7):
        for j in range(7):
            pol[i+j]+=x[i]*b[j]-a[i]*y[j]
    assert not any(c for i,c in enumerate(pol) if i not in (5,7,9,11))
    shifted_det=[sum(pol[5+2*i]*comb(i,j)*4**(i-j) for i in range(j,4)) for j in range(4)]
    assert all(v>0 for v in shifted_det)
    return dict(positive_count=len(lower),smallest_lower_bound=str(min(lower)),
                ratio_coefficients=list(map(str,shifted_det)))


if __name__=="__main__":
    six=read('census/six_loop_colors.json')
    four=read('census/four_loop_quadratic_colors.json')
    raw=[vector(row['bare'],[(0,1)]) for row in six]
    sq=[vector(item['tensor'],[(0,10),(2,3)]) for row in four for item in row['one_order_two']]
    pr=[vector(item['tensor'],[(2,5)]) for row in four for item in row['two_order_one']]
    result=dict(dimensions=[dimensions(tables) for tables in (raw,sq,pr,sq+pr)],
                signs=signs(),coefficient_tests=grid(),wick=witness(raw))
    print(json.dumps(result,indent=2))
