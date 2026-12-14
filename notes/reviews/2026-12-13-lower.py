"""Independent edge compression, signed cofactor and wheel contour for D^4 | S^13."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations,permutations
from math import factorial as fact,prod
from pathlib import Path
import json
from flint import fmpq_poly as Poly,fmpq, fmpq_mpoly_ctx, fmpq_mat,fmpz_mat

HERE=Path(__file__).resolve().parent
DATA=HERE.parents[1]/'explore/taxonomy/10d-order-four/lower/check.json'
LETTERS=(1,2,3)*3+(2,4,5,1)
GROUPS=((0,1),(2,3),(4,5),(6,7,8))
LEN=(3,1,3,1,3,1,2,1,2)


def parity(p):
    return (-1)**sum(x>y for x,y in combinations(p,2))


def det(A):
    return sum(parity(p)*prod(r[j] for r,j in zip(A,p)) for p in permutations(range(len(A))))


def numerator():
    ring=fmpq_mpoly_ctx.get(tuple('t%d'%i for i in range(13)))
    t=ring.gens()
    r=[sum(t[k] for k in group) for group in GROUPS]
    s=t[9:]
    G=[[r[i]+s[i]+s[(i+1)%4] if i==j else
        -s[i] if (i-j)%4==1 else -s[j] if (j-i)%4==1 else 0
        for j in range(4)] for i in range(4)]
    U=det(G)
    adj=[[(-1)**(i+j)*det([[G[k][l] for l in range(4) if l!=i] for k in range(4) if k!=j])
          for j in range(4)] for i in range(4)]
    marks=[]
    for h in range(1,6):
        target=[int(h<=3)]*3+[int(h!=3)]
        # Effective first moments over the adjacent collapsed lengths.
        offset=[t[2*i+1]+t[2*i]*fmpq(3-h,3) if h<=3 else 0 for i in range(3)]
        offset.append((t[8]/2,t[6]/2+t[7]+t[8],0,t[7]+t[8],t[8])[h-1])
        load=[s[j]*target[j-1]-s[(j+1)%4]*target[j]-offset[j] for j in range(4)]
        first=[sum(a*b for a,b in zip(row,load)) for row in adj]
        z=[first[j-1]+U*target[j-1]-first[j] for j in range(4)]
        assert sum(z)==U*sum(target)
        marks.append(z[0]-z[1]+z[2]-z[3])
        if h==3:
            P=-first[3]*prod(s)**2*t[7]**3
    assert len(P)==50
    return P,marks


X=Poly([0,1])
ONE=Poly([1])


@cache
def radial(q,nodes):
    total=Poly([])
    bottom=ONE
    grid=Counter(nodes)
    for j,k in grid.items():
        # Invert the whole product expanded about the selected left node.
        coeff=[ONE]+[Poly([]) for _ in range(k-1)]
        for u in nodes:
            for factor,step in [(X+u-j,-1)]+([(Poly([j-u]),1)] if u!=j else []):
                coeff=[c*factor+(step*coeff[i-1] if i else 0) for i,c in enumerate(coeff)]
        a=[ONE]
        for b in range(1,k):
            a.append(-sum(coeff[t]*a[b-t]*coeff[0]**(t-1) for t in range(1,b+1)))
        den=coeff[0]**k
        top=total*den+bottom*a[-1]
        bot=bottom*den
        g=top.gcd(bot)
        total,bottom=top//g,bot//g
    total*=2*X*X*prod(X**2-j*j for j in range(1,q-1))/fact(2*q-2)
    g=total.gcd(bottom)
    total,bottom=total//g,bottom//g
    assert total.degree()+2<=bottom.degree()
    assert total(-X)*bottom==-total*bottom(-X)
    values=Counter()
    checked=0
    for j,p in bottom.roots():
        checked+=p
        assert j==int(j) and abs(j)<q-1
        a=total(X+j)
        b=(bottom//((X-j)**p))(X+j)
        coeff=[]
        for k in range(p):
            c=(a[k]-sum(coeff[r]*b[k-r] for r in range(k)))/b[0]
            coeff.append(c)
            values[p-k]+=c
            values[0]-=c*sum(fmpq(1,u**(p-k)) for u in range(1,int(q-1-j)))
    assert checked==bottom.degree() and all(not v or k in (0,3,5) for k,v in values.items())
    return [Q(str(values[k])) for k in (0,3,5)]


def integrate(p,q):
    hist=Counter()
    for b,v in p.terms():
        powers=[int(t)+l for t,l in zip(b,(*LEN,1,1,1,1))]
        weight=Q(str(v))*prod(fact(a-1) for a in powers[:9])
        weight/=prod(fact(a-1) for a in LEN)
        rim=[sum(powers[k] for k in group) for group in GROUPS]
        spoke=powers[9:]
        assert sum(rim+spoke)==4*q and max(rim+spoke)<q
        nodes=[]
        pivot=0
        for i in range(4):
            pivot+=spoke[i]+rim[i-1]-q
            nodes.extend(range(pivot,pivot+rim[i]))
        assert pivot==0 and max(nodes)-min(nodes)<q-1
        hist[tuple(sorted(j-min(nodes) for j in nodes))]+=weight*prod(fact(q-a-1) for a in spoke)
    out=[Q(0)]*3
    for ns,c in hist.items():
        if c:
            for j,v in enumerate(radial(q,ns)):
                out[j]+=c*v
    return list(map(str,out)),sum(bool(c) for c in hist.values())


def catalogue():
    import gzip
    source=HERE.parents[1]/'explore/circuit-general/high-four/census/catalogue.json.gz'
    t=json.loads(gzip.decompress(source.read_bytes()))
    count=0
    rings=[]
    for i,(number,lengths,aut,orbit,kinds) in enumerate(t['5']):
        if '1' not in kinds:
            continue
        n,pairs,_=t['skeletons'][number]
        links=[]
        lengths=iter(map(int,lengths))
        for (a,b),m in pairs:
            for _ in range(m):
                path=[a]+list(range(n,n+next(lengths)-1))+[b]
                links.extend(zip(path,path[1:]))
                n+=len(path)-2
        assert len(links)==21 and n==18
        deg=Counter(k for pair in links for k in pair)
        for root in [v for v in range(n) if deg[v]==4]:
            count+=1
            internal=Counter(v for pair in links if root not in pair for v in pair)
            assert len(internal)==17
            if set(internal.values())=={2}:
                rings.append((i,aut))
    assert count==4526 and rings==[(8656,2)]
    return count,rings


def signs(n):
    m=4*n+1
    arcs=list(range(0,m-1,4))
    edges=[(j,(j+1)%m) for j in range(m)]+[(j,m) for j in arcs]
    columns=[[int(j//4==k) if j<4*n else int(k==n-1) for j in range(m)]
             +[int(k==(j-1)%n)-int(j==k) for j in range(n)] for k in range(n)]
    E=[[int(i==u)-int(i==v) for u,v in edges] for i in range(m)]
    sig=int(fmpz_mat(E+columns).det())
    assert (-1)**n*sig>0
    output=[j for j in range(m) if j not in arcs]
    for d in range(n):
        for rev in (False,True):
            pos={j:((d+i if rev else d-i)%n) for i,j in enumerate(arcs)}
            slots=[]
            for j in range(m):
                slots.extend([('in', (j-1)%m),('mid',j),('out',j)])
            slots.extend(('D',j) for j in range(n))
            pairs=[(('in',j),('out',j)) for j in range(m)]
            pairs+=[(('D',pos[j]),('mid',j)) for j in arcs]
            wick=1
            for h,t in pairs:
                for x in (h,t):
                    k=slots.index(x)
                    wick*=(-1)**k
                    slots.pop(k)
            assert slots==[('mid',j) for j in output]
            for a in range(len(output)):
                perm=[(a-j if rev else a+j)%len(output) for j in range(len(output))]
                colour=(-1)**(len(output) if rev else n)
                sign=parity(perm)*wick*colour
                if rev:
                    # Reflection j -> 4n-4-j reverses all directed ring edges.
                    sign=-sign
                    a=(a-output.index(4*n-4-output[0]))%len(output)
                    d0=(d-1)%n
                else:
                    d0=d
                expected=(-1)**(n*(n+1)//2+(n-1)*d0+n*a)
                assert expected==sign,(n,rev,d,a,expected,sign)
    return 2*n*len(output)


def shifts():
    result={}
    for d in (1,2):
        tests=[]
        for r in range(13):
            row=LETTERS[r:]+LETTERS[:r]
            if all(row[k:j].count(d)==1 for k,j in ((0,3),(3,6),(6,9),(9,13))):
                tests.append(r)
        result[d]=tests
    assert set(result[1])&set(result[2])=={0}
    row=[0,4,8,1,5,9,2,6,10,7,15,19,3]
    col=[1,2,3,5,6,7,9,10,11,13,14,15,16]
    assert all(parity(p+[x for x in range(20) if x not in p])==1 for p in (row,col))
    return result


@cache
def zeta(k,terms=100):
    vals=[Q(1,j**k) for j in range(1,terms+1)]
    answer=Q()
    for j in range(terms):
        answer+=vals[0]/2**(j+1)
        vals=[a-b for a,b in zip(vals,vals[1:])]
    factor=1-Q(2,2**k)
    return (answer/factor,(answer+Q(1,2**terms))/factor)


def interval(v):
    x,y,z=map(Q,v)
    lo,hi=[x+f(y*b for b in zeta(3))+f(z*b for b in zeta(5)) for f in (min,max)]
    lower=(lo*10**23).__floor__()
    assert lower<lo*10**23<hi*10**23<lower+1 and lower not in (-1,0)
    return [lower,lower+1]


def run():
    count,rings=catalogue()
    checks={n:signs(n) for n in range(2,14)}
    allowed=shifts()
    P,marks=numerator()
    values=[]
    for m in marks:
        x=P*m
        v,num=integrate(x,10)
        values.append(dict(terms=len(x),classes=num,triple=v,interval_1e23=interval(v)))
    m=integrate(P,9)
    old=json.loads(DATA.read_text())
    assert m[0]==old['bare_before_antisymmetry']
    assert all(r['triple']==s['triple'] and s['sign']*r['interval_1e23'][0]>0
               for r,s in zip(values,old['entries'],strict=True))
    minors={}
    for js in combinations(range(5),3):
        k=''.join(str(j+1) for j in js)
        value=fmpq_mat([values[j]['triple'] for j in js]).det()
        assert value and str(value)==old['minors'][k]
        minors[k]=str(value)
    return dict(classes=count,rings=rings,sign_checks=checks,shifts=allowed,
                parent_terms=len(P),bare=m[0],moments=values,minors=minors)


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
