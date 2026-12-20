from verify_weighted import *
from functools import lru_cache
from itertools import product

X=s.symbols("C X0 Y0 X1 Y1")
C,X0,Y0,X1,Y1=X
r,t=s.symbols("r t")
p=(t-r-1)/2
L=((X0+1-Y0)/2,(X1+1-Y1)/2)
ip=((X0-L[0]**2,(X0+X1-C)/2-L[0]*L[1]),
    ((X0+X1-C)/2-L[0]*L[1],X1-L[1]**2))
Ds=(X0+r+2*p*L[0],X1+r+2*p*L[1])

@lru_cache(None)
def wick(a,b):
    if a+b==0:return s.Integer(1)
    if a+b<0:return s.Integer(0)
    if a:
        return ( (a-1)*ip[0][0]*wick(a-2,b) if a>1 else 0 ) + ( b*ip[0][1]*wick(a-1,b-1) if b else 0 )
    return (b-1)*ip[1][1]*wick(0,b-2) if b>1 else s.Integer(0)

@lru_cache(None)
def pol(q,m,n):
    z=0
    for a,b in product(range(m+1),range(n+1)):
        if (a+b)%2:continue
        k=(a+b)//2
        z+=comb(m,a)*comb(n,b)*Ds[0]**(m-a)*Ds[1]**(n-b)*2**(a+b)*(
            (r-p*p)**k*wick(a,b)/prod(2*q-1+2*j for j in range(k)))
    return s.Poly(z,r,t,*X).terms()

def candidates(a,q,delta):
    d0,d1=delta
    if sum(a[i] for i in (0,1,4,5))!=2*q-d0 or sum(a[i] for i in (0,2,6,7))!=2*q-d1:return
    if not valid(R,a,q):return
    b=[q-i for i in a]
    w=[b[1]+b[2],b[4]+b[6],b[5]+b[7]]
    h=2*q+d0+d1-b[0]-w[2]
    eff={}
    for (i,j,*nu),ratio in pol(q,d0,d1):
        ra=(b[0],b[1],b[4],b[2],b[6],q-h)
        ra=tuple(q-x+k for x,k in zip(ra,(*nu,-sum(nu))))
        hp=h-d0-d1+i+j
        rb=(a[3],a[8],a[9],q-hp,q-(w[0]-hp+i),q-(w[1]-hp+j))
        eff[ra,rb]=eff.get((ra,rb),0)+ratio
    eff={k:v for k,v in eff.items() if v}
    if any(not valid(RA,ra,q) or max(ra)>=q or not valid(RB,rb,q) or max(rb)>=q for ra,rb in eff):return
    return eff


patterns=((1,0),(2,0),(1,1),(3,0),(2,1))
for q,expected in ((3,(3,0,0,0,0)),(4,(101,6,6,0,0)),(5,(999,173,232,10,10))):
    counts=tuple(sum(bool(candidates(aa,q,delta)) for aa in powers(10,5*q,q-1)) for delta in patterns)
    assert counts==expected
    print("q, screened counts:",q,counts,flush=True)

@lru_cache(None)
def j0(e,a,q):
    return F(gamma(q),prod(gamma(q-i) for i in a))*tetrahedron(e,a,q)

z3=s.Symbol("z3")
cases=[
 (3,(1,0),(1,1,2,1,1,2,2,1,2,2),9,z3**2/2-z3/3+F(11,36)),
 (4,(2,0),(1,1,3,1,1,3,3,1,3,3),36,16*z3**2/525+11*z3/3150+F(1787,151200)),
 (4,(1,1),(1,2,2,1,2,2,2,2,3,3),60,-16*z3**2/525+503*z3/6300-F(28673,604800)),
]
values=[]
for q,delta,a,terms,expected in cases:
    ee=candidates(a,q,delta)
    assert len(ee)==terms
    value=F(prod(gamma(q-i) for i in a),gamma(q))*sum(
        r0*j0(A,ra,q)*j0(B,rb,q) for (ra,rb),r0 in ee.items())
    assert s.expand(value-expected)==0
    values.append(value)
    print(q,delta,len(ee),s.expand(value),flush=True)
assert s.expand(values[1]+values[2]-(z3/12-F(41,1152)))==0
print("paired exact sum:",s.expand(values[1]+values[2]))
