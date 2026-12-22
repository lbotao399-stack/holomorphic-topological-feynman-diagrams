"""No-run candidate: exact directed k=1 axial coefficient, one fixed grid.

DO NOT RUN until authorized. A strict sign is reported only for the full
eighteen-row enclosure including strip and same-sign-corner bounds.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from math import comb, factorial, isqrt, lcm

P = F(256,7)
N = 32
BITS = 160
UNIT = 1 << BITS
PREVIOUS_CIRCLE_SHA = "302db7398aef30dfb76ebdf931f532538591c7cfc053d87ab9a669cf6eb700e3"


def floor(x):
    return x.numerator//x.denominator


def ceil(x):
    return -floor(-x)


def rd(lo,hi):
    assert lo <= hi
    return F(floor(lo*UNIT),UNIT), F(ceil(hi*UNIT),UNIT)


def exact(x):
    return rd(F(x),F(x))


def add(a,b):
    return a[0]+b[0],a[1]+b[1]


def sub(a,b):
    return a[0]-b[1],a[1]-b[0]


def mul(a,b):
    v=[x*y for x in a for y in b]
    return min(v),max(v)


def rat(a,b):
    return mul(a,(b,b))


def dmul(a,b):
    return rd(*mul(a,b))


def rec(a):
    assert a[0]>0
    return rd(1/a[1],1/a[0])


def sqr(a):
    assert a[0]>=0
    return (F(isqrt(floor(a[0]*UNIT**2)),UNIT),
            F(isqrt(floor(a[1]*UNIT**2))+1,UNIT))


def powi(a,n):
    out=exact(1)
    while n:
        if n&1: out=dmul(out,a)
        n//=2
        if n: a=dmul(a,a)
    return out


def powhalf(a,e):
    b=powi(a,e//2)
    return dmul(b,sqr(a)) if e%2 else b


def gmul(a,b):
    return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]


def conj(a):
    return a[0],-a[1]


def gdiv(a,b):
    x=gmul(a,conj(b))
    n=b[0]*b[0]+b[1]*b[1]
    return x[0]/n,x[1]/n


def canonical():
    h=F(101,100)
    beta=(F(24,25),F(-24,25),F(24,25))
    trans=(1/h,F(1),h)
    c=F(7,25)
    old=[]
    for b,e in zip(beta,trans):
        C=(e+1/e)/2
        p=(e-1/e)/(2*C)
        q=b/C
        R=c/C
        assert p*p+q*q+R*R==1
        old.append((p/(1+R),q/(1+R)))
    assert old==[(F(-201,25857),F(19392,25857)),
                 (F(0),F(-3,4)),
                 (F(201,25857),F(19392,25857))]
    # The symmetric internal reference is w=i.
    lam=[]
    for a in old:
        v=gmul(a,(0,1))
        lam.append(gdiv((1-v[0],-v[1]),(1+v[0],v[1])))
    assert lam[1]==(F(1,7),F(0)) and lam[0]==conj(lam[2])
    assert all(F(6)<lam[i][0] and abs(lam[i][1])<F(1,4) and
               sum(z*z for z in lam[i])<49 for i in (0,2))
    squares=[a*a+b*b for a,b in lam]
    CDs=[]
    for i in range(3):
        m,n=(j for j in range(3) if j!=i)
        e=trans[m]/trans[n]
        CDs.append(((e+1/e)/2-beta[m]*beta[n])/c**2)
    assert CDs[0]==CDs[2]>CDs[1]>1
    return lam,squares,CDs


def side1(C):
    """Exact same original J_1/pi series as the frozen circle evaluator."""
    z=rec(add(exact(C),sqr(exact(C*C-1))))
    m=dmul(z,z)
    assert 0<m[0]<=m[1]<1
    power=exact(1)
    total=exact(0)
    c=F(1,2)
    def cat(j): return comb(2*j,j)//(j+1)
    L=192
    for ell in range(1,L+1):
        power=dmul(power,m)
        total=add(total,rd(*rat(power,c*F(cat(ell+1),4**(ell+2)))))
        c*=F(2*ell-1,2*ell+2)
    tail=rat(dmul(power,m),F(cat(L+2),4**(L+3)))[1]
    J=sub(exact(F(1,16)),(total[0],total[1]+tail))
    assert 0<J[0]<=J[1]<=F(1,16)
    return dmul(rec(sqr(z)),J)


def pmul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j]+=x*y
    return c


def series(parts):
    """Exact scaled integer log-derivative recurrence.

    parts are (A,B,nu) giving product (1+A*x+B*x*x)^nu.
    x=S*y makes all coefficients integral and clears half slopes.
    """
    M=lcm(*(F(x).denominator for a,b,_ in parts for x in (a,b)))
    S=2*M
    polys=[]
    for a,b,nu in parts:
        A=F(a)*S
        B=F(b)*S*S
        assert A.denominator==B.denominator==1 and (2*nu).denominator==1
        polys.append([1,int(A),int(B)])
    D=[1]
    for z in polys: D=pmul(D,z)
    H=[0]*(len(D)-1)
    for j,(_,_,nu) in enumerate(parts):
        qj=[1]
        for i,z in enumerate(polys):
            if i!=j: qj=pmul(qj,z)
        a=nu*polys[j][1]
        b=nu*2*polys[j][2]
        assert a.denominator==b.denominator==1
        term=pmul(qj,[int(a),int(b)])
        for m,v in enumerate(term): H[m]+=v
    h=[1]
    for n in range(1,N+1):
        hnew=sum(H[j]*h[n-j-1]*(FACT[n-1]//FACT[n-j-1]) for j in range(min(n,len(H))))
        hnew-=sum(D[j]*h[n-j]*(FACT[n-1]//FACT[n-j-1]) for j in range(1,min(n,len(D))))
        h.append(hnew)
    c=[F(x,FACT[n]*S**n) for n,x in enumerate(h)]
    assert c[0]==1 and c[1]==sum(F(a)*nu for a,b,nu in parts)
    return c


FACT=[factorial(i) for i in range(N+1)]
BIN=[[comb(i,k) for k in range(i+1)] for i in range(N+1)]


def grid():
    e={F(j,28) for j in range(-4,5)}
    for i in range(8):
        a=F(2**i,7)
        for x in [a,F(3,2)*a,2*a]: e.update([x,-x])
    ans=sorted(e)
    assert len(ans)==41 and ans[0]==-P and ans[-1]==P
    return [(a,b) for a,b in zip(ans,ans[1:])]


GRID=grid()
MD=lcm(*range(1,N+7))


def prod6(i):
    ans=1
    for j in range(1,7): ans*=i+j
    return ans


def diagonal_matrix():
    v=[[F(120,(i+j+7)*prod6(i))+F(120,(i+j+7)*prod6(j))
         for j in range(N+1)] for i in range(N+1)]
    assert v[0][0]==F(1,21)
    denom=lcm(*(z.denominator for row in v for z in row))
    return [[int(z*denom) for z in row] for row in v],denom


def cell(exps,poly,lam,cent,h):
    parts=[]
    val=powi(exact(1+cent*cent),3) if poly else exact(1)
    for e,(a,b) in zip(exps,lam):
        q=(cent-b)**2+a*a
        assert h*h<=q/16
        parts.append((2*(cent-b)*h/q,h*h/q,F(-e,2)))
        val=dmul(val,rec(powhalf(exact(q),e)))
    if poly:
        q=1+cent*cent
        assert h*h<=q/16
        parts.append((2*cent*h/q,h*h/q,F(3)))
    relative=series(parts)
    center=(val[0]+val[1])/2
    mid=[floor(z*center*UNIT) for z in relative]
    error=sum(abs(z)*(val[1]-val[0])/2+1/F(UNIT) for z in relative)
    C=F(2**sum(exps))*(F(3,2)**6 if poly else 1)
    error+=C*val[1]/2**N
    rad=ceil(error*UNIT)
    profile_min=val[0]*F(4,5)**sum(exps)*(F(3,4)**6 if poly else 1)
    assert profile_min>2*F(rad,UNIT)
    # x=(q-a)/width in [0,1]; local Taylor coordinate is 2x-1.
    out=[sum(mid[k]*BIN[k][j]*2**j*(-1)**(k-j) for k in range(j,N+1))
         for j in range(N+1)]
    lo,hi=out[:],out[:]
    lo[0]-=rad
    hi[0]+=rad
    return lo,hi


def moments(poly,a,b):
    d=b-a
    raw=[F(sum(z*(MD//(i+j+1)) for i,z in enumerate(poly)),MD*UNIT) for j in range(6)]
    return [d*sum(comb(ell,j)*a**(ell-j)*d**j*raw[j] for j in range(ell+1))
            for ell in range(6)]


def tails(exps,poly,lam,sign):
    parts=[(-2*b*sign,a*a+b*b,F(-e,2)) for e,(a,b) in zip(exps,lam)]
    if poly: parts.append((F(0),F(1),F(3)))
    c=series(parts)
    ratio=F(14)/P
    M=F(2**sum(exps))*(F(197,196)**3 if poly else 1)
    tail=M*ratio**(N+1)/(1-ratio)
    ans=[]
    for ell in range(6):
        value=sum(z*(1/P)**(i+6-ell)/(i+6-ell) for i,z in enumerate(c))
        err=tail*(1/P)**(6-ell)/(6-ell)
        assert value>err
        V=(value-err,value+err)
        ans.append(rat(V,sign**ell))
    return ans


def density(exps,poly,lam):
    assert sum(exps)==(13 if poly else 7)
    data=[]
    moment_profiles=[[],[]]
    totals=[(F(0),F(0)) for j in range(6)]
    for a,b in GRID:
        L,U=cell(exps,poly,lam,(a+b)/2,(b-a)/2)
        data.append((L,U))
        ML,MU=moments(L,a,b),moments(U,a,b)
        moment_profiles[0].append(ML)
        moment_profiles[1].append(MU)
        for j in range(6):
            ab=(ML[j],MU[j]) if a>=0 or j%2==0 else (MU[j],ML[j])
            assert ab[0]<=ab[1]
            totals[j]=add(totals[j],ab)
    return data,moment_profiles,totals,tails(exps,poly,lam,-1),tails(exps,poly,lam,1)


def compact(Pd,Sd,side,W,Wden):
    S=Sd[1][side]
    Pt=Pd[1][side]
    St=[sum(v[j] for v in S) for j in range(6)]
    pref=[F(0)]*6
    ans=F(0)
    for z,(a,b) in enumerate(GRID):
        suffix=[St[j]-pref[j]-S[z][j] for j in range(6)]
        ans+=sum(F((-1)**j*comb(5,j))*Pt[z][5-j]*(pref[j]-suffix[j])
                 for j in range(6))
        cp=Pd[0][z][side]
        cs=Sd[0][z][side]
        h=sum(x*sum(t*y for t,y in zip(row,cs)) for x,row in zip(cp,W))
        ans+=F(h,Wden*UNIT**2)*(b-a)**7
        pref=[pref[j]+S[z][j] for j in range(6)]
    return ans


def block(A,B,sign):
    out=(F(0),F(0))
    for j in range(6):
        out=add(out,rat(mul(A[5-j],B[j]),sign*(-1)**j*comb(5,j)))
    return max(F(0),out[0]),out[1]


def exterior(Pd,Sd):
    _,_,A,Am,Ap=Pd
    _,_,B,Bm,Bp=Sd
    # All four strips and both opposite-sign corners, no overlap.
    pairs=[(Ap,B,1),(Am,B,-1),(A,Bp,-1),(A,Bm,1),
           (Ap,Bm,1),(Am,Bp,-1)]
    out=(F(0),F(0))
    for a,b,s in pairs:
        z=block(a,b,s)
        assert z[1]>=0
        out=add(out,z)
    # Uncomputed same-sign corners, bounded by full double-tail envelope.
    Ce=(1-F(7)/P)**-7
    Cn=(1+P**-2)**3*(1-F(7)/P)**-13
    corner=64*Ce*Cn/(3*P**7)
    assert Ce<5 and Cn<20 and corner<F(3,10**8)
    return out[0],out[1]+corner


def tilts(mark):
    j,l=(v for v in range(3) if v!=mark)
    for x in (-1,1):
        for y in (-1,1):
            ell=[F(0)]*3
            ell[mark],ell[j],ell[l]=F(x),-F(x,2)+y,-F(x,2)-y
            yield F(1,4),ell
    for z in (-1,1):
        ell=[F(0)]*3
        ell[j],ell[l]=F(3*z,2),F(-3*z,2)
        yield F(-1,2),ell


def dec(I,digits=22):
    scale=10**digits
    def render(n):
        raw=str(abs(n)).rjust(digits+1,"0")
        return ("-" if n<0 else "")+raw[:-digits]+"."+raw[-digits:]
    return render(floor(I[0]*scale)),render(ceil(I[1]*scale))


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--smoke",action="store_true")
    opts=parser.parse_args()
    lam,S,CD=canonical()
    sides=[side1(z) for z in CD]
    W,Wden=diagonal_matrix()
    assert min(a for a,b in sides)>0
    if opts.smoke:
        # Geometry and one positive cell only: never produce a sign conclusion.
        assert all(a<b for a,b in GRID)
        assert series([(0,0,F(-1,2))])==[F(1)]+[F(0)]*N
        L,U=cell((2,1,4),False,lam,F(0),F(1,56))
        assert moments(L,-F(1,56),F(1,56))[0]>0
        assert W[0][0]*21==Wden
        print("Smoke assumptions passed; no coefficient computed.")
        return
    print("Template check against frozen circle assumptions:",PREVIOUS_CIRCLE_SHA)
    print("f1/pi intervals:",[dec(z) for z in sides])
    memo={}
    total=(F(0),F(0))
    nr=0
    for i in range(3):
        row=(F(0),F(0))
        weight=sides[i]
        for j,(a,b) in enumerate(lam):
            weight=dmul(weight,powhalf(exact(a),6 if j==i else 7))
        for coeff,ell in tilts(i):
            ev=[(F(2) if j==i else F(5,2))+ell[j] for j in range(3)]
            nv=[(6 if j==i else 7)-ev[j] for j in range(3)]
            assert all(q0.denominator==1 and q0>0 for q0 in ev+nv)
            e,n=tuple(map(int,ev)),tuple(map(int,nv))
            assert sum(e)==7 and sum(n)==13
            assert sum(v%2 for v in e)==1 or sum(v%2 for v in n)==1
            for key in ((e,False),(n,True)):
                if key not in memo: memo[key]=density(key[0],key[1],lam)
            A,B=memo[(e,False)],memo[(n,True)]
            low,high=compact(A,B,0,W,Wden),compact(A,B,1,W,Wden)
            assert 0<low<=high
            whole=add((low,high),exterior(A,B))
            row=add(row,rat(mul(weight,whole),coeff))
            nr+=1
            print("row",nr,"mark",i,"positive enclosure",*dec(whole),flush=True)
        print("signed mark",i,*dec(row),flush=True)
        total=add(total,row)
    assert nr==18
    print("complete signed coefficient, common positive constants and phase stripped:",*dec(total))
    print("STATUS", "STRICT NEGATIVE" if total[1]<0 else "STRICT POSITIVE" if total[0]>0 else "STRADDLE")
    print("Only the leading axial endpoint coefficient at this true shape; not full Haar or whole K5 sign.")


if __name__=="__main__":
    main()
