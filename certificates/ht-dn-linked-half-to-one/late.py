"""Frozen directed small-cell erfc-Taylor pilot; no quadrature."""
from fractions import Fraction as F
from math import factorial as f, comb
S=1<<384
def iv(a,b=None):
    a=F(a); b=a if b is None else F(b)
    return (a.numerator*S//a.denominator,-((-b.numerator*S)//b.denominator))
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def sub(a,b):return (a[0]-b[1],a[1]-b[0])
def mul(a,b):
    v=[i*j for i in a for j in b]
    return min(v)//S,-(-max(v)//S)
Z=iv(0); I=iv(1)
def density(j):
    d=j+1; N=2*j+3; A=[1]
    for r in range(d):
        a,rem=divmod((3*r+d+8)*A[r]-(2*r+2*d+6)*(A[r-1] if r else 0),r+1)
        assert rem==0;A.append(a)
    def a(r):return A[r] if r>=0 else 0
    def b(r):return a(r)-2*a(r-1)
    raw=[F(0)]*(N+1)
    for k in range(d+1):
        r=d-k; gamma=F(k*(a(r)+b(r))+a(r-1)+2*b(r-1),2*4**j*f(k))
        assert gamma>0
        def w(p,l):
            if l==0:return F(1)
            u=p
            for i in range(1,l):u*=p+l+i
            return F(u,4**l*f(l))
        def v(p):
            return sum(w(p,l)*((F(p)+F(1,2))*F(f(2*(j-l)+3),6*4**(j-l)*f(j-l)*f(j-l+1))+(j-l+1)) for l in range(j+1))
        assert gamma==sum((-1)**i*comb(k,i)*v(-i) for i in range(k+1))/f(k)
        c=F(48,5)*f(2*j)*gamma/f(N-k)
        for h in range(N-k+1):raw[k+h]+=c*comb(N-k,h)*(-1)**h
    return [F(0)]+[x/(i+1) for i,x in enumerate(raw)]
def poly(raw,x):
    t=F(0)
    for a in raw[::-1]:t=t*x+a
    return t
from math import isqrt

def sqrt_bounds(x):
    k=isqrt((x.numerator*S*S)//x.denominator)
    return F(k,S),F(k+1,S)

def modes():
    # Machin identity; alternating rational bounds for positive atan input.
    def atan(x):
        hi=sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(65))
        return hi-x**131/131,hi
    al,ah=atan(F(1,5));bl,bh=atan(F(1,239))
    plo,phi=16*al-4*bh,16*ah-4*bl
    c=iv(sqrt_bounds(4/phi)[0],sqrt_bounds(4/plo)[1])
    amp=[F(1),F(-1)]
    for n in range(2,121):
        amp.append(2*amp[n-2]/n)
    out=[]; masses=[]
    for j in range(13):
        primitive=density(j)
        assert primitive[0]==0
        raw=[(r+1)*coefficient for r,coefficient in enumerate(primitive[1:])]
        mom=[sum(x/(r+1+F(n,2)) for r,x in enumerate(raw)) for n in range(121)]
        assert all(0<m<=1 for m in mom)
        E=A=F(1)
        for k in range(1,2*j+1):
            A*=F(2*k+1,2*k+8)
            E+=comb(2*j,k)*(-2)**k*A
        assert 0<=E-mom[0]<=1
        # Independent native source pins, not reused from the recurrence.
        if j==0:
            assert raw==[F(12,5),-F(12,5),-F(12,5),F(12,5)]
            assert mom[:3]==[F(1),F(256,525),F(7,25)] and E==1
        if j in (1,2):
            # Independently frozen low native Bernstein rows (trailing zeros).
            N,cs=(5,[F(13,25),F(21,50),F(2,25)]) if j==1 else (
                7,[F(v,4900) for v in (1162,1029,301,42)])
            for n in range(3):
                v=sum(c*comb(N,k)*sum(F((-1)**l*comb(N-k,l))/(k+l+1+F(n,2))
                                       for l in range(N-k+1)) for k,c in enumerate(cs))
                assert mom[n]==v
        if j==1:
            assert mom[0]==F(17,100) and E-mom[0]==F(13,100)
        masses.append(mom[0])
        def derivative_row(k):
            out=[iv(E-mom[0]) if k==0 else Z]
            for n in range(1,121):
                q=-(n+1)*amp[n]*mom[n]*F(n,2)**k
                assert isinstance(q,F)
                out.append(mul(iv(q),c) if n%2 else iv(q))
            return out
        out.append([derivative_row(k) for k in range(4)])
    return out,masses

def horner(row,x):
    y=Z
    for a in row[::-1]:y=add(mul(y,x),a)
    return y

def shape():
    # V=(1-3X)g+X(1-X)g', g=rho/(1-X)^2.
    D=27
    out=[]
    for j in range(13):
        raw=[(i+1)*v for i,v in enumerate(density(j)[1:])]
        q=[]
        for i,r in enumerate(raw):
            q.append(r+(2*q[-1] if i else 0)-(q[-2] if i>=2 else 0))
        assert q[-2:]==[0,0]
        v=[F(0)]*(len(q)-1)
        for k,r in enumerate(q[:-2]):
            v[k]+=(1+k)*r
            v[k+1]-=(3+k)*r
        def bern(poly):
            return [iv(sum(poly[k]*F(comb(i,k),comb(D,k)) for k in range(min(i+1,len(poly)))))
                    for i in range(D+1)]
        out.append((bern(v),bern([(i+1)*r for i,r in enumerate(v[1:])])))
    return out

def main():
    V=shape(); rows,masses=modes()
    assert F(124,122)*F(123,121)**3*F(18,123)<F(1,6)
    et=F(6,5)*(2*122*F(121,2)**3*3**121/f(60)+123*F(122,2)**3*3**122/f(61))
    assert et<F(1,10**12)
    jt=F(2**26,f(26))/(1-F(4,27*28))
    assert jt<F(2,10**18)
    # For j≥13, sup(|V|,|V'|) <= (2j+4)^5. Weight ratio bounded by its value at j=13.
    r=F(4,27*28)*F(32,30)**5
    assert r<F(1,100)
    vt=F(2**26*30**5,f(26))/(1-r)
    assert vt<F(1,10**9)
    z=iv(-vt,vt)
    h=iv(1)
    dg=[add(horner(row[2],h),iv(-et,et)) for row in rows]
    for l in range(64):
        a,b=F(1,2)+F(l,128),F(1,2)+F(l+1,128)
        u=[iv(a**(2*j)/f(2*j),b**(2*j)/f(2*j)) for j in range(13)]
        ans=iv(-2*jt,2*jt)
        for x,y in zip(u,dg):ans=add(ans,mul(x,y))
        print('DG at p1',a,b,ans,'scale',S,flush=True)
        if ans[1]>=0:raise SystemExit('UNRESOLVED DG at p1')
        v=[z]*28;dv=[z]*28
        for w,(vs,dvs) in zip(u,V):
            v=[add(x,mul(w,y)) for x,y in zip(v,vs)]
            dv=[add(x,mul(w,y)) for x,y in zip(dv,dvs)]
        def prove(bs,ds,lo,hi,depth):
            lower=min(x[0] for x in bs);upper=max(x[1] for x in bs)
            du=max(x[1] for x in ds)
            tag='V+' if lower>0 else 'V-' if upper<0 else 'DV-' if du<0 else None
            if tag:
                print(tag,a,b,lo,hi,lower,upper,du,flush=True);return
            if depth==8:raise SystemExit('UNRESOLVED V shape '+str((a,b,lo,hi)))
            def split(row):
                left=[row[0]];right=[row[-1]]
                while len(row)>1:
                    row=[mul(iv(F(1,2)),add(x,y)) for x,y in zip(row,row[1:])]
                    left.append(row[0]);right.append(row[-1])
                return left,right[::-1]
            bl,br=split(bs);dl,dr=split(ds);m=(lo+hi)/2
            prove(bl,dl,lo,m,depth+1);prove(br,dr,m,hi,depth+1)
        assert v[0][0]>0 and v[-1][1]<0
        prove(v,dv,F(0),F(1),0)
    print('PASS all lambda: DG(1)<0 and radial V exactly one downward zero')

if __name__=='__main__':main()
