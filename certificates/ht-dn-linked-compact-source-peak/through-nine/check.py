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

def main():
    rows,masses=modes()
    assert F(124,122)*F(123,121)**3*F(18,123)<F(1,6)
    et=F(6,5)*(2*122*F(121,2)**3*3**121/f(60)+123*F(122,2)**3*3**122/f(61))
    assert et<F(1,10**12)
    jt=F(2**26,f(26))/(1-F(4,27*28))
    assert jt<F(2,10**18)
    linked_tail=[iv(-q*jt,q*jt) for q in (1,1,2)]
    tail=iv(-et,et)
    weights_cache={}; poly_cache={}
    def cell(a,b,hl,hh):
        assert 1<=a<b<=2 and 2<=hl<hh<=3
        if (a,b) not in weights_cache:
            weights_cache[a,b]=[iv(a**(2*j)/f(2*j),b**(2*j)/f(2*j)) for j in range(13)]
        if (hl,hh) not in poly_cache:
            m=(hl+hh)/2; w=(hh-hl)/2; h=iv(m)
            inc=iv(-2*w/m,2*w/m)
            block=[]
            for row,mass in zip(rows,masses):
                v=[add(horner(p,h),tail) for p in row]
                block.append([add(add(v[k],mul(v[k+1],inc)),iv(-q*w*w*mass/2,q*w*w*mass/2))
                              for k,q in enumerate((F(14,4),F(58,4),F(326,4)))])
            poly_cache[hl,hh]=block
        H,G,DG=linked_tail
        for u,r in zip(weights_cache[a,b],poly_cache[hl,hh]):
            H,G,DG=[add(x,mul(u,d)) for x,d in zip((H,G,DG),r)]
        return H,sub(mul(H,DG),mul(G,G))
    visits=leaves=0
    worst=None
    def prove(a,b,hl,hh,d):
        nonlocal visits,leaves,worst
        visits+=1
        if visits>8192:
            raise SystemExit('UNRESOLVED 8192-cell cap before '+str((a,b,hl,hh)))
        H,J=cell(a,b,hl,hh)
        if H[0]>0 and J[1]<0:
            leaves+=1
            worst=J[1] if worst is None else max(worst,J[1])
            print('J-',a,b,hl,hh,'H',H,'J',J,'depth',d,flush=True)
            return
        if d==8:
            print('UNRESOLVED',a,b,hl,hh,'H',H,'J',J,'depth',d,flush=True)
            raise SystemExit(1)
        if b-a >= hh-hl:
            m=(a+b)/2
            prove(a,m,hl,hh,d+1)
            prove(m,b,hl,hh,d+1)
        else:
            m=(hl+hh)/2
            prove(a,b,hl,m,d+1)
            prove(a,b,m,hh,d+1)
    for l in range(16):
        for k in range(16):
            prove(1+F(l,16),1+F(l+1,16),2+F(k,16),2+F(k+1,16),0)
    print('PASS lambda in [1,2], h in [2,3]; visited',visits,'certified leaves',leaves,'max J upper numerator',worst,'scale',S)

if __name__=='__main__':main()
