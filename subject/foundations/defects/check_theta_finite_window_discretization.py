from fractions import Fraction as F
n=16
X=[F(i,4) for i in range(n+1)]
eps=F(1,16)
P=(F(-2),F(-1)); future=(F(1,2),F(1)); past=(F(-1),F(-1,2))
# Work with centered functions and zero known continuation.
def hv(t): return t*(4-t)/16
def gv(t): return -t*(4-t)*(t+1)/128
def polynomial_mean(t,b,coeff):
    l,r=t+b[0],t+b[1]
    a,c=max(l,0),min(r,4)
    if a>=c:return F(0)
    return sum(w*(c**(j+1)-a**(j+1))/(j+1) for j,w in enumerate(coeff))/(r-l)
HC=(F(0),F(1,4),-F(1,16))
GC=(F(0),-F(1,32),-F(3,128),F(1,128))
def hat_rows(b):
    out=[]
    for t in X[1:-1]:
        l,r=t+b[0],t+b[1]
        w=[F(0)]*(n+1)
        for i in range(n):
            a,c=max(l,X[i]),min(r,X[i+1])
            if a<c:
                q,r0=4*(a-X[i]),4*(c-X[i])
                area=(c-a)*(q+r0)/2
                w[i]+=(c-a)-area
                w[i+1]+=area
        out.append([x/(r-l) for x in w[1:-1]])
    return out
I=[[F(i==j) for j in range(n-1)] for i in range(n-1)]
PM=hat_rows(P); LM=[[a-b for a,b in zip(u,v)] for u,v in zip(hat_rows(future),hat_rows(past))]
D=[[a-b for a,b in zip(u,v)] for u,v in zip(I,PM)]
def mv(A,h):return [sum(a*b for a,b in zip(r,h)) for r in A]
def solve(A,b):
    m=len(b); A=[r[:]+[v] for r,v in zip(A,b)]
    for i in range(m):
        j=next(j for j in range(i,m) if A[j][i])
        A[i],A[j]=A[j],A[i]
        q=A[i][i]; A[i]=[a/q for a in A[i]]
        for j in range(m):
            if j==i:continue
            q=A[j][i]
            if q:A[j]=[a-q*b for a,b in zip(A[j],A[i])]
    return [r[-1] for r in A]
def clip(x):return min(F(1,2),max(-F(1,2),x))
assert all(PM[i][j]==0 for i in range(n-1) for j in range(n-1) if i-j<4)
bS=[]; bD=[]; ep=F(1,100000); em=F(1,200000); delta=ep+em
for i,t in enumerate(X[1:-1],1):
    assert hv(t)==sum(w*t**j for j,w in enumerate(HC))
    assert gv(t)==sum(w*t**j for j,w in enumerate(GC))
    dh=hv(t)-polynomial_mean(t,P,HC); dg=gv(t)-polynomial_mean(t,P,GC)
    lh=polynomial_mean(t,future,HC)-polynomial_mean(t,past,HC)
    lg=polynomial_mean(t,future,GC)-polynomial_mean(t,past,GC)
    sumdata=eps/(1+eps)*dh; difdata=(dg+eps*(dh*lg+dg*lh)/4)/(1+eps)
    measured_plus=(sumdata+difdata)/2+(-1)**i*ep
    measured_minus=(sumdata-difdata)/2+(-1)**(i//2)*em
    bS.append((measured_plus+measured_minus)*(1+eps)/eps)
    bD.append((measured_plus-measured_minus)*(1+eps))
hh=list(map(clip,solve(D,bS)))
dd=mv(D,hh); ll=mv(LM,hh)
A=[[D[i][j]+eps*(dd[i]*LM[i][j]+ll[i]*D[i][j])/4 for j in range(n-1)] for i in range(n-1)]
gg=list(map(clip,solve(A,bD)))
bh=F(1,1024); bg=F(9,8192)
EH=bh+4*(bh+17*delta)
EG=bg+F(16,3)*((1+eps)*bg+eps*EH+(1+eps)*delta)
oh=max(abs(x-hv(t)) for x,t in zip(hh,X[1:-1]))
og=max(abs(x-gv(t)) for x,t in zip(gg,X[1:-1]))
assert bh+oh <= EH and bg+og <= EG
print('exact synthetic replay; observed node max errors',float(oh),float(og))
print('certified whole-window bounds',EH,EG, float(EH),float(EG))
