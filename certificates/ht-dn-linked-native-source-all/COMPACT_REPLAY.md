# Portable replay sources for the all-source positive linked DN certificate

Save the blocks under their displayed filenames alongside this document in `certificates/ht-dn-linked-native-source-all/`. The portable copies use repository-relative dependencies, and the compact projective bridge accepts exactly the six verified shape and truncation configurations described in the certificate. The original fixed inputs passed an independent exact replay in each range; these packaging changes were separately syntax-checked.

## compact-minimal.py

```python
import sys,resource
from pathlib import Path
sys.dont_write_bytecode=True
resource.setrlimit(resource.RLIMIT_AS,(384<<20,384<<20))
p=(Path(__file__).resolve().parent.parent / 'ht-dn-linked-native-source-fifty-six-to-sixty-four' / 'check.py')
src=p.read_text().replace('r=F(4096,231*232)*F(236,234)**5','LM=F(4097,64); r=LM**2/F(231*232)*F(236,234)**5')
src=src.replace('64**230*234**5','LM**230*234**5').replace('a=F(64**2,4)','a=LM**2/4')
src=src.replace('start in (56,58,60,62)','start==64').replace('for i in range(128):','for i in range(1):')
src=src.replace("print('PASS native activating-branch curvature',start,start+2,visits,cnt,'scale',S)","print('PASS_MINIMAL_COMPACT_GAP_AUDIT',start,start+F(1,64),visits,cnt,'scale',S)")
sys.argv=['check64.py','64'];exec(compile(src,str(p),'exec'),{'__name__':'__main__','__file__':str(p)})

```

## compact-known-panel.py

```python
import sys, resource, time, ctypes as ct
from fractions import Fraction as F
from math import comb, factorial, lcm
from pathlib import Path
sys.dont_write_bytecode=True
P=(Path(__file__).resolve().parent.parent / 'ht-dn-linked-native-source-fifty-six-to-sixty-four')
sys.path.insert(0,str(P))
from base import modes_bern
resource.setrlimit(resource.RLIMIT_AS,(384<<20,384<<20))
N=114; D=2*N+2; U=F(5,16); AP=1; AQ=5; L=2*D+1; S0=1<<192
t0=time.monotonic()
C=[[comb(j,i) for i in range(j+1)] for j in range(D+2)]
C2=[comb(2*D,i) for i in range(2*D+1)]
def left(q):
 d=len(q);return [v*F(d-i,d) for i,v in enumerate(q)]+[F(0)]
def right(q):
 d=len(q);return [F(0)]+[v*F(i,d) for i,v in enumerate(q,1)]
def der(q):
 d=len(q)-1;return [d*(b-a) for a,b in zip(q,q[1:])]
def Xmul(q):
 return [a+(1-U)*b for a,b in zip(right(q),left(q))]
def elev(b,j):
 d=len(b)-1;w=A0**(2*j)/factorial(2*j);a=[v*C[d][i]*w for i,v in enumerate(b)]
 Q=lcm(*(v.denominator for v in a));aa=[int(Q*v) for v in a]
 return [(S0*sum(aa[k]*C[D-d][i-k] for k in range(max(0,i-D+d),min(d,i)+1)))//(Q*C[D][i]) for i in range(D+1)]
def wleft(v):return v+[0]
def wright(v):return [0]+v
def wder(v):
 d=len(v)-1;return [(i+1)*v[i+1]-(d-i)*v[i] for i in range(d)]
FF=[factorial(j) for j in range(2*N+6)]
def integer_native_auth(j,I):
 cf=[12*4**(j-l)*(j-l+1) for l in range(j+1)]
 tf=[FF[2*(j-l)+3]//(FF[j-l]*FF[j-l+1]) for l in range(j+1)]
 jf=[FF[j]//FF[l] for l in range(j+1)]
 def vip(p):
  out=0
  for l in range(j+1):
   a=p+l+1;b=p+2*l-1
   if not l: prod=1
   elif a>b:prod=p
   elif a>0:prod=p*(FF[b]//FF[a-1])
   elif b<0:prod=p*((-1)**(l-1))*(FF[-a]//FF[-b-1])
   else:prod=0
   out+=prod*jf[l]*((2*p+1)*tf[l]+cf[l])
  return out
 vals=[vip(-i) for i in range(j+2)]
 for k,x in enumerate(I):assert sum((-1)**i*C[k][i]*vals[i] for i in range(k+1))==6*FF[j]*x
 assert vip(1)==6*FF[j]*sum(I)
def mode_integer(j,auth=True):
 p,q=U.numerator,U.denominator
 d=2*j+1; nj=2*j+3;e=j+1
 A=[1]
 for r in range(e):
  a,rem=divmod((3*r+e+8)*A[r]-(2*r+2*e+6)*(A[r-1] if r else 0),r+1)
  assert rem==0;A.append(a)
 def a(r):return A[r] if r>=0 else 0
 def b(r):return a(r)-2*a(r-1)
 I=[k*(a(e-k)+b(e-k))+a(e-k-1)+2*b(e-k-1) for k in range(e+1)]
 assert min(I)>0
 integer_native_auth(j,I)
 M=[I[k]*C[nj][k] for k in range(e+1)]
 Q=5*4**j*factorial(nj)
 if auth and (j<=7 or j in {31,62,88,111,N}):
  raw=modes_bern(j);assert len(raw)==d+1
  assert all(raw[k]*C[d][k]/factorial(2*j)==F(24*M[k] if k<=e else 0,Q) for k in range(d+1))
 pp=[p**k for k in range(d+1)];qp=[q**k for k in range(d+2)];rp=[(q-p)**k for k in range(d+1)]
 M=[v*pp[d-k] for k,v in enumerate(M)]
 w=[qp[d-i]*sum(M[k]*C[k][i-d+k]*rp[i-d+k] for k in range(max(0,d-i),e+1))
    for i in range(d+1)][::-1]
 assert min(w)>=0 and max(w)>0
 pp=[AP**k for k in range(d+1)]; qp2=[AQ**k for k in range(d+1)];rp=[(AQ-AP)**k for k in range(d+1)]
 w=[qp2[d-i]*sum(w[k]*C[d-k][i-k]*pp[k]*rp[i-k] for k in range(i+1)) for i in range(d+1)]
 XD=q*AQ; X0=(q-p)*AQ; X1=X0+p*AP; DEL=X1-X0
 def Xmul(v):return [X0*l+X1*r for l,r in zip(wleft(v),wright(v))]
 def Umul(v):return [(XD-X0)*l+(XD-X1)*r for l,r in zip(wleft(v),wright(v))]
 B=[DEL*v for v in Umul(w)]
 V=[DEL*(a-2*b)+c for a,b,c in zip(Umul(w),Xmul(w),Xmul(Umul(wder(w))))]
 den=Q*qp[d]*qp2[d]*XD*DEL*A0.denominator**(2*j); num=S0*24*A0.numerator**(2*j)
 def wel(v):
  h=len(v)-1
  return [(num*sum(v[k]*C[D-h][ii-k] for k in range(max(0,ii-D+h),min(h,ii)+1)))//(den*C[D][ii]) for ii in range(D+1)]
 return [wel(v) for v in (V,wder(V),B,wder(B))]
def mode_fraction(j):
 row=modes_bern(j);d=len(row)-1
 c=[row[k]*C[d][k] for k in range(d+1) if row[k]]
 up=[U**k for k in range(d+1)]; vp=[(1-U)**k for k in range(d+1)]
 q=[sum(c[k]*up[d-k]*F(C[k][i-d+k],C[d][i])*vp[i-d+k]
         for k in range(max(0,d-i),len(c))) for i in range(d+1)][::-1]
 cut=F(AP,AQ);lq=[q[0]]
 while len(q)>1:
  q=[(1-cut)*a+cut*b for a,b in zip(q,q[1:])];lq.append(q[0])
 q=lq;x0=1-U;x1=x0+U*cut;delta=x1-x0
 def xm(v):return [x0*a+x1*b for a,b in zip(left(v),right(v))]
 def um(v):return [(1-x0)*a+(1-x1)*b for a,b in zip(left(v),right(v))]
 B=um(q);V=[a-2*b+c/delta for a,b,c in zip(B,xm(q),xm(um(der(q))))]
 return [elev(x,j) for x in (V,der(V),B,der(B))]
def modes():
 fields=[[] for _ in range(4)]
 for j in range(N+1):
  rr=mode_integer(j)
  if j<=7 or j in {31,62,88,111,N}: assert rr==mode_fraction(j)
  for dst,row in zip(fields,rr):dst.append(row)
 return fields
class Z(ct.Structure):
 _fields_=[('alloc',ct.c_int),('size',ct.c_int),('d',ct.c_void_p)]
lib=ct.CDLL('libgmp.so.10')
def fn(n,args,restype=None):
 f=getattr(lib,'__gmpz_'+n);f.argtypes=args;f.restype=restype;return f
zinit=fn('init',[ct.POINTER(Z)]);zclear=fn('clear',[ct.POINTER(Z)])
zimport=fn('import',[ct.POINTER(Z),ct.c_size_t,ct.c_int,ct.c_size_t,ct.c_int,ct.c_size_t,ct.c_void_p])
zexport=fn('export',[ct.c_void_p,ct.POINTER(ct.c_size_t),ct.c_int,ct.c_size_t,ct.c_int,ct.c_size_t,ct.POINTER(Z)],ct.c_void_p)
zsize=fn('sizeinbase',[ct.POINTER(Z),ct.c_int],ct.c_size_t)
zmul=fn('mul',[ct.POINTER(Z),ct.POINTER(Z),ct.POINTER(Z)])
zadd=fn('addmul',[ct.POINTER(Z),ct.POINTER(Z),ct.POINTER(Z)])
zsub=fn('sub',[ct.POINTER(Z),ct.POINTER(Z),ct.POINTER(Z)])
zplus=fn('add',[ct.POINTER(Z),ct.POINTER(Z),ct.POINTER(Z)])
zlo=fn('fdiv_r_2exp',[ct.POINTER(Z),ct.POINTER(Z),ct.c_ulong])
BANK=48
def mul(A,B):
 MA=[max(map(abs,r)) for r in A];MB=[max(map(abs,r)) for r in B]
 values=[[0]*L for _ in range(N+1)]
 def imp(data):
  a=Z();zinit(a);zimport(a,len(data),-1,1,0,0,(ct.c_char*len(data)).from_buffer(data));return a
 def block(A,B,eN):
  WA=max(abs(v)*C[D][i] for row in A for i,v in enumerate(row))
  WB=max(abs(v)*C[D][i] for row in B for i,v in enumerate(row))
  T=min(len(A),len(B))*(D+1)*WA*WB
  if not T:
   assert (WA==0 and all(v==0 for row in A for v in row)) or (WB==0 and all(v==0 for row in B for v in row))
   return None,0,0
  width=(T.bit_length()+8)//8
  assert (1<<(8*width))>2*T
  def pack(A):
   pa=bytearray(len(A)*L*width);ma=bytearray(len(pa))
   for n,row in enumerate(A):
    for i,v in enumerate(row):
     if v:
      k=(n*L+i)*width
      (pa if v>=0 else ma)[k:k+width]=int(abs(v)*C[D][i]).to_bytes(width,'little')
   a,b=imp(pa),imp(ma);zsub(a,a,b);zclear(b);return a
  a,b=pack(A),pack(B);z=Z();zinit(z);zmul(z,a,b);zclear(a);zclear(b)
  slots=eN*L
  off=imp(bytearray(T.to_bytes(width,'little'))*slots)
  zplus(z,z,off);zclear(off)
  zlo(z,z,slots*width*8)
  data=bytearray(slots*width);count=ct.c_size_t()
  zexport((ct.c_char*len(data)).from_buffer(data),ct.byref(count),-1,1,0,0,z)
  zclear(z)
  assert count.value<=len(data)
  return data,width,T
 for aj in range(0,N+1,BANK):
  A0=A[aj:aj+BANK]
  for bj in range(0,N+1-aj,BANK):
   B0=B[bj:bj+BANK];offset=aj+bj
   extent=min(len(A0)+len(B0)-1,N+1-offset)
   raw,w,t=block(A0,B0,extent)
   if raw is None:continue
   for n in range(extent):
    row=values[n+offset];k=n*L*w
    for i in range(L):
     row[i]+=int.from_bytes(raw[k:k+w],'little')-t;k+=w
   del raw
 for n in [0,min(N,3),N]:
  for i in [0,D,2*D]:
   v=sum(A[j][k]*B[n-j][i-k]*C[D][k]*C[D][i-k] for j in range(n+1)
        for k in range(max(0,i-D),min(D,i)+1))
   assert v==values[n][i]
 for n,row in enumerate(values):
  E=sum(MA[j]+MB[n-j]+1 for j in range(n+1))
  for i,v in enumerate(row):
   a=C2[i];row[i]=(v//a-E,-(-v//a)+E)
 return values
def split(row,num=1,den=2):
 left=[row[0]];right=[row[-1]]
 while len(row)>1:
  row=[(((den-num)*a[0]+num*b[0])//den,-(-((den-num)*a[1]+num*b[1])//den)) for a,b in zip(row,row[1:])]
  left.append(row[0]);right.append(row[-1])
 return left,right[::-1]
A0=F(4097,64); A1=F(257,4); H=A1-A0; K=12
n=2*(N+1); rr=A1*A1/F((n+1)*(n+2))*F(n+6,n+4)**5
TAU=A1**n*(n+4)**5/(factorial(n)*(1-rr))
assert 0<rr<F(1,12) and TAU<F(1,10**17)
def ceil(x):return -((-x.numerator)//x.denominator)
def src_weights():
 taylor=[[F(comb(2*j,k))*(H/A0)**k if k<=2*j else F(0) for k in range(K+1)] for j in range(N+1)]
 R=[(A1/A0)**(2*j)-sum(taylor[j]) for j in range(N+1)]
 assert min(R)>=0 and R[0]==0
 W=[[sum(taylor[j][k]*F(comb(a,k),comb(K,k)) for k in range(a+1)) for j in range(N+1)] for a in range(K+1)]
 assert all(W[0][j]==1 and W[K][j]+R[j]==(A1/A0)**(2*j) for j in range(N+1))
 return W,R
def tensor(fields):
 W,R=src_weights();Qt=lcm(*(v.denominator for v in R), (S0*TAU).denominator)
 Ti=[int(v*Qt) for v in R];taui=int(S0*TAU*Qt)
 QW=[lcm(*(v.denominator for v in row)) for row in W]
 Wi=[[int(QW[a]*v) for v in row] for a,row in enumerate(W)]
 tensors=[]
 for F0 in fields:
  E=[-(-(taui+sum(t*max(abs(row[i]),abs(row[i]+1)) for t,row in zip(Ti,F0)))//Qt) for i in range(D+1)]
  out=[]
  for a,w in enumerate(Wi):
   den=QW[a]; su=sum(w)
   row=[]
   for i,e in enumerate(E):
    x=sum(c*v[i] for c,v in zip(w,F0))
    row.append((x//den-e,-(-(x+su)//den)+e))
   out.append(row)
  for a in (0,K//2,K):
   for i in (0,D//2,D):
    WW=[sum(F(comb(2*j,k)*comb(a,k),comb(K,k))*(H/A0)**k
       for k in range(min(a,2*j)+1)) for j in range(N+1)]
    lo=sum(x*row[i] for x,row in zip(WW,F0)); hi=sum(x*(row[i]+1) for x,row in zip(WW,F0))
    e=S0*TAU+sum(t*max(abs(v[i]),abs(v[i]+1)) for t,v in zip(R,F0))
    assert out[a][i]==(lo.numerator//lo.denominator-ceil(e),ceil(hi)+ceil(e))
  tensors.append(out)
 print('SOURCE_TAYLOR_BERNSTEIN_DIRECT_RATIONAL_ANCHORS_PASS',K,'fields',len(tensors),flush=True)
 return tensors
def conv2(P,Q):
 rows=len(P);pitch=2*D+1
 w0=max(abs(v) for row in P for v in row);w1=max(abs(v) for row in Q for v in row)
 T=rows*(D+1)*w0*w1
 if not T:
  assert (w0==0 and all(v==0 for row in P for v in row)) or (w1==0 and all(v==0 for row in Q for v in row))
  return [[0]*pitch for _ in range(2*rows-1)]
 w=(T.bit_length()+8)//8; assert 1<<(8*w)>2*T
 def imp(data):
  z=Z();zinit(z);zimport(z,len(data),-1,1,0,0,(ct.c_char*len(data)).from_buffer(data));return z
 def pack(P):
  p=bytearray(rows*pitch*w);m=bytearray(len(p))
  for a,row in enumerate(P):
   for i,v in enumerate(row):
    if v:
     k=(a*pitch+i)*w
     (p if v>0 else m)[k:k+w]=abs(v).to_bytes(w,'little')
  a,b=imp(p),imp(m);zsub(a,a,b);zclear(b);return a
 slots=(2*rows-1)*pitch
 a,b=pack(P),pack(Q);z=Z();zinit(z);zmul(z,a,b);zclear(a);zclear(b)
 off=imp(bytearray(T.to_bytes(w,'little'))*slots);zplus(z,z,off);zclear(off)
 data=bytearray(w*slots);count=ct.c_size_t()
 zexport((ct.c_char*len(data)).from_buffer(data),ct.byref(count),-1,1,0,0,z);zclear(z)
 assert count.value<=len(data)
 z=data
 out=[]
 for a in range(2*rows-1):
  out.append([int.from_bytes(z[(a*pitch+i)*w:(a*pitch+i+1)*w],'little')-T for i in range(pitch)])
 for a,i in [(0,0),(rows-1,D),(2*rows-2,2*D)]:
  v=sum(P[b][j]*Q[a-b][i-j] for b in range(max(0,a-rows+1),min(rows-1,a)+1)
    for j in range(max(0,i-D),min(D,i)+1))
  assert v==out[a][i]
 return out
def tensor_product(X,Y):
 XR,YR=X,Y
 def prep(X):
  C0=[]; R0=[]
  for a,row in enumerate(X):
   c=[(lo+hi)//2 for lo,hi in row]
   weight=[comb(K,a)*C[D][i] for i in range(D+1)]
   C0.append([w*v for w,v in zip(weight,c)])
   R0.append([w*(pair[1]-v) for w,pair,v in zip(weight,row,c)])
  return C0,R0
 X,A=prep(X);Y,B=prep(Y);Xp=[[abs(v) for v in row] for row in X];Yp=[[abs(v) for v in row] for row in Y]
 P=conv2(X,Y)
 E1,E2,E3=conv2(Xp,B),conv2(A,Yp),conv2(A,B)
 out=[]
 for a in range(2*K+1):
  row=[]
  for i,x in enumerate(P[a]):
   er=E1[a][i]+E2[a][i]+E3[a][i]
   den=S0*comb(2*K,a)*C2[i]
   row.append(((x-er)//den,-(-(x+er)//den)))
  out.append(row)
 for a,i in ((0,0),(K,D),(2*K,2*D)):
  mid=F(0);err=F(0)
  for b in range(max(0,a-K),min(K,a)+1):
   for j in range(max(0,i-D),min(D,i)+1):
    x0,x1=XR[b][j];y0,y1=YR[a-b][i-j]
    x=(x0+x1)//2;y=(y0+y1)//2;rx=x1-x;ry=y1-y
    w=F(comb(K,b)*comb(K,a-b)*C[D][j]*C[D][i-j],S0*comb(2*K,a)*C2[i])
    mid+=w*x*y;err+=w*(abs(x)*ry+rx*abs(y)+rx*ry)
  assert out[a][i]==((mid-err).numerator//(mid-err).denominator,ceil(mid+err))
 return out
fields=modes();print('AUTHENTIC_NARROW_FIELDS',N+1,'t',round(time.monotonic()-t0,3),flush=True)
V,Vp,B,Bp=tensor(fields)
p,q=tensor_product(Vp,B),tensor_product(V,Bp)
C0=[[(l0-h1,h0-l1) for (l0,h0),(l1,h1) in zip(r,s)] for r,s in zip(p,q)]
print('TENSOR_FINITE_NATIVE',K,D,'t',round(time.monotonic()-t0,3),flush=True)
def certify(v,c,depth=0):
 if min(a for row in v for a,b in row)>0:return (1,0)
 if max(b for row in c for a,b in row)<0:return (0,1)
 if depth>=4:raise SystemExit('UNRESOLVED_TENSOR_PANEL')
 def div(M):
  if depth%2:return tuple(list(x) for x in zip(*(split(row) for row in M)))
  L,R=zip(*(split(list(col)) for col in zip(*M)));return list(zip(*L)),list(zip(*R))
 va,vb=div(v);ca,cb=div(c)
 a,b=certify(va,ca,depth+1);c,d=certify(vb,cb,depth+1);return a+c,b+d
hits=certify(V,C0)
print('PASS_COMPACT_CORRELATED_PILOT',A0,A1,F(11,16),F(3,4),hits,flush=True)

```

## compact-local-join.py

```python
import sys, resource, time, ctypes as ct
from fractions import Fraction as F
from math import comb, factorial, lcm
from pathlib import Path
sys.dont_write_bytecode=True
P=(Path(__file__).resolve().parent.parent / 'ht-dn-linked-native-source-fifty-six-to-sixty-four')
sys.path.insert(0,str(P))
from base import modes_bern
resource.setrlimit(resource.RLIMIT_AS,(384<<20,384<<20))
N=114; D=2*N+2; U=F(5,16); AP=1; AQ=5; L=2*D+1; S0=1<<192
t0=time.monotonic()
C=[[comb(j,i) for i in range(j+1)] for j in range(D+2)]
C2=[comb(2*D,i) for i in range(2*D+1)]
def left(q):
 d=len(q);return [v*F(d-i,d) for i,v in enumerate(q)]+[F(0)]
def right(q):
 d=len(q);return [F(0)]+[v*F(i,d) for i,v in enumerate(q,1)]
def der(q):
 d=len(q)-1;return [d*(b-a) for a,b in zip(q,q[1:])]
def Xmul(q):
 return [a+(1-U)*b for a,b in zip(right(q),left(q))]
def elev(b,j):
 d=len(b)-1;w=A0**(2*j)/factorial(2*j);a=[v*C[d][i]*w for i,v in enumerate(b)]
 Q=lcm(*(v.denominator for v in a));aa=[int(Q*v) for v in a]
 return [(S0*sum(aa[k]*C[D-d][i-k] for k in range(max(0,i-D+d),min(d,i)+1)))//(Q*C[D][i]) for i in range(D+1)]
def wleft(v):return v+[0]
def wright(v):return [0]+v
def wder(v):
 d=len(v)-1;return [(i+1)*v[i+1]-(d-i)*v[i] for i in range(d)]
FF=[factorial(j) for j in range(2*N+6)]
def integer_native_auth(j,I):
 cf=[12*4**(j-l)*(j-l+1) for l in range(j+1)]
 tf=[FF[2*(j-l)+3]//(FF[j-l]*FF[j-l+1]) for l in range(j+1)]
 jf=[FF[j]//FF[l] for l in range(j+1)]
 def vip(p):
  out=0
  for l in range(j+1):
   a=p+l+1;b=p+2*l-1
   if not l: prod=1
   elif a>b:prod=p
   elif a>0:prod=p*(FF[b]//FF[a-1])
   elif b<0:prod=p*((-1)**(l-1))*(FF[-a]//FF[-b-1])
   else:prod=0
   out+=prod*jf[l]*((2*p+1)*tf[l]+cf[l])
  return out
 vals=[vip(-i) for i in range(j+2)]
 for k,x in enumerate(I):assert sum((-1)**i*C[k][i]*vals[i] for i in range(k+1))==6*FF[j]*x
 assert vip(1)==6*FF[j]*sum(I)
def mode_integer(j,auth=True):
 p,q=U.numerator,U.denominator
 d=2*j+1; nj=2*j+3;e=j+1
 A=[1]
 for r in range(e):
  a,rem=divmod((3*r+e+8)*A[r]-(2*r+2*e+6)*(A[r-1] if r else 0),r+1)
  assert rem==0;A.append(a)
 def a(r):return A[r] if r>=0 else 0
 def b(r):return a(r)-2*a(r-1)
 I=[k*(a(e-k)+b(e-k))+a(e-k-1)+2*b(e-k-1) for k in range(e+1)]
 assert min(I)>0
 integer_native_auth(j,I)
 M=[I[k]*C[nj][k] for k in range(e+1)]
 Q=5*4**j*factorial(nj)
 if auth and (j<=7 or j in {31,62,88,111,N}):
  raw=modes_bern(j);assert len(raw)==d+1
  assert all(raw[k]*C[d][k]/factorial(2*j)==F(24*M[k] if k<=e else 0,Q) for k in range(d+1))
 pp=[p**k for k in range(d+1)];qp=[q**k for k in range(d+2)];rp=[(q-p)**k for k in range(d+1)]
 M=[v*pp[d-k] for k,v in enumerate(M)]
 w=[qp[d-i]*sum(M[k]*C[k][i-d+k]*rp[i-d+k] for k in range(max(0,d-i),e+1))
    for i in range(d+1)][::-1]
 assert min(w)>=0 and max(w)>0
 pp=[AP**k for k in range(d+1)]; qp2=[AQ**k for k in range(d+1)];rp=[(AQ-AP)**k for k in range(d+1)]
 w=[qp2[d-i]*sum(w[k]*C[d-k][i-k]*pp[k]*rp[i-k] for k in range(i+1)) for i in range(d+1)]
 XD=q*AQ; X0=(q-p)*AQ; X1=X0+p*AP; DEL=X1-X0
 def Xmul(v):return [X0*l+X1*r for l,r in zip(wleft(v),wright(v))]
 def Umul(v):return [(XD-X0)*l+(XD-X1)*r for l,r in zip(wleft(v),wright(v))]
 B=[DEL*v for v in Umul(w)]
 V=[DEL*(a-2*b)+c for a,b,c in zip(Umul(w),Xmul(w),Xmul(Umul(wder(w))))]
 den=Q*qp[d]*qp2[d]*XD*DEL*A0.denominator**(2*j); num=S0*24*A0.numerator**(2*j)
 def wel(v):
  h=len(v)-1
  return [(num*sum(v[k]*C[D-h][ii-k] for k in range(max(0,ii-D+h),min(h,ii)+1)))//(den*C[D][ii]) for ii in range(D+1)]
 return [wel(v) for v in (V,wder(V),B,wder(B))]
def mode_fraction(j):
 row=modes_bern(j);d=len(row)-1
 c=[row[k]*C[d][k] for k in range(d+1) if row[k]]
 up=[U**k for k in range(d+1)]; vp=[(1-U)**k for k in range(d+1)]
 q=[sum(c[k]*up[d-k]*F(C[k][i-d+k],C[d][i])*vp[i-d+k]
         for k in range(max(0,d-i),len(c))) for i in range(d+1)][::-1]
 cut=F(AP,AQ);lq=[q[0]]
 while len(q)>1:
  q=[(1-cut)*a+cut*b for a,b in zip(q,q[1:])];lq.append(q[0])
 q=lq;x0=1-U;x1=x0+U*cut;delta=x1-x0
 def xm(v):return [x0*a+x1*b for a,b in zip(left(v),right(v))]
 def um(v):return [(1-x0)*a+(1-x1)*b for a,b in zip(left(v),right(v))]
 B=um(q);V=[a-2*b+c/delta for a,b,c in zip(B,xm(q),xm(um(der(q))))]
 return [elev(x,j) for x in (V,der(V),B,der(B))]
def modes():
 fields=[[] for _ in range(4)]
 for j in range(N+1):
  rr=mode_integer(j)
  if j<=7 or j in {31,62,88,111,N}: assert rr==mode_fraction(j)
  for dst,row in zip(fields,rr):dst.append(row)
 return fields
class Z(ct.Structure):
 _fields_=[('alloc',ct.c_int),('size',ct.c_int),('d',ct.c_void_p)]
lib=ct.CDLL('libgmp.so.10')
def fn(n,args,restype=None):
 f=getattr(lib,'__gmpz_'+n);f.argtypes=args;f.restype=restype;return f
zinit=fn('init',[ct.POINTER(Z)]);zclear=fn('clear',[ct.POINTER(Z)])
zimport=fn('import',[ct.POINTER(Z),ct.c_size_t,ct.c_int,ct.c_size_t,ct.c_int,ct.c_size_t,ct.c_void_p])
zexport=fn('export',[ct.c_void_p,ct.POINTER(ct.c_size_t),ct.c_int,ct.c_size_t,ct.c_int,ct.c_size_t,ct.POINTER(Z)],ct.c_void_p)
zsize=fn('sizeinbase',[ct.POINTER(Z),ct.c_int],ct.c_size_t)
zmul=fn('mul',[ct.POINTER(Z),ct.POINTER(Z),ct.POINTER(Z)])
zadd=fn('addmul',[ct.POINTER(Z),ct.POINTER(Z),ct.POINTER(Z)])
zsub=fn('sub',[ct.POINTER(Z),ct.POINTER(Z),ct.POINTER(Z)])
zplus=fn('add',[ct.POINTER(Z),ct.POINTER(Z),ct.POINTER(Z)])
zlo=fn('fdiv_r_2exp',[ct.POINTER(Z),ct.POINTER(Z),ct.c_ulong])
BANK=48
def mul(A,B):
 MA=[max(map(abs,r)) for r in A];MB=[max(map(abs,r)) for r in B]
 values=[[0]*L for _ in range(N+1)]
 def imp(data):
  a=Z();zinit(a);zimport(a,len(data),-1,1,0,0,(ct.c_char*len(data)).from_buffer(data));return a
 def block(A,B,eN):
  WA=max(abs(v)*C[D][i] for row in A for i,v in enumerate(row))
  WB=max(abs(v)*C[D][i] for row in B for i,v in enumerate(row))
  T=min(len(A),len(B))*(D+1)*WA*WB
  if not T:
   assert (WA==0 and all(v==0 for row in A for v in row)) or (WB==0 and all(v==0 for row in B for v in row))
   return None,0,0
  width=(T.bit_length()+8)//8
  assert (1<<(8*width))>2*T
  def pack(A):
   pa=bytearray(len(A)*L*width);ma=bytearray(len(pa))
   for n,row in enumerate(A):
    for i,v in enumerate(row):
     if v:
      k=(n*L+i)*width
      (pa if v>=0 else ma)[k:k+width]=int(abs(v)*C[D][i]).to_bytes(width,'little')
   a,b=imp(pa),imp(ma);zsub(a,a,b);zclear(b);return a
  a,b=pack(A),pack(B);z=Z();zinit(z);zmul(z,a,b);zclear(a);zclear(b)
  slots=eN*L
  off=imp(bytearray(T.to_bytes(width,'little'))*slots)
  zplus(z,z,off);zclear(off)
  zlo(z,z,slots*width*8)
  data=bytearray(slots*width);count=ct.c_size_t()
  zexport((ct.c_char*len(data)).from_buffer(data),ct.byref(count),-1,1,0,0,z)
  zclear(z)
  assert count.value<=len(data)
  return data,width,T
 for aj in range(0,N+1,BANK):
  A0=A[aj:aj+BANK]
  for bj in range(0,N+1-aj,BANK):
   B0=B[bj:bj+BANK];offset=aj+bj
   extent=min(len(A0)+len(B0)-1,N+1-offset)
   raw,w,t=block(A0,B0,extent)
   if raw is None:continue
   for n in range(extent):
    row=values[n+offset];k=n*L*w
    for i in range(L):
     row[i]+=int.from_bytes(raw[k:k+w],'little')-t;k+=w
   del raw
 for n in [0,min(N,3),N]:
  for i in [0,D,2*D]:
   v=sum(A[j][k]*B[n-j][i-k]*C[D][k]*C[D][i-k] for j in range(n+1)
        for k in range(max(0,i-D),min(D,i)+1))
   assert v==values[n][i]
 for n,row in enumerate(values):
  E=sum(MA[j]+MB[n-j]+1 for j in range(n+1))
  for i,v in enumerate(row):
   a=C2[i];row[i]=(v//a-E,-(-v//a)+E)
 return values
def split(row,num=1,den=2):
 left=[row[0]];right=[row[-1]]
 while len(row)>1:
  row=[(((den-num)*a[0]+num*b[0])//den,-(-((den-num)*a[1]+num*b[1])//den)) for a,b in zip(row,row[1:])]
  left.append(row[0]);right.append(row[-1])
 return left,right[::-1]
A0=F(4097,64); A1=F(257,4); H=A1-A0; K=12
def ceil(x):return -((-x.numerator)//x.denominator)
def src_weights():
 taylor=[[F(comb(2*j,k))*(H/A0)**k if k<=2*j else F(0) for k in range(K+1)] for j in range(N+1)]
 R=[(A1/A0)**(2*j)-sum(taylor[j]) for j in range(N+1)]
 assert min(R)>=0 and R[0]==0
 W=[[sum(taylor[j][k]*F(comb(a,k),comb(K,k)) for k in range(a+1)) for j in range(N+1)] for a in range(K+1)]
 assert all(W[0][j]==1 and W[K][j]+R[j]==(A1/A0)**(2*j) for j in range(N+1))
 return W,R
def tensor(fields):
 W,R=src_weights();Qt=lcm(*(v.denominator for v in R), (S0*TAU).denominator)
 Ti=[int(v*Qt) for v in R];taui=int(S0*TAU*Qt)
 QW=[lcm(*(v.denominator for v in row)) for row in W]
 Wi=[[int(QW[a]*v) for v in row] for a,row in enumerate(W)]
 tensors=[]
 for F0 in fields:
  E=[-(-(taui+sum(t*max(abs(row[i]),abs(row[i]+1)) for t,row in zip(Ti,F0)))//Qt) for i in range(D+1)]
  out=[]
  for a,w in enumerate(Wi):
   den=QW[a]; su=sum(w)
   row=[]
   for i,e in enumerate(E):
    x=sum(c*v[i] for c,v in zip(w,F0))
    row.append((x//den-e,-(-(x+su)//den)+e))
   out.append(row)
  for a in (0,K//2,K):
   for i in (0,D//2,D):
    WW=[sum(F(comb(2*j,k)*comb(a,k),comb(K,k))*(H/A0)**k
       for k in range(min(a,2*j)+1)) for j in range(N+1)]
    lo=sum(x*row[i] for x,row in zip(WW,F0)); hi=sum(x*(row[i]+1) for x,row in zip(WW,F0))
    e=S0*TAU+sum(t*max(abs(v[i]),abs(v[i]+1)) for t,v in zip(R,F0))
    assert out[a][i]==(lo.numerator//lo.denominator-ceil(e),ceil(hi)+ceil(e))
  tensors.append(out)
 print('SOURCE_TAYLOR_BERNSTEIN_DIRECT_RATIONAL_ANCHORS_PASS',K,'fields',len(tensors),flush=True)
 return tensors
def conv2(P,Q):
 rows=len(P);pitch=2*D+1
 w0=max(abs(v) for row in P for v in row);w1=max(abs(v) for row in Q for v in row)
 T=rows*(D+1)*w0*w1
 if not T:
  assert (w0==0 and all(v==0 for row in P for v in row)) or (w1==0 and all(v==0 for row in Q for v in row))
  return [[0]*pitch for _ in range(2*rows-1)]
 w=(T.bit_length()+8)//8; assert 1<<(8*w)>2*T
 def imp(data):
  z=Z();zinit(z);zimport(z,len(data),-1,1,0,0,(ct.c_char*len(data)).from_buffer(data));return z
 def pack(P):
  p=bytearray(rows*pitch*w);m=bytearray(len(p))
  for a,row in enumerate(P):
   for i,v in enumerate(row):
    if v:
     k=(a*pitch+i)*w
     (p if v>0 else m)[k:k+w]=abs(v).to_bytes(w,'little')
  a,b=imp(p),imp(m);zsub(a,a,b);zclear(b);return a
 slots=(2*rows-1)*pitch
 a,b=pack(P),pack(Q);z=Z();zinit(z);zmul(z,a,b);zclear(a);zclear(b)
 off=imp(bytearray(T.to_bytes(w,'little'))*slots);zplus(z,z,off);zclear(off)
 data=bytearray(w*slots);count=ct.c_size_t()
 zexport((ct.c_char*len(data)).from_buffer(data),ct.byref(count),-1,1,0,0,z);zclear(z)
 assert count.value<=len(data)
 z=data
 out=[]
 for a in range(2*rows-1):
  out.append([int.from_bytes(z[(a*pitch+i)*w:(a*pitch+i+1)*w],'little')-T for i in range(pitch)])
 for a,i in [(0,0),(rows-1,D),(2*rows-2,2*D)]:
  v=sum(P[b][j]*Q[a-b][i-j] for b in range(max(0,a-rows+1),min(rows-1,a)+1)
    for j in range(max(0,i-D),min(D,i)+1))
  assert v==out[a][i]
 return out
def tensor_product(X,Y):
 XR,YR=X,Y
 def prep(X):
  C0=[]; R0=[]
  for a,row in enumerate(X):
   c=[(lo+hi)//2 for lo,hi in row]
   weight=[comb(K,a)*C[D][i] for i in range(D+1)]
   C0.append([w*v for w,v in zip(weight,c)])
   R0.append([w*(pair[1]-v) for w,pair,v in zip(weight,row,c)])
  return C0,R0
 X,A=prep(X);Y,B=prep(Y);Xp=[[abs(v) for v in row] for row in X];Yp=[[abs(v) for v in row] for row in Y]
 P=conv2(X,Y)
 E1,E2,E3=conv2(Xp,B),conv2(A,Yp),conv2(A,B)
 out=[]
 for a in range(2*K+1):
  row=[]
  for i,x in enumerate(P[a]):
   er=E1[a][i]+E2[a][i]+E3[a][i]
   den=S0*comb(2*K,a)*C2[i]
   row.append(((x-er)//den,-(-(x+er)//den)))
  out.append(row)
 for a,i in ((0,0),(K,D),(2*K,2*D)):
  mid=F(0);err=F(0)
  for b in range(max(0,a-K),min(K,a)+1):
   for j in range(max(0,i-D),min(D,i)+1):
    x0,x1=XR[b][j];y0,y1=YR[a-b][i-j]
    x=(x0+x1)//2;y=(y0+y1)//2;rx=x1-x;ry=y1-y
    w=F(comb(K,b)*comb(K,a-b)*C[D][j]*C[D][i-j],S0*comb(2*K,a)*C2[i])
    mid+=w*x*y;err+=w*(abs(x)*ry+rx*abs(y)+rx*ry)
  assert out[a][i]==((mid-err).numerator//(mid-err).denominator,ceil(mid+err))
 return out
LIMIT=256
def configure(n,u,ap=1,aq=1):
 global N,D,U,AP,AQ,L,C,C2,FF
 N=n;D=2*N+2;U=u;AP=ap;AQ=aq;L=2*D+1
 C=[[comb(j,i) for i in range(j+1)] for j in range(D+2)]
 C2=[comb(2*D,i) for i in range(2*D+1)]
 FF=[factorial(j) for j in range(2*N+6)]
def compact_tensor():
 fields=modes()
 print('AUTHENTIC_CHART_FIELDS',N+1,U,round(time.monotonic()-t0,2),flush=True)
 V,Vp,B,Bp=tensor(fields)
 p,q=tensor_product(Vp,B),tensor_product(V,Bp)
 C0=[[(l0-h1,h0-l1) for (l0,h0),(l1,h1) in zip(r,s)] for r,s in zip(p,q)]
 return V,C0
def xsplit(M):return tuple(list(w) for w in zip(*(split(row) for row in M)))
def ssplit(M):
  L,R=zip(*(split(list(col)) for col in zip(*M)));return list(zip(*L)),list(zip(*R))
visits=0;counts={'V+':0,'C-':0,'known':0}
def certify(v,c,x0,x1,y0,y1,dx=0,dy=0,global_chart=False):
 global visits
 visits+=1
 if visits>LIMIT:
  print('UNRESOLVED_TENSOR_VISIT_CAP',x0,x1,y0,y1,dx,dy,flush=True);raise SystemExit(2)
 # Explicitly separate the two already handled shape domains before any global assertion.
 if global_chart:
  if x0>=F(15,16) or (x0>=F(11,16) and x1<=F(3,4)):
   counts['known']+=1;return
  if not (x1<=F(11,16) or (x0>=F(3,4) and x1<=F(15,16))):
   vl,vr=xsplit(v);cl,cr=xsplit(c);mid=(x0+x1)/2
   certify(vl,cl,x0,mid,y0,y1,dx+1,dy,True);certify(vr,cr,mid,x1,y0,y1,dx+1,dy,True);return
 low=min(l for row in v for l,h in row);high=max(h for row in c for l,h in row)
 if low>0 or high<0:
  tag='V+' if low>0 else 'C-';counts[tag]+=1
  print('CELL',tag,x0,x1,y0,y1,flush=True);return
 if dx>=8 and dy>=5:
  print('UNRESOLVED_TENSOR_BOX',x0,x1,y0,y1,dx,dy,'V_lower',low,'C_upper',high,flush=True);raise SystemExit(2)
 if dx<8 and (dy>=5 or dx<=dy+4):
  va,vb=xsplit(v);ca,cb=xsplit(c);m=(x0+x1)/2
  certify(va,ca,x0,m,y0,y1,dx+1,dy);certify(vb,cb,m,x1,y0,y1,dx+1,dy)
 else:
  va,vb=ssplit(v);ca,cb=ssplit(c);m=(y0+y1)/2
  certify(va,ca,x0,x1,y0,m,dx,dy+1);certify(vb,cb,x0,x1,m,y1,dx,dy+1)
# The right chart starts exactly at 15/16. Distinct authenticated mode tail.
configure(47,F(1,16))
J=N+1;aa=A1*A1/4
rr=aa*U*F(J+6,J+5)**2/F((J+1)*(J+3))
TAU=F(48,5)*31000000*(J+5)**2*U**(J-1)*aa**J/(factorial(J)*factorial(J+2)*(1-rr))
assert 0<rr<1 and TAU<F(1,10**24)
v,c=compact_tensor()
certify(v,c,F(15,16),F(1),F(0),F(1))
print('COMPLETE_RIGHT_CHART',round(time.monotonic()-t0,2),flush=True)
del v,c
configure(114,F(1))
n=2*(N+1);rr=A1*A1/F((n+1)*(n+2))*F(n+6,n+4)**5
TAU=A1**n*(n+4)**5/(factorial(n)*(1-rr))
assert 0<rr<F(1,12) and TAU<F(1,10**17)
v,c=compact_tensor()
certify(v,c,F(0),F(1),F(0),F(1),global_chart=True)
print('PASS_COMPACT_FULL_SLAB_WITH_KNOWN_PANEL',A0,A1,visits,counts,round(time.monotonic()-t0,2),flush=True)

```

## compact.py

```python
import sys, resource, time, ctypes as ct
from fractions import Fraction as F
from math import comb, factorial, lcm
from pathlib import Path
sys.dont_write_bytecode=True
P=(Path(__file__).resolve().parent.parent / 'ht-dn-linked-native-source-fifty-six-to-sixty-four')
sys.path.insert(0,str(P))
from base import modes_bern
resource.setrlimit(resource.RLIMIT_AS,(384<<20,384<<20))
N=114; D=2*N+2; U=F(5,16); AP=1; AQ=5; L=2*D+1; S0=1<<192
t0=time.monotonic()
C=[[comb(j,i) for i in range(j+1)] for j in range(D+2)]
C2=[comb(2*D,i) for i in range(2*D+1)]
def left(q):
 d=len(q);return [v*F(d-i,d) for i,v in enumerate(q)]+[F(0)]
def right(q):
 d=len(q);return [F(0)]+[v*F(i,d) for i,v in enumerate(q,1)]
def der(q):
 d=len(q)-1;return [d*(b-a) for a,b in zip(q,q[1:])]
def Xmul(q):
 return [a+(1-U)*b for a,b in zip(right(q),left(q))]
def elev(b,j):
 d=len(b)-1;w=A0**(2*j)/factorial(2*j);a=[v*C[d][i]*w for i,v in enumerate(b)]
 Q=lcm(*(v.denominator for v in a));aa=[int(Q*v) for v in a]
 return [(S0*sum(aa[k]*C[D-d][i-k] for k in range(max(0,i-D+d),min(d,i)+1)))//(Q*C[D][i]) for i in range(D+1)]
def wleft(v):return v+[0]
def wright(v):return [0]+v
def wder(v):
 d=len(v)-1;return [(i+1)*v[i+1]-(d-i)*v[i] for i in range(d)]
FF=[factorial(j) for j in range(2*N+6)]
def integer_native_auth(j,I):
 cf=[12*4**(j-l)*(j-l+1) for l in range(j+1)]
 tf=[FF[2*(j-l)+3]//(FF[j-l]*FF[j-l+1]) for l in range(j+1)]
 jf=[FF[j]//FF[l] for l in range(j+1)]
 def vip(p):
  out=0
  for l in range(j+1):
   a=p+l+1;b=p+2*l-1
   if not l: prod=1
   elif a>b:prod=p
   elif a>0:prod=p*(FF[b]//FF[a-1])
   elif b<0:prod=p*((-1)**(l-1))*(FF[-a]//FF[-b-1])
   else:prod=0
   out+=prod*jf[l]*((2*p+1)*tf[l]+cf[l])
  return out
 vals=[vip(-i) for i in range(j+2)]
 for k,x in enumerate(I):assert sum((-1)**i*C[k][i]*vals[i] for i in range(k+1))==6*FF[j]*x
 assert vip(1)==6*FF[j]*sum(I)
def mode_integer(j,auth=True):
 p,q=U.numerator,U.denominator
 d=2*j+1; nj=2*j+3;e=j+1
 A=[1]
 for r in range(e):
  a,rem=divmod((3*r+e+8)*A[r]-(2*r+2*e+6)*(A[r-1] if r else 0),r+1)
  assert rem==0;A.append(a)
 def a(r):return A[r] if r>=0 else 0
 def b(r):return a(r)-2*a(r-1)
 I=[k*(a(e-k)+b(e-k))+a(e-k-1)+2*b(e-k-1) for k in range(e+1)]
 assert min(I)>0
 integer_native_auth(j,I)
 M=[I[k]*C[nj][k] for k in range(e+1)]
 Q=5*4**j*factorial(nj)
 if auth and (j<=7 or j in {31,62,88,111,N}):
  raw=modes_bern(j);assert len(raw)==d+1
  assert all(raw[k]*C[d][k]/factorial(2*j)==F(24*M[k] if k<=e else 0,Q) for k in range(d+1))
 pp=[p**k for k in range(d+1)];qp=[q**k for k in range(d+2)];rp=[(q-p)**k for k in range(d+1)]
 M=[v*pp[d-k] for k,v in enumerate(M)]
 w=[qp[d-i]*sum(M[k]*C[k][i-d+k]*rp[i-d+k] for k in range(max(0,d-i),e+1))
    for i in range(d+1)][::-1]
 assert min(w)>=0 and max(w)>0
 pp=[AP**k for k in range(d+1)]; qp2=[AQ**k for k in range(d+1)];rp=[(AQ-AP)**k for k in range(d+1)]
 w=[qp2[d-i]*sum(w[k]*C[d-k][i-k]*pp[k]*rp[i-k] for k in range(i+1)) for i in range(d+1)]
 XD=q*AQ; X0=(q-p)*AQ; X1=X0+p*AP; DEL=X1-X0
 def Xmul(v):return [X0*l+X1*r for l,r in zip(wleft(v),wright(v))]
 def Umul(v):return [(XD-X0)*l+(XD-X1)*r for l,r in zip(wleft(v),wright(v))]
 B=[DEL*v for v in Umul(w)]
 V=[DEL*(a-2*b)+c for a,b,c in zip(Umul(w),Xmul(w),Xmul(Umul(wder(w))))]
 den=Q*qp[d]*qp2[d]*XD*DEL*A0.denominator**(2*j); num=S0*24*A0.numerator**(2*j)
 def wel(v):
  h=len(v)-1
  return [(num*sum(v[k]*C[D-h][ii-k] for k in range(max(0,ii-D+h),min(h,ii)+1)))//(den*C[D][ii]) for ii in range(D+1)]
 return [wel(v) for v in (V,wder(V),B,wder(B))]
def mode_fraction(j):
 row=modes_bern(j);d=len(row)-1
 c=[row[k]*C[d][k] for k in range(d+1) if row[k]]
 up=[U**k for k in range(d+1)]; vp=[(1-U)**k for k in range(d+1)]
 q=[sum(c[k]*up[d-k]*F(C[k][i-d+k],C[d][i])*vp[i-d+k]
         for k in range(max(0,d-i),len(c))) for i in range(d+1)][::-1]
 cut=F(AP,AQ);lq=[q[0]]
 while len(q)>1:
  q=[(1-cut)*a+cut*b for a,b in zip(q,q[1:])];lq.append(q[0])
 q=lq;x0=1-U;x1=x0+U*cut;delta=x1-x0
 def xm(v):return [x0*a+x1*b for a,b in zip(left(v),right(v))]
 def um(v):return [(1-x0)*a+(1-x1)*b for a,b in zip(left(v),right(v))]
 B=um(q);V=[a-2*b+c/delta for a,b,c in zip(B,xm(q),xm(um(der(q))))]
 return [elev(x,j) for x in (V,der(V),B,der(B))]
def modes():
 fields=[[] for _ in range(4)]
 for j in range(N+1):
  rr=mode_integer(j)
  if j<=7 or j in {31,62,88,111,N}: assert rr==mode_fraction(j)
  for dst,row in zip(fields,rr):dst.append(row)
 return fields
class Z(ct.Structure):
 _fields_=[('alloc',ct.c_int),('size',ct.c_int),('d',ct.c_void_p)]
lib=ct.CDLL('libgmp.so.10')
def fn(n,args,restype=None):
 f=getattr(lib,'__gmpz_'+n);f.argtypes=args;f.restype=restype;return f
zinit=fn('init',[ct.POINTER(Z)]);zclear=fn('clear',[ct.POINTER(Z)])
zimport=fn('import',[ct.POINTER(Z),ct.c_size_t,ct.c_int,ct.c_size_t,ct.c_int,ct.c_size_t,ct.c_void_p])
zexport=fn('export',[ct.c_void_p,ct.POINTER(ct.c_size_t),ct.c_int,ct.c_size_t,ct.c_int,ct.c_size_t,ct.POINTER(Z)],ct.c_void_p)
zsize=fn('sizeinbase',[ct.POINTER(Z),ct.c_int],ct.c_size_t)
zmul=fn('mul',[ct.POINTER(Z),ct.POINTER(Z),ct.POINTER(Z)])
zadd=fn('addmul',[ct.POINTER(Z),ct.POINTER(Z),ct.POINTER(Z)])
zsub=fn('sub',[ct.POINTER(Z),ct.POINTER(Z),ct.POINTER(Z)])
zplus=fn('add',[ct.POINTER(Z),ct.POINTER(Z),ct.POINTER(Z)])
zlo=fn('fdiv_r_2exp',[ct.POINTER(Z),ct.POINTER(Z),ct.c_ulong])
BANK=48
def mul(A,B):
 MA=[max(map(abs,r)) for r in A];MB=[max(map(abs,r)) for r in B]
 values=[[0]*L for _ in range(N+1)]
 def imp(data):
  a=Z();zinit(a);zimport(a,len(data),-1,1,0,0,(ct.c_char*len(data)).from_buffer(data));return a
 def block(A,B,eN):
  WA=max(abs(v)*C[D][i] for row in A for i,v in enumerate(row))
  WB=max(abs(v)*C[D][i] for row in B for i,v in enumerate(row))
  T=min(len(A),len(B))*(D+1)*WA*WB
  if not T:
   assert (WA==0 and all(v==0 for row in A for v in row)) or (WB==0 and all(v==0 for row in B for v in row))
   return None,0,0
  width=(T.bit_length()+8)//8
  assert (1<<(8*width))>2*T
  def pack(A):
   pa=bytearray(len(A)*L*width);ma=bytearray(len(pa))
   for n,row in enumerate(A):
    for i,v in enumerate(row):
     if v:
      k=(n*L+i)*width
      (pa if v>=0 else ma)[k:k+width]=int(abs(v)*C[D][i]).to_bytes(width,'little')
   a,b=imp(pa),imp(ma);zsub(a,a,b);zclear(b);return a
  a,b=pack(A),pack(B);z=Z();zinit(z);zmul(z,a,b);zclear(a);zclear(b)
  slots=eN*L
  off=imp(bytearray(T.to_bytes(width,'little'))*slots)
  zplus(z,z,off);zclear(off)
  zlo(z,z,slots*width*8)
  data=bytearray(slots*width);count=ct.c_size_t()
  zexport((ct.c_char*len(data)).from_buffer(data),ct.byref(count),-1,1,0,0,z)
  zclear(z)
  assert count.value<=len(data)
  return data,width,T
 for aj in range(0,N+1,BANK):
  A0=A[aj:aj+BANK]
  for bj in range(0,N+1-aj,BANK):
   B0=B[bj:bj+BANK];offset=aj+bj
   extent=min(len(A0)+len(B0)-1,N+1-offset)
   raw,w,t=block(A0,B0,extent)
   if raw is None:continue
   for n in range(extent):
    row=values[n+offset];k=n*L*w
    for i in range(L):
     row[i]+=int.from_bytes(raw[k:k+w],'little')-t;k+=w
   del raw
 for n in [0,min(N,3),N]:
  for i in [0,D,2*D]:
   v=sum(A[j][k]*B[n-j][i-k]*C[D][k]*C[D][i-k] for j in range(n+1)
        for k in range(max(0,i-D),min(D,i)+1))
   assert v==values[n][i]
 for n,row in enumerate(values):
  E=sum(MA[j]+MB[n-j]+1 for j in range(n+1))
  for i,v in enumerate(row):
   a=C2[i];row[i]=(v//a-E,-(-v//a)+E)
 return values
def split(row,num=1,den=2):
 left=[row[0]];right=[row[-1]]
 while len(row)>1:
  row=[(((den-num)*a[0]+num*b[0])//den,-(-((den-num)*a[1]+num*b[1])//den)) for a,b in zip(row,row[1:])]
  left.append(row[0]);right.append(row[-1])
 return left,right[::-1]
A0,A1=map(F,sys.argv[1:3]); NG,NR,K=map(int,sys.argv[3:6]); H=A1-A0
def ceil(x):return -((-x.numerator)//x.denominator)
def src_weights():
 taylor=[[F(comb(2*j,k))*(H/A0)**k if k<=2*j else F(0) for k in range(K+1)] for j in range(N+1)]
 R=[(A1/A0)**(2*j)-sum(taylor[j]) for j in range(N+1)]
 assert min(R)>=0 and R[0]==0
 W=[[sum(taylor[j][k]*F(comb(a,k),comb(K,k)) for k in range(a+1)) for j in range(N+1)] for a in range(K+1)]
 assert all(W[0][j]==1 and W[K][j]+R[j]==(A1/A0)**(2*j) for j in range(N+1))
 return W,R
def tensor(fields):
 W,R=src_weights();Qt=lcm(*(v.denominator for v in R), (S0*TAU).denominator)
 Ti=[int(v*Qt) for v in R];taui=int(S0*TAU*Qt)
 QW=[lcm(*(v.denominator for v in row)) for row in W]
 Wi=[[int(QW[a]*v) for v in row] for a,row in enumerate(W)]
 tensors=[]
 for F0 in fields:
  E=[-(-(taui+sum(t*max(abs(row[i]),abs(row[i]+1)) for t,row in zip(Ti,F0)))//Qt) for i in range(D+1)]
  out=[]
  for a,w in enumerate(Wi):
   den=QW[a]; su=sum(w)
   row=[]
   for i,e in enumerate(E):
    x=sum(c*v[i] for c,v in zip(w,F0))
    row.append((x//den-e,-(-(x+su)//den)+e))
   out.append(row)
  for a in (0,K//2,K):
   for i in (0,D//2,D):
    WW=[sum(F(comb(2*j,k)*comb(a,k),comb(K,k))*(H/A0)**k
       for k in range(min(a,2*j)+1)) for j in range(N+1)]
    lo=sum(x*row[i] for x,row in zip(WW,F0)); hi=sum(x*(row[i]+1) for x,row in zip(WW,F0))
    e=S0*TAU+sum(t*max(abs(v[i]),abs(v[i]+1)) for t,v in zip(R,F0))
    assert out[a][i]==(lo.numerator//lo.denominator-ceil(e),ceil(hi)+ceil(e))
  tensors.append(out)
 print('SOURCE_TAYLOR_BERNSTEIN_DIRECT_RATIONAL_ANCHORS_PASS',K,'fields',len(tensors),flush=True)
 return tensors
def conv2(P,Q):
 rows=len(P);pitch=2*D+1
 w0=max(abs(v) for row in P for v in row);w1=max(abs(v) for row in Q for v in row)
 T=rows*(D+1)*w0*w1
 if not T:
  assert (w0==0 and all(v==0 for row in P for v in row)) or (w1==0 and all(v==0 for row in Q for v in row))
  return [[0]*pitch for _ in range(2*rows-1)]
 w=(T.bit_length()+8)//8; assert 1<<(8*w)>2*T
 def imp(data):
  z=Z();zinit(z);zimport(z,len(data),-1,1,0,0,(ct.c_char*len(data)).from_buffer(data));return z
 def pack(P):
  p=bytearray(rows*pitch*w);m=bytearray(len(p))
  for a,row in enumerate(P):
   for i,v in enumerate(row):
    if v:
     k=(a*pitch+i)*w
     (p if v>0 else m)[k:k+w]=abs(v).to_bytes(w,'little')
  a,b=imp(p),imp(m);zsub(a,a,b);zclear(b);return a
 slots=(2*rows-1)*pitch
 a,b=pack(P),pack(Q);z=Z();zinit(z);zmul(z,a,b);zclear(a);zclear(b)
 off=imp(bytearray(T.to_bytes(w,'little'))*slots);zplus(z,z,off);zclear(off)
 data=bytearray(w*slots);count=ct.c_size_t()
 zexport((ct.c_char*len(data)).from_buffer(data),ct.byref(count),-1,1,0,0,z);zclear(z)
 assert count.value<=len(data)
 z=data
 out=[]
 for a in range(2*rows-1):
  out.append([int.from_bytes(z[(a*pitch+i)*w:(a*pitch+i+1)*w],'little')-T for i in range(pitch)])
 for a,i in [(0,0),(rows-1,D),(2*rows-2,2*D)]:
  v=sum(P[b][j]*Q[a-b][i-j] for b in range(max(0,a-rows+1),min(rows-1,a)+1)
    for j in range(max(0,i-D),min(D,i)+1))
  assert v==out[a][i]
 return out
def tensor_product(X,Y):
 XR,YR=X,Y
 def prep(X):
  C0=[]; R0=[]
  for a,row in enumerate(X):
   c=[(lo+hi)//2 for lo,hi in row]
   weight=[comb(K,a)*C[D][i] for i in range(D+1)]
   C0.append([w*v for w,v in zip(weight,c)])
   R0.append([w*(pair[1]-v) for w,pair,v in zip(weight,row,c)])
  return C0,R0
 X,A=prep(X);Y,B=prep(Y);Xp=[[abs(v) for v in row] for row in X];Yp=[[abs(v) for v in row] for row in Y]
 P=conv2(X,Y)
 E1,E2,E3=conv2(Xp,B),conv2(A,Yp),conv2(A,B)
 out=[]
 for a in range(2*K+1):
  row=[]
  for i,x in enumerate(P[a]):
   er=E1[a][i]+E2[a][i]+E3[a][i]
   den=S0*comb(2*K,a)*C2[i]
   row.append(((x-er)//den,-(-(x+er)//den)))
  out.append(row)
 for a,i in ((0,0),(K,D),(2*K,2*D)):
  mid=F(0);err=F(0)
  for b in range(max(0,a-K),min(K,a)+1):
   for j in range(max(0,i-D),min(D,i)+1):
    x0,x1=XR[b][j];y0,y1=YR[a-b][i-j]
    x=(x0+x1)//2;y=(y0+y1)//2;rx=x1-x;ry=y1-y
    w=F(comb(K,b)*comb(K,a-b)*C[D][j]*C[D][i-j],S0*comb(2*K,a)*C2[i])
    mid+=w*x*y;err+=w*(abs(x)*ry+rx*abs(y)+rx*ry)
  assert out[a][i]==((mid-err).numerator//(mid-err).denominator,ceil(mid+err))
 return out
LIMIT=256
def configure(n,u,ap=1,aq=1):
 global N,D,U,AP,AQ,L,C,C2,FF
 N=n;D=2*N+2;U=u;AP=ap;AQ=aq;L=2*D+1
 C=[[comb(j,i) for i in range(j+1)] for j in range(D+2)]
 C2=[comb(2*D,i) for i in range(2*D+1)]
 FF=[factorial(j) for j in range(2*N+6)]
def compact_tensor():
 fields=modes()
 print('AUTHENTIC_CHART_FIELDS',N+1,U,round(time.monotonic()-t0,2),flush=True)
 V,Vp,B,Bp=tensor(fields)
 p,q=tensor_product(Vp,B),tensor_product(V,Bp)
 C0=[[(l0-h1,h0-l1) for (l0,h0),(l1,h1) in zip(r,s)] for r,s in zip(p,q)]
 return V,C0
def xsplit(M):return tuple(list(w) for w in zip(*(split(row) for row in M)))
def ssplit(M):
  L,R=zip(*(split(list(col)) for col in zip(*M)));return list(zip(*L)),list(zip(*R))
visits=0;counts={'V+':0,'C-':0,'known':0}
def certify(v,c,x0,x1,y0,y1,dx=0,dy=0,global_chart=False):
 global visits
 visits+=1
 if visits>LIMIT:
  print('UNRESOLVED_TENSOR_VISIT_CAP',x0,x1,y0,y1,dx,dy,flush=True);raise SystemExit(2)
 # Explicitly separate the two already handled shape domains before any global assertion.
 if global_chart:
  if x0>=F(15,16):
   counts['known']+=1;return
  if x1>F(15,16):
   vl,vr=xsplit(v);cl,cr=xsplit(c);mid=(x0+x1)/2
   certify(vl,cl,x0,mid,y0,y1,dx+1,dy,True);certify(vr,cr,mid,x1,y0,y1,dx+1,dy,True);return
 low=min(l for row in v for l,h in row);high=max(h for row in c for l,h in row)
 if low>0 or high<0:
  tag='V+' if low>0 else 'C-';counts[tag]+=1
  print('CELL',tag,x0,x1,y0,y1,flush=True);return
 if dx>=8 and dy>=5:
  print('UNRESOLVED_TENSOR_BOX',x0,x1,y0,y1,dx,dy,'V_lower',low,'C_upper',high,flush=True);raise SystemExit(2)
 if dx<8 and (dy>=5 or dx<=dy+4):
  va,vb=xsplit(v);ca,cb=xsplit(c);m=(x0+x1)/2
  certify(va,ca,x0,m,y0,y1,dx+1,dy);certify(vb,cb,m,x1,y0,y1,dx+1,dy)
 else:
  va,vb=ssplit(v);ca,cb=ssplit(c);m=(y0+y1)/2
  certify(va,ca,x0,x1,y0,m,dx,dy+1);certify(vb,cb,x0,x1,m,y1,dx,dy+1)
# The right chart starts exactly at 15/16. Distinct authenticated mode tail.
configure(NR,F(1,16))
J=N+1;aa=A1*A1/4
rr=aa*U*F(J+6,J+5)**2/F((J+1)*(J+3))
TAU=F(48,5)*31000000*(J+5)**2*U**(J-1)*aa**J/(factorial(J)*factorial(J+2)*(1-rr))
assert 0<rr<1 and TAU<F(1,10**24)
v,c=compact_tensor()
certify(v,c,F(15,16),F(1),F(0),F(1))
print('COMPLETE_RIGHT_CHART',round(time.monotonic()-t0,2),flush=True)
del v,c
configure(NG,F(1))
n=2*(N+1);rr=A1*A1/F((n+1)*(n+2))*F(n+6,n+4)**5
TAU=A1**n*(n+4)**5/(factorial(n)*(1-rr))
assert 0<rr<F(1,12) and TAU<F(1,10**17)
v,c=compact_tensor()
certify(v,c,F(0),F(1),F(0),F(1),global_chart=True)
print('PASS_COMPACT_FULL_SLAB',A0,A1,visits,counts,round(time.monotonic()-t0,2),flush=True)

```
