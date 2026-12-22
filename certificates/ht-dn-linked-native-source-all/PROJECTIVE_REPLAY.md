# Portable replay sources for the all-source positive linked DN certificate

Save the blocks under their displayed filenames alongside this document in `certificates/ht-dn-linked-native-source-all/`. The portable copies use repository-relative dependencies, and the compact projective bridge accepts exactly the six verified shape and truncation configurations described in the certificate. The original fixed inputs passed an independent exact replay in each range; these packaging changes were separately syntax-checked.

## projective86.py

```python
import sys, resource, time, ctypes as ct
from fractions import Fraction as F
from math import comb, factorial, lcm
from functools import lru_cache
from pathlib import Path
sys.dont_write_bytecode=True
P=(Path(__file__).resolve().parent.parent / 'ht-dn-linked-native-source-fifty-six-to-sixty-four')
sys.path.insert(0,str(P))
from base import modes_bern
resource.setrlimit(resource.RLIMIT_AS,(384<<20,384<<20))
resource.setrlimit(resource.RLIMIT_CPU,(95,100))
N,p,q,AP,AQ=map(int,sys.argv[1:6]); D=2*N+2; U=F(p,q); L=2*D+1; S0=1<<192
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
 d=len(b)-1;w=F(7396**j,factorial(2*j));a=[v*C[d][i]*w for i,v in enumerate(b)]
 Q=lcm(*(v.denominator for v in a));aa=[int(Q*v) for v in a]
 return [(S0*sum(aa[k]*C[D-d][i-k] for k in range(max(0,i-D+d),min(d,i)+1)))//(Q*C[D][i]) for i in range(D+1)]
def wleft(v):return v+[0]
def wright(v):return [0]+v
def wder(v):
 d=len(v)-1;return [(i+1)*v[i+1]-(d-i)*v[i] for i in range(d)]
FF=[factorial(j) for j in range(2*N+6)]
def integer_native_auth_old(j,I):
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
def mode_integer_old(j,auth=True):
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
 integer_native_auth_old(j,I)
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
 den=Q*qp[d]*qp2[d]*XD*DEL; num=S0*24*7396**j
 def wel(v):
  h=len(v)-1
  return [(num*sum(v[k]*C[D-h][ii-k] for k in range(max(0,ii-D+h),min(h,ii)+1)))//(den*C[D][ii]) for ii in range(D+1)]
 return [wel(v) for v in (V,wder(V),B,wder(B))]
@lru_cache(None)
def signed_W(p,l):
 a=p+l+1;b=p+2*l-1
 if not l:return 1
 if a>b:return p
 if a>0:return p*(FF[b]//FF[a-1])
 if b<0:return p*((-1)**(l-1))*(FF[-a]//FF[-b-1])
 return 0
def integer_native_auth(j,I):
 cf=[12*4**(j-l)*(j-l+1)*(FF[j]//FF[l]) for l in range(j+1)]
 tf=[(FF[2*(j-l)+3]//(FF[j-l]*FF[j-l+1]))*(FF[j]//FF[l]) for l in range(j+1)]
 def vip(p):
  return sum(signed_W(p,l)*((2*p+1)*tf[l]+cf[l]) for l in range(j+1))
 vals=[vip(-i) for i in range(j+2)]
 for k,x in enumerate(I):assert sum((-1)**i*C[k][i]*vals[i] for i in range(k+1))==6*FF[j]*x
 assert vip(1)==6*FF[j]*sum(I)
def iconv(a,b,n=None):
 full=len(a)+len(b)-1
 if n is None:n=full
 assert 0<n<=full
 if len(a)*len(b)<=400:
  return [sum(a[j]*b[i-j] for j in range(max(0,i-len(b)+1),min(i,len(a)-1)+1)) for i in range(n)]
 am=max(map(abs,a));bm=max(map(abs,b))
 if not am or not bm:return [0]*n
 T=min(len(a),len(b))*am*bm
 w=(T.bit_length()+8)//8
 assert (1<<(8*w))>2*T
 def imp(x):
  z=Z();zinit(z);zimport(z,len(x),-1,1,0,0,(ct.c_char*len(x)).from_buffer(x));return z
 def pack(x):
  p=bytearray().join(max(v,0).to_bytes(w,'little') for v in x)
  m=bytearray().join(max(-v,0).to_bytes(w,'little') for v in x)
  z,r=imp(p),imp(m);zsub(z,z,r);zclear(r);return z
 p,q=pack(a),pack(b);z=Z();zinit(z);zmul(z,p,q);zclear(p);zclear(q)
 Q=imp(bytearray(T.to_bytes(w,'little'))*n);zplus(z,z,Q);zclear(Q)
 zlo(z,z,w*n*8)
 out=bytearray(w*n);cnt=ct.c_size_t()
 zexport((ct.c_char*len(out)).from_buffer(out),ct.byref(cnt),-1,1,0,0,z);zclear(z)
 assert cnt.value<=len(out)
 r=[int.from_bytes(out[i*w:(i+1)*w],'little')-T for i in range(n)]
 for i in {0,n//2,n-1}:
  assert r[i]==sum(a[j]*b[i-j] for j in range(max(0,i-len(b)+1),min(i,len(a)-1)+1))
 return r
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
 pq=iconv([M[k]*pp[d-k]*FF[k] for k in range(e,-1,-1)],[rp[k]*(FF[e]//FF[k]) for k in range(e+1)],e+1)
 w=[]
 for l in range(e+1):
  val,rem=divmod(pq[e-l],FF[l]*FF[e]);assert rem==0
  w.append(val*qp[l])
 w.extend([0]*(d-e))
 assert min(w)>=0 and max(w)>0
 pp=[AP**k for k in range(d+1)]; qp2=[AQ**k for k in range(d+1)];rp=[(AQ-AP)**k for k in range(d+1)]
 pq=iconv([w[k]*pp[k]*FF[d-k] for k in range(d+1)],[rp[k]*(FF[d]//FF[k]) for k in range(d+1)],d+1)
 w=[]
 for i,val in enumerate(pq):
  val,rem=divmod(val,FF[d-i]*FF[d]);assert rem==0
  w.append(qp2[d-i]*val)
 XD=q*AQ; X0=(q-p)*AQ; X1=X0+p*AP; DEL=X1-X0
 def Xmul(v):return [X0*l+X1*r for l,r in zip(wleft(v),wright(v))]
 def Umul(v):return [(XD-X0)*l+(XD-X1)*r for l,r in zip(wleft(v),wright(v))]
 B=[DEL*v for v in Umul(w)]
 V=[DEL*(a-2*b)+c for a,b,c in zip(Umul(w),Xmul(w),Xmul(Umul(wder(w))))]
 den=Q*qp[d]*qp2[d]*XD*DEL; num=S0*24*7396**j
 def wel(v):
  h=len(v)-1; elev=iconv(v,C[D-h])
  assert len(elev)==D+1
  return [(num*x)//(den*C[D][i]) for i,x in enumerate(elev)]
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
def project(C0):
 # beta[a]=a!/(N!)^2 * convolution(c[N-d]*(N-d)!, N!/h!)[a].
 fac=[factorial(i) for i in range(N+1)]
 kernel=[fac[N]//fac[h] for h in range(N+1)]
 denom=[fac[N]*(fac[N]//fac[a]) for a in range(N+1)]
 pitch=2*N+1; out=[[None]*L for _ in range(N+1)]
 def zi(data):
  z=Z();zinit(z);zimport(z,len(data),-1,1,0,0,(ct.c_char*len(data)).from_buffer(data));return z
 def ze(z,needed):
  size=max(needed,(zsize(z,2)+7)//8)
  b=bytearray(size); c=ct.c_size_t()
  zexport((ct.c_char*len(b)).from_buffer(b),ct.byref(c),-1,1,0,0,z)
  return b
 for lo in range(0,L,24):
  hi=min(lo+24,L)
  bank=[[C0[N-d][i][side]*fac[N-d] for d in range(N+1)] for i in range(lo,hi) for side in range(2)]
  mx=max(abs(v) for seq in bank for v in seq)
  width=((mx*fac[N]*(N+1)).bit_length()+8)//8
  p=bytearray(pitch*len(bank)*width);m=bytearray(len(p))
  for i,seq in enumerate(bank):
   for d,v in enumerate(seq):
    if v:
     k=(i*pitch+d)*width
     (p if v>0 else m)[k:k+width]=abs(v).to_bytes(width,'little')
  kb=bytearray().join(k.to_bytes(width,'little') for k in kernel)
  a,b,c=zi(p),zi(m),zi(kb)
  zp=Z(); zm=Z();zinit(zp);zinit(zm)
  zmul(zp,a,c);zmul(zm,b,c)
  pd,md=ze(zp,len(p)),ze(zm,len(p))
  for zz in (a,b,c,zp,zm):zclear(zz)
  def get(i,d):
   k=(i*pitch+d)*width
   return int.from_bytes(pd[k:k+width],'little')-int.from_bytes(md[k:k+width],'little')
  for i in range(lo,hi):
   z=2*(i-lo)
   for aa in range(N+1):
    D0=denom[aa];out[aa][i]=(get(z,aa)//D0,-(-get(z+1,aa)//D0))
 assert out[0]==C0[N]
 Q=lcm(*C[N]); sc=[Q//x for x in C[N]]
 for i in [0,D,2*D]:
  for a in range(N+1):
   w=[C[a][d]*sc[d] for d in range(a+1)]
   assert out[a][i]==(sum(w[d]*C0[N-d][i][0] for d in range(a+1))//Q,
     -(-sum(w[d]*C0[N-d][i][1] for d in range(a+1))//Q))
 print('PROJECTIVE_PACKED_FRACTION_PARITY',round(time.monotonic()-t0,2),flush=True)
 return out
def restrict_src_right(rows):
 num,den=1849,3136;q=F(num,den);R=[]
 for i,col in enumerate(zip(*rows)):
  rr=split(list(col),num,den)[1]
  if i in (0,D,2*D):
   for side in (0,1):
    v=[F(pair[side]) for pair in col]; vv=list(v); exact=[vv[-1]]
    while len(vv)>1:
     vv=[(1-q)*a+q*b for a,b in zip(vv,vv[1:])];exact.append(vv[-1])
    exact.reverse()
    assert all(pair[0]<=x<=pair[1] for pair,x in zip(rr,exact))
    def ev(a,z0):return sum(C[N][j]*x*z0**j*(1-z0)**(N-j) for j,x in enumerate(a))
    for u0 in (F(0),F(1,2),F(1)):
     assert ev(exact,u0)==ev(v,q+(1-q)*u0)
  R.append(rr)
 print('RATIONAL_PROJECTIVE_RIGHT_1849_3136_ENDPOINT_MIDPOINT_PARITY',flush=True)
 return list(zip(*R))
def cover(rows):
 # Global X chart X in [31/32,1], left half gives desired [31/32,63/64].
 rows=rows
 todo=[(rows,0,F(0),F(1))];leaves=0;count=0
 while todo:
  rows,dep,a,b=todo.pop();count+=1
  if max(v[1] for r in rows for v in r)<0: leaves+=1;continue
  if dep>=6 or count>=48: print('FIRST_NONPASS',dep,a,b,leaves,flush=True);return False
  l,r=zip(*(split(list(column)) for column in zip(*rows)))
  todo.append((list(zip(*r)),dep+1,(a+b)/2,b));todo.append((list(zip(*l)),dep+1,a,(a+b)/2))
 print('PASS_PROJECTIVE_NATIVE',N,D,'visits',count,'leaves',leaves,flush=True)
 return True
V,Vp,B,Bp=modes()
print('INTEGER_SIGNED_AUTH_ALL_NATIVE_FRACTION_PARITY_ANCHORS',N+1,flush=True)
print('NATIVE_AUTHENTIC_MODES',N+1,'seconds',round(time.monotonic()-t0,2),flush=True)
left,right=mul(Vp,B),mul(V,Bp)
print('PACKED_TRUNCATED_PRODUCTS',round(time.monotonic()-t0,2),flush=True)
K=[[(a[0]-b[1],a[1]-b[0]) for a,b in zip(r,s)] for r,s in zip(left,right)]
rows=restrict_src_right(project(K))
print('PHYSICAL_BEFORE_COVER_RSS_KIB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'seconds',round(time.monotonic()-t0,2),flush=True)
ok=cover(rows)
print('PHYSICAL_FINAL_RSS_KIB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'seconds',round(time.monotonic()-t0,2),flush=True)
sys.exit(0 if ok else 2)

```

## projective112.py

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
N,p,q,AP,AQ=map(int,sys.argv[1:6]); D=2*N+2; U=F(p,q); L=2*D+1; S0=1<<192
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
 d=len(b)-1;w=F(12544**j,factorial(2*j));a=[v*C[d][i]*w for i,v in enumerate(b)]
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
 den=Q*qp[d]*qp2[d]*XD*DEL; num=S0*24*12544**j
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
def project(C0):
 # beta[a]=a!/(N!)^2 * convolution(c[N-d]*(N-d)!, N!/h!)[a].
 fac=[factorial(i) for i in range(N+1)]
 kernel=[fac[N]//fac[h] for h in range(N+1)]
 denom=[fac[N]*(fac[N]//fac[a]) for a in range(N+1)]
 pitch=2*N+1; out=[[None]*L for _ in range(N+1)]
 def zi(data):
  z=Z();zinit(z);zimport(z,len(data),-1,1,0,0,(ct.c_char*len(data)).from_buffer(data));return z
 def ze(z,needed):
  size=max(needed,(zsize(z,2)+7)//8)
  b=bytearray(size); c=ct.c_size_t()
  zexport((ct.c_char*len(b)).from_buffer(b),ct.byref(c),-1,1,0,0,z)
  return b
 for lo in range(0,L,24):
  hi=min(lo+24,L)
  bank=[[C0[N-d][i][side]*fac[N-d] for d in range(N+1)] for i in range(lo,hi) for side in range(2)]
  mx=max(abs(v) for seq in bank for v in seq)
  width=((mx*fac[N]*(N+1)).bit_length()+8)//8
  p=bytearray(pitch*len(bank)*width);m=bytearray(len(p))
  for i,seq in enumerate(bank):
   for d,v in enumerate(seq):
    if v:
     k=(i*pitch+d)*width
     (p if v>0 else m)[k:k+width]=abs(v).to_bytes(width,'little')
  kb=bytearray().join(k.to_bytes(width,'little') for k in kernel)
  a,b,c=zi(p),zi(m),zi(kb)
  zp=Z(); zm=Z();zinit(zp);zinit(zm)
  zmul(zp,a,c);zmul(zm,b,c)
  pd,md=ze(zp,len(p)),ze(zm,len(p))
  for zz in (a,b,c,zp,zm):zclear(zz)
  def get(i,d):
   k=(i*pitch+d)*width
   return int.from_bytes(pd[k:k+width],'little')-int.from_bytes(md[k:k+width],'little')
  for i in range(lo,hi):
   z=2*(i-lo)
   for aa in range(N+1):
    D0=denom[aa];out[aa][i]=(get(z,aa)//D0,-(-get(z+1,aa)//D0))
 assert out[0]==C0[N]
 Q=lcm(*C[N]); sc=[Q//x for x in C[N]]
 for i in [0,D,2*D]:
  for a in range(N+1):
   w=[C[a][d]*sc[d] for d in range(a+1)]
   assert out[a][i]==(sum(w[d]*C0[N-d][i][0] for d in range(a+1))//Q,
     -(-sum(w[d]*C0[N-d][i][1] for d in range(a+1))//Q))
 print('PROJECTIVE_PACKED_FRACTION_PARITY',round(time.monotonic()-t0,2),flush=True)
 return out
def restrict_src_right(rows):
 num,den=196,625;q=F(num,den);R=[]
 for i,col in enumerate(zip(*rows)):
  rr=split(list(col),num,den)[1]
  if i in (0,D,2*D):
   for side in (0,1):
    v=[F(pair[side]) for pair in col]; vv=list(v); exact=[vv[-1]]
    while len(vv)>1:
     vv=[(1-q)*a+q*b for a,b in zip(vv,vv[1:])];exact.append(vv[-1])
    exact.reverse()
    assert all(pair[0]<=x<=pair[1] for pair,x in zip(rr,exact))
    def ev(a,z0):return sum(C[N][j]*x*z0**j*(1-z0)**(N-j) for j,x in enumerate(a))
    for u0 in (F(0),F(1,2),F(1)):
     assert ev(exact,u0)==ev(v,q+(1-q)*u0)
  R.append(rr)
 print('RATIONAL_PROJECTIVE_RIGHT_196_625_ENDPOINT_MIDPOINT_PARITY',flush=True)
 return list(zip(*R))
def cover(rows):
 # Global X chart X in [31/32,1], left half gives desired [31/32,63/64].
 rows=rows
 todo=[(rows,0,F(0),F(1))];leaves=0;count=0
 while todo:
  rows,dep,a,b=todo.pop();count+=1
  if max(v[1] for r in rows for v in r)<0: leaves+=1;continue
  if dep>=6 or count>=48: print('FIRST_NONPASS',dep,a,b,leaves,flush=True);return False
  l,r=zip(*(split(list(column)) for column in zip(*rows)))
  todo.append((list(zip(*r)),dep+1,(a+b)/2,b));todo.append((list(zip(*l)),dep+1,a,(a+b)/2))
 print('PASS_PROJECTIVE_NATIVE',N,D,'visits',count,'leaves',leaves,flush=True)
 return True
V,Vp,B,Bp=modes()
print('INTEGER_SIGNED_AUTH_ALL_NATIVE_FRACTION_PARITY_ANCHORS',N+1,flush=True)
print('NATIVE_AUTHENTIC_MODES',N+1,'seconds',round(time.monotonic()-t0,2),flush=True)
left,right=mul(Vp,B),mul(V,Bp)
print('PACKED_TRUNCATED_PRODUCTS',round(time.monotonic()-t0,2),flush=True)
K=[[(a[0]-b[1],a[1]-b[0]) for a,b in zip(r,s)] for r,s in zip(left,right)]
rows=project(K)
if len(sys.argv)>6:
 assert sys.argv[6]=='right'
 rows=restrict_src_right(rows)
sys.exit(0 if cover(rows) else 2)


```

## projective200.py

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
N,p,q,AP,AQ=map(int,sys.argv[1:6]); D=2*N+2; U=F(p,q); L=2*D+1; S0=1<<192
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
 d=len(b)-1;w=F(40000**j,factorial(2*j));a=[v*C[d][i]*w for i,v in enumerate(b)]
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
 den=Q*qp[d]*qp2[d]*XD*DEL; num=S0*24*40000**j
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
def project(C0):
 # beta[a]=a!/(N!)^2 * convolution(c[N-d]*(N-d)!, N!/h!)[a].
 fac=[factorial(i) for i in range(N+1)]
 kernel=[fac[N]//fac[h] for h in range(N+1)]
 denom=[fac[N]*(fac[N]//fac[a]) for a in range(N+1)]
 pitch=2*N+1; out=[[None]*L for _ in range(N+1)]
 def zi(data):
  z=Z();zinit(z);zimport(z,len(data),-1,1,0,0,(ct.c_char*len(data)).from_buffer(data));return z
 def ze(z,needed):
  size=max(needed,(zsize(z,2)+7)//8)
  b=bytearray(size); c=ct.c_size_t()
  zexport((ct.c_char*len(b)).from_buffer(b),ct.byref(c),-1,1,0,0,z)
  return b
 for lo in range(0,L,24):
  hi=min(lo+24,L)
  bank=[[C0[N-d][i][side]*fac[N-d] for d in range(N+1)] for i in range(lo,hi) for side in range(2)]
  mx=max(abs(v) for seq in bank for v in seq)
  width=((mx*fac[N]*(N+1)).bit_length()+8)//8
  p=bytearray(pitch*len(bank)*width);m=bytearray(len(p))
  for i,seq in enumerate(bank):
   for d,v in enumerate(seq):
    if v:
     k=(i*pitch+d)*width
     (p if v>0 else m)[k:k+width]=abs(v).to_bytes(width,'little')
  kb=bytearray().join(k.to_bytes(width,'little') for k in kernel)
  a,b,c=zi(p),zi(m),zi(kb)
  zp=Z(); zm=Z();zinit(zp);zinit(zm)
  zmul(zp,a,c);zmul(zm,b,c)
  pd,md=ze(zp,len(p)),ze(zm,len(p))
  for zz in (a,b,c,zp,zm):zclear(zz)
  def get(i,d):
   k=(i*pitch+d)*width
   return int.from_bytes(pd[k:k+width],'little')-int.from_bytes(md[k:k+width],'little')
  for i in range(lo,hi):
   z=2*(i-lo)
   for aa in range(N+1):
    D0=denom[aa];out[aa][i]=(get(z,aa)//D0,-(-get(z+1,aa)//D0))
 assert out[0]==C0[N]
 Q=lcm(*C[N]); sc=[Q//x for x in C[N]]
 for i in [0,D,2*D]:
  for a in range(N+1):
   w=[C[a][d]*sc[d] for d in range(a+1)]
   assert out[a][i]==(sum(w[d]*C0[N-d][i][0] for d in range(a+1))//Q,
     -(-sum(w[d]*C0[N-d][i][1] for d in range(a+1))//Q))
 print('PROJECTIVE_PACKED_FRACTION_PARITY',round(time.monotonic()-t0,2),flush=True)
 return out
def cover(rows):
 # Global X chart X in [31/32,1], left half gives desired [31/32,63/64].
 rows=rows
 todo=[(rows,0,F(0),F(1))];leaves=0;count=0
 while todo:
  rows,dep,a,b=todo.pop();count+=1
  if max(v[1] for r in rows for v in r)<0: leaves+=1;continue
  if dep>=6 or count>=48: print('FIRST_NONPASS',dep,a,b,leaves,flush=True);return False
  l,r=zip(*(split(list(column)) for column in zip(*rows)))
  todo.append((list(zip(*r)),dep+1,(a+b)/2,b));todo.append((list(zip(*l)),dep+1,a,(a+b)/2))
 print('PASS_PROJECTIVE_NATIVE',N,D,'visits',count,'leaves',leaves,flush=True)
 return True
V,Vp,B,Bp=modes()
print('INTEGER_SIGNED_AUTH_ALL_NATIVE_FRACTION_PARITY_ANCHORS',N+1,flush=True)
print('NATIVE_AUTHENTIC_MODES',N+1,'seconds',round(time.monotonic()-t0,2),flush=True)
left,right=mul(Vp,B),mul(V,Bp)
print('PACKED_TRUNCATED_PRODUCTS',round(time.monotonic()-t0,2),flush=True)
K=[[(a[0]-b[1],a[1]-b[0]) for a,b in zip(r,s)] for r,s in zip(left,right)]
sys.exit(0 if cover(project(K)) else 2)


```
