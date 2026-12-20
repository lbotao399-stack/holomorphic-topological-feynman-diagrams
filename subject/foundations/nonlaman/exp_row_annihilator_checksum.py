import numpy as np
p=65521; H=16; n=16
inv=lambda x:pow(int(x)%p,-1,p)
def matinv(X):
 m=len(X); A=np.hstack((X.copy()%p,np.eye(m,dtype=np.int64)))
 for i in range(m):
  j=next(j for j in range(i,m) if A[j,i])
  A[[i,j]]=A[[j,i]]; A[i]=(A[i]*inv(A[i,i]))%p
  C=A[:,i].copy(); C[i]=0; A=(A-C[:,None]*A[i,:])%p
 return A[:,m:]
mul=lambda a,b:np.convolve(a,b)%p
def add(a,b):
 c=np.zeros(max(len(a),len(b)),dtype=np.int64)
 c[:len(a)]+=a;c[:len(b)]+=b
 return c%p
def dx(a):return (a[1:]*np.arange(1,len(a)))%p if len(a)>1 else np.zeros(1,dtype=np.int64)
mon=lambda j:np.eye(1,j+1,j,dtype=np.int64)[0]
def col(c):return np.pad(c,(0,15-len(c)))
half=inv(2)
def data(h,k):
 ss=np.array([-1,0,h]); s2=mul(ss,ss); sp=dx(ss)
 g=[np.array([k-b-c,h+b*c,-k*h])%p for b,c in ((2,3),(1,3),(1,2))]
 f=mul(g[0],mul(g[1],g[2])); fp=dx(f)
 def fd(z):
  r=np.zeros(7,dtype=np.int64)
  for i in range(3):
   r=add(r,mul(z,mul(g[(i+1)%3],g[(i+2)%3])))
  return r
 def uv(j):
  v=mon(j)
  return col(mul(add(mul(dx(v),f),-half*mul(v,fp)),s2))
 def vv(j):
  v=mon(j)
  return col(mul(f,add(mul(add(mul(dx(v),f),half*mul(v,fp)),ss),-mul(mul(v,f),sp))))
 T=np.array([uv(j) for j in range(6)]+[vv(j) for j in range(2)]+[col(mul(f,mul(s2,mon(j)))) for j in range(5)]+[col(mul(f,mul(ss,mon(j)))) for j in range(2)]).T
 def right(ft,kflag):
  res=[]
  for j in range(7):
   m=mon(j if j<5 else j-5); b=mul(m,s2 if j<5 else ss)
   # With h derivative, B_t-2(B/S)S_t vanishes for ordinary rows and is -x^2*m for puncture rows.
   t=mul(f,-mul(mon(2),m)) if not kflag and j>=5 else np.zeros(1,dtype=np.int64)
   res.append(col(add(t,-half*mul(b,ft))))
  return np.array(res).T
 return T,right(fd(np.array([0,1,-k])%p),False),right(fd(np.array([1,0,-h])%p),True)
def jet(h,k):
 arr=[data(h+i,k)[:2] for i in range(8)]
 Ti=np.array([a[0] for a in arr]); Ni=np.array([a[1] for a in arr]); 
 ts=(VI@Ti.reshape(8,-1)).reshape(Ti.shape)%p
 ns=(VI@Ni.reshape(8,-1)).reshape(Ni.shape)%p
 X=[]; M=matinv(ts[0])
 for i in range(n):
  r=ns[i].copy() if i<8 else np.zeros_like(ns[0])
  for j in range(1,min(i+1,8)):r=(r-ts[j]@X[i-j])%p
  X.append((M@r)%p)
 Ak=(M@data(h,k)[2])[8:,:].T%p; Ak=(Ak-half*inv(k)*np.eye(7,dtype=np.int64))%p
 return np.asarray(X)[:,8:,:].transpose((0,2,1)),Ak
VI=matinv(np.array([[pow(i,j,p) for j in range(8)] for i in range(8)],dtype=np.int64))
def product(X,Y,N):
 return np.array([sum((X[j]@Y[i-j] for j in range(i+1)), start=np.zeros(X.shape[1:-1]+Y.shape[2:],dtype=np.int64))%p for i in range(N)])
def sc(p0,p1,P):
 R=(p0*P.copy())%p
 R[1:] = (R[1:]+p1*P[:-1])%p
 return R
def inputrows(h,k):
 B,A=jet(h,k)
 # raw g1*g2 including sign.
 G1=np.array([k-5,h+6,-h*k]);G2=np.array([k-4,h+3,-h*k]);Gd=np.array([0,1,-k])
 Q=np.zeros((n,5),dtype=np.int64)
 Q[:3]=np.array([-mul(G1,G2),-add(mul(Gd,G2),mul(G1,Gd)),-mul(Gd,Gd)])%p
 u=np.array([pow(-1,i,p)*pow(inv(h),i+1,p)%p for i in range(n)])
 def cv(a,b):return np.convolve(a,b)[:n]%p
 R=np.zeros((n,7),dtype=np.int64)
 R[:,2]=cv(Q[:,4],u); R[:,1]=cv(Q[:,3],u);R[:,0]=(cv(Q[:,2],u)+cv(R[:,2],u))%p
 R[:,5]=(Q[:,0]+R[:,0])%p;R[:,6]=(Q[:,1]+R[:,1])%p
 c=np.zeros((n,7),dtype=np.int64); c[:,:5]=(k*Q)%p
 def hd(c):
  m=len(c)-1
  return (c[1:]*np.arange(1,m+1)[:,None]+product(c,B,m))%p
 c1=hd(c);c2=hd(c1)
 r=(c[:-2]+4*sc(h,1,c1[:-1])+4*inv(3)*sc(h,1,sc(h,1,c2))-inv(3)*(2-inv(k))*sc(h,1,R[:-2]))%p
 rows=[r[0]]
 for i in range(13):
  r=hd(r)
  rows.append(r[0])
 return np.array(rows), A
Ddeg=7*16
m=Ddeg+23
S=[]
for k in range(1,p):
 d=[k,(H+6)**2+4*H*k*(k-5),(H+3)**2+4*H*k*(k-4),(H+2)**2+4*H*k*(k-3)]
 if k in [1,2,3] or any(t%p==0 for t in d):continue
 q,A=inputrows(H,k)
 logd=16*(inv(k)+sum((4*H*(2*k-s))*inv(t) for s,t in zip([5,4,3],d[1:])))%p
 # Avoid fixed-width overflow in the product of four residues.
 dd=pow((d[0]*d[1]*d[2]*d[3])%p,16,p)
 w=np.array([pow(k,j,p) for j in range(m)],dtype=np.int64)
 z=(np.arange(m)*inv(k)-logd)%p
 U=(np.eye(7,dtype=np.int64)[:,:,None]*z+A.T[:,:,None]+np.eye(7,dtype=np.int64)[:,:,None])%p
 E=(U*w*inv(dd))%p
 S.append(np.hstack((E.reshape(7,-1),q.T)))
 if len(S)==m+9:break
print('sampled',len(S),'points',flush=True)
B=np.vstack(S); rank=0; drops=[]; pivots=[]
for j in range(B.shape[1]):
 nz=np.flatnonzero(B[rank:,j])
 if not len(nz): drops.append(j);continue
 v=rank+nz[0]; B[[v,rank],j:]=B[[rank,v],j:]
 b=B[rank,j:]*inv(B[rank,j])%p
 B[rank+1:,j:]=(B[rank+1:,j:]-B[rank+1:,j,None]*b)%p
 pivots.append(j); rank+=1
 if j%100==0:print('pivot',j,rank,flush=True)
print('rank',rank,'exact-block',7*m,'drops',drops,flush=True)


assert rank==956 and drops==[956,957,958] and 7*m==945

j=7*m+11
assert drops[0]==j
rhs=B[:rank,j].copy()
Z=np.zeros(j,dtype=np.int64)
for i in range(rank-1,-1,-1):
 col=pivots[i]
 Z[col]=((rhs[i]-B[i,col+1:j]@Z[col+1:j])*inv(B[i,col]))%p
print('monic row operator coefficients h=16 mod p, low to high',list((-Z[7*m:])%p)+[1],flush=True)


assert list((-Z[7*m:])%p)+[1]==[21532,51127,48476,38072,15410,2721,30708,23094,48939,31385,12179,1]
