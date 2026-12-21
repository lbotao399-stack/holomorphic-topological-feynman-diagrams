#!/usr/bin/env python3
"""Independent one-sided dense-shuffle coaction; args m withI2 tableWeight inclusiveStart exclusiveEnd. No args verifies full B30 control."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import comb
from itertools import combinations
e=(((),()),0,0)
def trm(w=(),v=(),p=0,k=0,c=1):return {((w,v),p,k):c}
def add(*es):
 z=Counter()
 for e in es:z.update(e)
 return {k:v for k,v in z.items() if v}
def scale(e,c):return {k:c*v for k,v in e.items() if c*v}
@lru_cache(5000)
def small_sh(a,b):return _sh(a,b)
def sh(a,b):
 return small_sh(a,b) if len(a)+len(b)<=12 else _sh(a,b)
def _sh(a,b):
 if not a or not b:return ((a+b,1),)
 if len(a)<len(b):return sh(b,a)
 out=Counter()
 if len(b)<=2:
  L=len(a)+len(b)
  for where in combinations(range(L),len(b)):
   i=j=0;x=[]
   for k in range(L):
    if j<len(b) and k==where[j]:x.append(b[j]);j+=1
    else:x.append(a[i]);i+=1
   out[tuple(x)]+=1
 else:
  for t,c in sh(a[1:],b):out[(a[0],)+t]+=c
  for t,c in sh(a,b[1:]):out[(b[0],)+t]+=c
 return tuple(out.items())
def pmul(a,b):
 out=Counter()
 for ((u,v),p,k),c in a.items():
  for ((s,t),q,l),d in b.items():
   for w,g in sh(u,s):
    for x,h in sh(v,t):out[(w,x),p+q,k+l]+=c*d*g*h
 return {k:v for k,v in out.items() if v}
def ordinary_basis(w):
 out=[];last=-1
 for i,a in enumerate(w):
  if a:out.append(i-last);last=i
 assert last==len(w)-1
 return tuple(out)
@lru_cache(1500)
def reg_shuffle(w):
 if not w:return (((),1),)
 if w[0]==1:
  n=0
  while n<len(w) and w[n]==1:n+=1
  out=Counter()
  for j in range(n+1):
   for t,c in sh((1,)*j,w[j:]):out[t]+=(-1)**j*c
  ans=Counter()
  for t,c in out.items():
   if c:
    assert t[0]!=1
    for r,d in reg_shuffle(t):ans[r]+=c*d
  return tuple((t,c) for t,c in ans.items() if c)
 if w[-1]==0:
  n=0
  while n<len(w) and w[-n-1]==0:n+=1
  out=Counter()
  for j in range(n+1):
   for t,c in sh(w[:len(w)-j],(0,)*j):out[t]+=(-1)**j*c
  assert all(not c or (t[-1] and not t[0]) for t,c in out.items())
  return tuple((t,c) for t,c in out.items() if c)
 return ((w,1),)
@lru_cache(maxsize=25000)
def small_st(a,b):return _st(a,b)
def st(a,b):
 return small_st(a,b) if len(a)+len(b)<=7 else _st(a,b)
def _st(a,b):
 if not a or not b:return ((a+b,1),)
 out=Counter()
 for t,c in st(a[1:],b):out[(a[0],)+t]+=c
 for t,c in st(a,b[1:]):out[(b[0],)+t]+=c
 for t,c in st(a[1:],b[1:]):out[(a[0]+b[0],)+t]+=c
 return tuple(out.items())
@lru_cache(None)
def reg_st(w):
 if not w:return (((),F(1)),)
 if w[0]!=1:return ((w,F(1)),)
 if w==(1,):return ()
 X=dict(st((1,),w[1:]));n=X.pop(w);out=Counter()
 for a,c in X.items():
  for u,d in reg_st(a):out[u]-=F(c,n)*d
 return tuple((x,c) for x,c in out.items() if c)

@lru_cache(None)
def compositions(n):
 if n==0:return ((),)
 return tuple((j,)+t for j in range(1,n+1) for t in compositions(n-j))
@lru_cache(45000)
def mellin(w):
 if not w:return (((1,(),()),1),)
 if not any(w):
   out=Counter();s=(-1)**len(w)
   for v in compositions(len(w)):
       out[1,v,()]+=s
       out[1+v[0],v[1:],()]+=s
   return tuple((k,c) for k,c in out.items() if c)
 if w[0]==1:
   return tuple(((p+1,a,z),c) for (p,a,z),c in mellin(w[1:]))
 out=Counter()
 for (p,a,z),c in mellin(w[1:]):
   for v,e in reg_st((p,)+a):
       out[1,(),tuple(sorted(z+(v,)))]+=c*e
   out[1,(p,)+a,z]-=c
   out[1+p,a,z]-=c
 return tuple((k,c) for k,c in out.items() if c)
def degrees(invariant):
    if isinstance(invariant,tuple):return invariant
    return {'I2':(1,0),'I3':(0,1),'1':(0,0)}[invariant]

def mono(u=(0,0,0),v=(0,0,0),p=0,k=0,c=1):
 return {u+v+(p,k):c}
def smul(a,b):
 out=Counter()
 for u,c in a.items():
  for v,d in b.items():out[tuple(x+y for x,y in zip(u,v))]+=c*d
 return {k:v for k,v in out.items() if v}
def square_polynomial(m,invariant):
 l=mono(u=(1,0,0));h=mono(v=(1,0,0))
 L=mono(u=(0,1,0));M=mono(v=(0,1,0))
 Lit=mono(u=(0,0,1));Liu=mono(v=(0,0,1))
 eta=mono(p=1)
 X=add(l,scale(h,-1))
 Y=add(L,M,scale(h,-1),eta)
 I2=add(smul(X,X),scale(smul(X,Y),-1),smul(Y,Y))
 I3=smul(smul(add(X,Y),add(scale(X,2),scale(Y,-1))),add(X,scale(Y,-2)))
 PA=mono()
 p2,p3=degrees(invariant)
 assert p2>=0 and p3>=0
 for _ in range(p2):PA=smul(PA,I2)
 for _ in range(p3):PA=smul(PA,I3)
 R=add(scale(Lit,2),scale(Liu,2),smul(l,h),smul(X,add(L,scale(M,-1))),scale(smul(eta,add(l,h)),-1))
 for i in range(m):PA=smul(PA,R)
 Q=Counter()
 for v,c in PA.items():
    a,b,j,k=v[:3],v[3:6],v[6],v[7]
    if j%2:Q[min(a,b),max(a,b),k+(j-1)//2]+=c*(-6)**((j-1)//2)
 return {k:c for k,c in Q.items() if c}
@lru_cache(130)
def monowords(a,b,c):
 if a+b+c==0:return (((),1),)
 w=(1,) if a else (0,) if b else (1,0)
 B=monowords(a-(a>0),b-(a==0 and b>0),c-(a==0 and b==0))
 out=Counter()
 for v,d in B:
  for t,e in sh(v,w):out[t]+=d*e*(-1 if a else 1)
 return tuple((w,c) for w,c in out.items() if c)
@lru_cache(None)
def monomellin(t):
 out=Counter()
 for w,c in monowords(*t):
  for state,d in mellin(w):out[state]+=c*d
 return tuple((s,c) for s,c in out.items() if c)

@lru_cache(3000)
def small_pmellin(w):return _pmellin(w)
def pmellin(w):
 return small_pmellin(w) if len(w)<=12 else _pmellin(w)
def _pmellin(w):
 """K_N ordinary harmonic state modulo explicit zeta factors only."""
 if not w:return (((1,()),1),)
 if not any(w):
   out=Counter();s=(-1)**len(w)
   for v in compositions(len(w)):
      out[(1,v)]+=s
      out[(1+v[0],v[1:])]+=s
   return tuple(out.items())
 if w[0]==1:return tuple(((p+1,a),c) for (p,a),c in pmellin(w[1:]))
 out=Counter()
 for (p,a),c in pmellin(w[1:]):
   out[(1,(p,)+a)]-=c
   out[(1+p,a)]-=c
 return tuple((k,c) for k,c in out.items() if c)

@lru_cache(130)
def pmonomellin(t):
 out=Counter()
 for w,c in monowords(*t):
  for (p,a),d in pmellin(w):out[(p,a)]+=c*d
 return tuple((t,c) for t,c in out.items() if c)


import bz2,re,subprocess,hashlib,os
from concurrent.futures import ThreadPoolExecutor
P0=2147483647
def download(n,sz):
 U=f'https://www.nikhef.nl/~form/datamine/mzv/complete/mzv{n}.prc.bz2'
 def get(a):
   b=min(a+899999,sz-1)
   v=subprocess.check_output(['curl','-fsSL','--retry','3','--max-time','60','-r',f'{a}-{b}',U])
   assert len(v)==b-a+1
   return v
 with ThreadPoolExecutor(max_workers=4) as T:return b''.join(T.map(get,range(0,sz,900000)))
def cols(weight):
 sz,h={15:(534198,'737ab40563ec6bcb0e64d7918de69588408c51428600d49a6a0677a355a8c747'),17:(5046702,'f494e25799c8fd02503a4b41ae643a9bb2411eb32aac56d13a2a7fff16d7d918'),13:(54172,'2e5ed925b29cb9c5dadf87a7055e57ad8875d49d48c4c491e5374b20f6ad304c')}[weight]
 local=os.getenv('MZV_TABLE_'+str(weight))
 raw=open(local,'rb').read() if local else download(weight,sz)
 assert len(raw)==sz and hashlib.sha256(raw).hexdigest()==h
 col=f'z{weight}'.encode(); poly=re.compile(rb'([+-]?)(?:(\d+(?:/\d+)?)\*)?'+col+rb'$')
 D={}
 for m in re.finditer(rb'Fill mzv\d+\(([^)]*)\)\s*=([^;]*);',bz2.decompress(raw)):
   k=tuple(map(int,m[1].split(b','))); c=F(0)
   for ts in re.findall(rb'[+-]?[^+-]+',m[2].translate(None,b' \n\t\r'+bytes((92,)))):
     q=poly.fullmatch(ts)
     if q:
       assert not c
       c=F(q[2].decode()) if q[2] else F(1)
       if q[1]==b'-':c=-c
   D[k]=c
 return D
def hw(ix):return tuple(a for n in ix for a in (0,)*(n-1)+(1,))
def hoff(n):
 if n==0:yield ()
 for r in (2,3):
   if r<=n:
     for tail in hoff(n-r):yield (r,)+tail
def projection(weight):
 packed=os.getenv('MZV_MOD_COL_'+str(weight))
 if packed:
  import struct
  pin={15:[4096,"77d3c73da0e253ac36aed5c06d3f408dbdec33d40f4812013c9c1a0d015c7ac0"],17:[16384,"3152b378b78d3ebe8792bcb8c7f00bf33da992eb58d24fcaccafae121db48866"]}
  n,h=pin[weight]
  data=open(packed,'rb').read()
  assert len(data)==8*n and hashlib.sha256(data).hexdigest()==h
  # Validate the exact rational column with the companion checker first.
  return {tuple((w>>i)&1 for i in range(weight-1,-1,-1)):v for w,v in struct.iter_unpack('<II',data)}
 cols0=cols(weight)
 def exact(ix):
   w=hw(ix)
   return cols0[w if w in cols0 else tuple(1-x for x in w[::-1])]
 assert exact((weight,))==1
 for j in range(2,weight//2+1):
   for a in hoff(j):
     for b in hoff(weight-j):
       assert not sum(c*exact(ix) for ix,c in st(a,b))
 D={}
 for w,c in cols0.items():
   assert c.denominator%P0
   D[w]=c.numerator*pow(c.denominator,-1,P0)%P0
 del cols0
 print('Authenticated and exact indecomposable coordinate checked',weight,len(D),flush=True)
 return D

def commutator(q):
 from array import array
 D0=projection(q)
 def enc(w):
    v=0
    for x in w:v=(v<<1)+x
    return v
 def reverse(k,r):
    v=0
    for i in range(r):v=(v<<1)|((k>>i)&1)
    return v
 def make_ell(r,D0):
    known={enc(k):c for k,c in D0.items()}
    cache=array('I',[P0])*(1<<r)
    mask=(1<<r)-1
    inv={k:pow(k,-1,P0) for k in range(1,r+1)}
    def ell(k):
        got=cache[k]
        if got!=P0:return got
        if (k>>(r-1)) or not (k&1):
            ins=int(bool(k>>(r-1)))
            v=k&((1<<(r-1))-1) if ins else k>>1
            c=0;mult=0
            for t in range(r):
               bit=1<<t
               u=((v>>t)<<(t+1))+(bit if ins else 0)+(v&(bit-1))
               if u==k:mult+=1
               else:c+=ell(u)
            val=(-c*inv[mult])%P0
        else:
            val=known[k] if k in known else known[mask ^ reverse(k,r)]
        cache[k]=val
        return val
    return ell
 E={3:make_ell(3,{(0,0,1):1,(0,1,1):1}),q:make_ell(q,D0)}
 del D0

 import numpy as np
 W=q+3
 def collect(r):
    fun=E[r]
    return np.fromiter((fun(k) for k in range(1<<r)),np.int64,count=1<<r)
 values={r:collect(r) for r in (3,q)}
 def rec_rev(r):
    if r==0:return np.array([0],dtype=np.int64)
    p=rec_rev(r-1)
    return np.concatenate([2*p,2*p+1])
 words=np.arange(1<<W,dtype=np.int64)
 # Only indices with leading zero are needed: code them by w>>1.

 V=np.zeros_like(words)
 for sign,r in ((1,3),(-1,q)):
    tab=values[r];rev=rec_rev(r)
    for lo in range(W-r+1):
       a=((words>>(lo-1))&1) if lo else 0
       b=((words>>(lo+r))&1) if lo+r<W else 1
       seg=(words>>lo)&((1<<r)-1)
       rem=((words>>(lo+r))<<lo)|(words&((1<<lo)-1))
       val=np.where(b>a,tab[seg],np.where(a>b,-tab[rev[seg]],0))
       V=(V+sign*(val*values[W-r][rem]%P0))%P0
 print('all admissible coaction columns precomputed',W,len(V),flush=True)
 def C(ix):
    out=0
    for k in ix:out=(out<<k)|1
    assert out<len(V)
    return int(V[out])
 assert (C((3,q))+C((q,3))+C((q+3,)))%P0==0
 C.vector=V
 return C
@lru_cache(7)
def logword(r,s,t):
 if not (r+s+t):return (((),1),)
 if r:
    P=logword(r-1,s,t);g=(((1,0),2),((0,1),-2))
 elif s:
    P=logword(r,s-1,t);g=(((1,),-1),)
 else:
    P=logword(r,s,t-1);g=(((1,),-1),((0,),-2))
 R=Counter()
 for w,c in P:
    for q,d in g:
        for v,k in sh(w,q):R[v]+=c*d*k
 return tuple((w,c) for w,c in R.items() if c)

@lru_cache(7)
def logmellin(r,s,t):
 C=Counter()
 for w,c in logword(r,s,t):
    for v,d in pmellin(w):C[v]+=c*d
 return tuple((v,c) for v,c in C.items() if c)

def four_term_sectors(m,with_I2):
 from math import factorial
 S=Counter()
 def add(N,pref,extra):
    for r in range(N+1):
     for l in range(N-r+1):
      for u in range(N-r-l+1):
       v=N-r-l-u
       c=pref*(factorial(N)//(factorial(r)*factorial(l)*factorial(u)*factorial(v)))
       for (h,i,j,k),d in extra.items():
          a,b=(r,u+h,v+i),(l,v+j,u+k)
          S[min(a,b),max(a,b)]+=c*d
 if not with_I2:
    add(m-1,F(-m,2**(m-1)),{(1,0,0,0):1})
 else:
    add(m,F(-1,2**m),{(0,1,0,0):1})
    # use symmetry to choose a_t in a_t+a_u; expand 3(a_t-a_u)^2+(b_t+b_u)^2
    add(m-1,F(-m,2**(m+1)),{(3,0,0,0):3,(2,0,1,0):-6,(1,0,2,0):3,
                                  (1,2,0,0):1,(1,1,0,1):2,(1,0,0,2):1})
 return {k:v for k,v in S.items() if v}


def evaluate_four(m,with_I2,q,low=0,high=None):
 import numpy as np
 Cfn=commutator(q)
 C=Cfn.vector
 C0,C1=np.split(C,2)
 S=four_term_sectors(m,with_I2)
 S0=sorted(S.items(),key=lambda t:sum(t[0][0])+sum(t[0][1]))[low:high]
 def sector(a,b):
    nodes=[];lookup={}
    def node(w,c,u,v):
       t=(w,c,u,v);ans=lookup.get(t)
       if ans is None:ans=len(nodes);nodes.append(t);lookup[t]=ans
       return ans
    def make(w,D):
       if not D:return -1
       if not w:
          return node(0,D.get((),0),-1,-1)
       T=[{},{}]
       for v,c in D.items():T[v[0]][v[1:]]=c
       return node(w,0,make(w-1,T[0]),make(w-1,T[1]))
    INNER=[Counter(),Counter()]
    for (p,u),c in logmellin(*a):
       if p==1:INNER[1][hw(u)]+=c
       else:INNER[0][hw((p-1,)+u)]+=c
    A=tuple(make(len(next(iter(D))),{w:c%P0 for w,c in D.items() if c%P0}) if D else -1 for D in INNER)
    t=logword(*b)
    Wb=len(t[0][0])
    B=make(Wb,{tuple(1-x for x in w):((-1)**Wb*c)%P0 for w,c in t if c%P0})
    a0=nodes[B][0]
    @lru_cache(10000)
    def small(u,v):return _arr(u,v)
    def arr(u,v):
       if u>v:u,v=v,u
       return small(u,v) if nodes[u][0]+nodes[v][0]<=12 else _arr(u,v)
    def _arr(u,v):
       wu,c,ux,uy=nodes[u];wv,d,vx,vy=nodes[v];w=wu+wv
       if w==0:return np.array([c*d%P0],dtype=np.int64)
       Z=np.zeros(1<<w,dtype=np.int64)
       Z0,Z1=np.split(Z,2)
       for out,i,j in [(Z0,ux,v),(Z0,u,vx),(Z1,uy,v),(Z1,u,vy)]:
          if i>=0 and j>=0:out[:]=(out+arr(i,j))%P0
       return Z
    val=0
    for V,Ai in zip((C0,C1),A):
      if Ai>=0:
       assert nodes[Ai][0]+a0==q+2,(a,b,Ai,B,nodes[Ai],nodes[B])
       val+=int(np.sum((V*arr(Ai,B))%P0))
    small.cache_clear()
    return val
 total=0
 for i,((a,b),c) in enumerate(S0,low):
    c=c.numerator*pow(c.denominator,-1,P0)%P0
    total=(total+c*sector(a,b))%P0
    if (i+1)%4==0 or i+1==low+len(S0):
      print('one-sided dense shuffle modular coaction',m,i+1,len(S),total,flush=True)
      logword.cache_clear();logmellin.cache_clear()
 return total

if __name__=='__main__':
 import sys
 if len(sys.argv)==1: assert evaluate_four(8,False,13)==34587719
 else:
  m,J,q,lo,hi=map(int,sys.argv[1:])
  print('range final',lo,hi,evaluate_four(m,bool(J),q,lo,hi),flush=True)
