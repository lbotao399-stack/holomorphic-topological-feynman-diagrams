#!/usr/bin/env python3
from finite_gauge_portable import *
def main(C,B):
 eps=F(1,10**9)
 for k in range(8):C[k]=[q+var(f'ERR_{k}_{j}') for j,q in enumerate((C[k]+[Z]*(8-k))[:8-k])]
 B.update({f'ERR_{k}_{j}':(-eps,eps) for k in range(8) for j in range(8-k)})
 P=make(C); Ph=deriv(P,1); L={}
 for (i,j,k),v in P.items():
  if k:
   assert i and k%2==0
   L[i-1,j,k-2]=v*F(k,2)
 M={(i-1,j,k-2):v*F(k,2) for (i,j,k),v in L.items() if k}
 chart=[('0','1','134305/32768'),('1','2','16773/4096'),('2','3','66905/16384'),
        ('3','3.6','133183/32768'),('3.6','4.05','8293/2048')]
 assert F(chart[0][0])==0 and F(chart[-1][1])==F('4.05')
 assert all(F(a[1])==F(b[0]) for a,b in zip(chart,chart[1:]))
 assert F(chart[-1][2])<F('4.05')
 kb=tuple(map(F,('.052','.052','.055','.058','.062')))
 jb=tuple(map(F,('-27','-25','-20','-15','-12')))
 cutoff=2235
 assert F(1,cutoff)<F(1,64)
 assert max(-2*F(row[1])**2*j/(3*k)
            for row,k,j in zip(chart,kb,jb))<cutoff
 D={}
 for (i,j,k),v in P.items():D[i,j+k,0]=D.get((i,j+k,0),Z)+v
 T=(F(0),F(1,64));X=(0,0)
 assert ctr(D,T,(F('3.625'),)*2,X,B)[0]>0>ctr(D,T,(F('4.05'),)*2,X,B)[1]
 assert 3*F('4.05')*F('2.851')<35 and 2*F('4.05')**3*279<37100
 for (a,b,cup),k0,j0 in zip(chart,kb,jb):
  r=64; T=F(0),F(1,r);Y=F(a),F(b);H=F('118993/32768'),F(cup)
  def c(Q):return ctr(Q,T,H,Y,B)
  xl=ctr(P,T,(H[0],)*2,Y,B)[0];xu=ctr(P,T,(H[1],)*2,Y,B)[1]
  print(r,'end signs',float(xl),float(xu),flush=True)
  assert xl>0>xu
  N=c(Ph)
  assert N[1]<0
  I=neg(inv(neg(N))); K=times(c(L),I)
  J=times(plus(plus(c(M),times(normal(c(deriv(L,1)),-2),K)),times(c(deriv(Ph,1)),poweri(K,2))),I)
  V=neg(plus(plus((F(1),F(1)),normal(times(times(T,Y),K),3)),normal(times(times(poweri(T,2),poweri(Y,3)),J),2)))
  assert F('-3.89')<V[0]<=V[1]<F('-.63')
  assert 0<K[0]<=K[1]<F('2.851') and max(map(abs,J))<279
  assert K[0]>k0>0 and J[0]>j0
  assert 3*k0+2*F(1,cutoff)*Y[1]**2*j0>0
  print('K and Ku/t',tuple(map(float,K)),tuple(map(float,J)))
  print('reciprocal interval',tuple(map(str,Y)),tuple(map(str,H)),'scaled gauge curvature',tuple(map(float,V)),flush=True)
 print("PASS exact shifted curvature tail: C<-1 at all finite physical upper gauges, integer r>=2235")
b=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(b).hexdigest()=='9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04'
s=json.loads(b)
main({int(k):[Lin({a:F(v) for a,v in q.items()}) for q in V] for k,V in s['affineCoefficients'].items()},
     {k:tuple(map(F,v)) for k,v in s['boxes'].items()})
