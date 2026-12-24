from finite_gauge_portable import *
def analyze_low(C,B,s):
 eps=F(1,10**9)
 for k in range(8):
  E=list(C[k])+[Z]*(8-k-len(C[k]));assert not any(E[8-k:])
  C[k]=[q+var(f'ERR_{k}_{j}') for j,q in enumerate(E[:8-k])]
 B.update({f'ERR_{k}_{j}':(-eps,eps) for k in range(8) for j in range(8-k)})
 P=make(C);Ph=deriv(P,1);Pt=deriv(P,0)
 Y=F(0),F(1,250);Q=[];outer=F(1,32768)
 def go(T,L,H,check=True):
  Z=[ctr(P,T,(L,L),Y,B,-1),ctr(P,T,(H,H),Y,B),ctr(Ph,T,(L,H),Y,B)]
  if check:Z.append(ctr(Pt,T,(L,H),Y,B))
  return Z
 old={}
 D=s['directedAxisCandidates']
 for r,boxes in sorted((int(k),v) for k,v in D['integer'].items()):
  T=(F(1,r),)*2
  lo,hi=map(F,boxes[0]);L,H=lo-outer,hi+outer
  G=go(T,L,H,False)
  print('low early',r,str(L),str(H),[float(x[0]) for x in G],flush=True)
  assert all(q[0]>0 for q in G)
  old[r]=(L,H)
 assert all(old[r][1]<old[r+1][0] for r in (1,2,3))
 I={};brackets={}
 for cell,boxes in D['cells'].items():
  a,b=cell.split(':');l=int(a);h=int(b) if b!='inf' else 0
  T=(F(0) if h==0 else F(1,h),F(1,l));L,H=map(F,boxes[0]);L-=outer;H+=outer
  G=go(T,L,H);brackets[l,h]=(L,H)
  print('low cell',l,h,str(L),str(H),[float(v[0]) for v in G],flush=True)
  if all(q[0]>0 for q in G):
   I[l,h]=True
   Q.append(times(G[-1],inv(G[-2])))
  else:I[l,h]=False
 W=sorted(I)
 assert all(I.values()) and W[0][0]==4 and W[-1][1]==0 and all(a[1]==b[0] for a,b in zip(W,W[1:]))
 R=[old[4]]+[brackets[k] for k in W]
 assert all(max(a[0],b[0])<min(a[1],b[1]) for a,b in zip(R,R[1:]))
 l=min(q[0] for q in Q);u=max(q[1] for q in Q)
 assert F('0.00008410')<l<=u<F('0.037449')
 print('PASS all low-root tube coverage, early disjoint order, joins exact')
 print('directed magnitude bounds normalized derivative times r²: (0.00008410,0.037449)')
if __name__=='__main__':
 b=Path(sys.argv[1]).read_bytes()
 assert hashlib.sha256(b).hexdigest()=='9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04'
 s=json.loads(b)
 C={int(k):[Lin({a:F(v) for a,v in q.items()}) for q in V] for k,V in s['affineCoefficients'].items()}
 B={k:tuple(map(F,v)) for k,v in s['boxes'].items()}
 analyze_low(C,B,s)
