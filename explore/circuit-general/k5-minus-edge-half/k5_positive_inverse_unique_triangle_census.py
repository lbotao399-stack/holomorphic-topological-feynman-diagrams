from collections import Counter
from itertools import combinations
from pathlib import Path
from hashlib import sha256
from k5_q15_geometry import enumeration, INC,POS
import sys
E=tuple(combinations(range(5),2))
def deficits(a,n):return tuple(sum(a[j] for j in I)-n for I in INC)
def legal(a,n):
 d=deficits(a,n)
 if min(d)<=0:return ()
 return tuple(e for e in E if a[POS[e]]==d[e[0]]+d[e[1]])
expected={
'q19-31220-cold-input.txt':(31220,'251f94c622462786c5d5aeb40732787f49c5d88c9de2c14c2987827813b0de45'),
'k5-q19-actual-new-total.txt':(494,'9fb8a1577d503b1d7a4db21fb977a0e243964c923f0151229b4ed8ceb978f702'),
'k5-q19-seven-marked-new.txt':(7,'e002a6315f010efd72b78fde7d67abc94e888be2217186a7325dc9191d17be09'),
'k5-q19-wide-marked-new-20.txt':(20,'1e046089b233232f8b5bb7b6a1e7521388ed62797e9baecea44c5ffa16429ba9')
}
args=sys.argv[1:]
B=Path(args.pop(0)) if args else Path('.')
known=set()
for name,(size,digest) in expected.items():
 data=(B/name).read_bytes()
 assert sha256(data).hexdigest()==digest,(name,sha256(data).hexdigest())
 labels=data.decode().splitlines()
 assert len(labels)==size and len(set(labels))==size and all(x not in known for x in labels)
 known.update(labels)
assert len(known)==31741
print("KNOWN",len(known),flush=True)
for n in map(int,args or ['19']):
 G=enumeration(n)
 T={a:e for a in G if (e:=legal(a,n))}
 N={a:e for a,e in T.items() if ''.join(map(str,a)) not in known}
 print(n,"total",len(G),"positive",sum(min(deficits(a,n))>0 for a in G),"eligible",len(T),"labeled",sum(G[a] for a in T),"new",len(N) if n==19 else None,flush=True)
 print("pair multiplicities",sorted(Counter(len(e) for e in T.values()).items()),"min",sorted(Counter(min(deficits(a,n)) for a in T).items()),flush=True)
 if n==19:
  assert len(T)==107384 and len(N)==81804 and len(known)+len(N)==113545
  print("union",len(known)+len(N),"overlap",len(T)-len(N),flush=True)
 print("new min",sorted(Counter(min(deficits(a,n)) for a in N).items()),flush=True)
 for name,U in (('eligible',T),('new',N)):
  W=''.join(''.join(map(str,a))+'\n' for a in sorted(U))
  if n==19:
   assert sha256(W.encode()).hexdigest()=={'eligible':'46c0c9f58559227484465504d201bbe2205cf316c49f5faca7010170bd2d5296','new':'3c09ebdb7f271d820fea90328bf2cec0c4bda53d569678dcca6375fdb89a3c8f'}[name]
  print(name,len(W),sha256(W.encode()).hexdigest(),"small",sorted(U)[:4],flush=True)
