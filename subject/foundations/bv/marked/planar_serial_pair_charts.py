from itertools import permutations,product
T=[["01,02,13,15,25,26,36,37,45,46,47,57,67",["001345","001346","001356","001456","003456","013456"]],["01,02,13,16,26,27,34,37,45,47,56,57,67",["001345","001346","001356","001456","003456","013456"]],["01,05,12,16,23,25,34,37,46,47,56,57,67",["001234","001236","001246","001346","002346","012346"]],["01,05,12,16,23,27,34,36,45,47,56,57,67",["001234","001236","001246","001346","002346","012346"]],["05,06,12,15,16,25,27,34,35,37,46,47,67",["001234","001235","001245","001345","002345","012345"]],["01,05,12,16,25,27,34,36,37,46,47,56,57",["001234","001346","002346","012346"]],["01,07,12,14,23,26,35,37,46,47,56,57,67",["002345","002346","002456","003456"]],["06,07,12,14,16,23,27,35,37,46,47,56,57",["001234","001235","002345"]],["01,05,12,13,25,26,36,37,45,46,47,57,67",["001246","001346"]],["05,06,12,13,15,24,27,35,37,46,47,56,67",["001245","001345"]],["01,02,13,14,25,27,36,37,46,47,56,57,67",["001356"]],["01,02,13,15,24,25,36,37,46,47,56,57,67",["001345"]],["01,02,13,17,25,26,35,36,45,46,47,57,67",["001456"]],["01,02,13,17,26,27,36,37,45,46,47,56,57",["001456"]],["01,02,15,16,25,27,35,36,37,45,46,47,67",["001356"]]]
def plane(E):
 N=8
 adj=[tuple(sorted(b if a==v else a for a,b in E if v in (a,b))) for v in range(N)]
 rr=[[(a[0],)+p for p in permutations(a[1:])] for a in adj]
 darts=[(a,b) for a,b in E]+[(b,a) for a,b in E]
 for P in product(*rr):
    p={(a,b):(b,P[b][(P[b].index(a)+1)%len(P[b])]) for a,b in darts}
    Q=set(darts); faces=[]
    while Q:
      v=min(Q);f=[]
      while v in Q:
         Q.remove(v);f.append(v);v=p[v]
      faces.append(f)
    if len(faces)==len(E)-N+2:
      M={x:i for i,ff in enumerate(faces) for x in ff}
      D=[tuple(sorted((M[(i,j)],M[(j,i)]))) for i,j in E]
      return P,faces,D

import json,hashlib
from itertools import combinations
O=[]
for ix in (0,1,2,3,6,8,10,11,12,14):
 E=tuple(tuple(map(int,q)) for q in T[ix][0].split(","))
 r=plane(E)
 if not r:
  O.append([ix,None]);continue
 P,fs,du=r;D=set(du);ok=[]
 for S in combinations(range(7),3):
    V=sorted(set(range(7))-set(S))
    for aa in combinations(V,2):
      bb=tuple(z for z in V if z not in aa)
      if aa>bb:continue
      if aa in D and bb in D and not any(tuple(sorted((u,v))) in D for u in aa for v in bb):
        groups=[]
        for a,b in (aa,bb):
          X=[v for v in S if tuple(sorted((a,v))) in D]
          Y=[v for v in S if tuple(sorted((b,v))) in D]
          if len(X)!=2 and len(Y)!=2:break
          if len(X)!=2:a,b=b,a;X,Y=Y,X
          if len(X)!=2 or len(Y)<2 or set(X)|set(Y)!=set(S):break
          groups.append([a,b,X,Y])
        else:ok.append((S,tuple(groups)))
 if not ok:raise RuntimeError(ix)
 cuts=min(ok)
 O.append([ix,list(du),cuts[0],cuts[1]])
data=json.dumps(O,separators=(',',':'))
print(data)
print(hashlib.sha256(data.encode()).hexdigest())
