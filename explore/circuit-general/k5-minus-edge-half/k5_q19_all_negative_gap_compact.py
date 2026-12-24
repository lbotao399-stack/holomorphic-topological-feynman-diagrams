from itertools import combinations_with_replacement
from k5_q15_geometry import E,INC,orbit,converges
from hashlib import sha256
def deficits(a):
 return tuple(sum(a[k] for k in S)-19 for S in INC)
def normlabel(a):return ''.join(map(str,a))
def allneg(P):
 row=[2*(d-2) for d in P];r=[0]*10
 def loop(k):
  if k==10:
   if any(row):return
   a=tuple(P[i]+P[j]-1-r[k] for k,(i,j) in enumerate(E))
   if converges(a,19):yield orbit(a)
   return
  i,j=E[k]
  hi=min(row[i],row[j],P[i]+P[j]-2)
  lo=max(0,P[i]+P[j]-10)
  for x in range(lo,hi+1):
   row[i]-=x;row[j]-=x;r[k]=x
   if (j!=4 or row[i]==0) and (k!=9 or row[j]==0):yield from loop(k+1)
   row[i]+=x;row[j]+=x
 return loop(0)

for floor in (2,3):
 T=set()
 for P in combinations_with_replacement(range(floor,10),5):
  if P[0]==floor and sum(P)==19:T.update(allneg(P))
 for a in sorted(T):print(f"{floor}\t{normlabel(a)}\t"+','.join(map(str,sorted(deficits(a)))))
 H=sha256(''.join(normlabel(a)+'\n' for a in sorted(T)).encode()).hexdigest()
 assert H=={2:'5304303ba61b7b7de7b77533d1ad900ae2c2b83ca5c5ed42cabb944ca1684c12',3:'2c884886a22f61285c37cee8936f6850e51a800cc0e82cf760e2c3fe3b486a3a'}[floor]
