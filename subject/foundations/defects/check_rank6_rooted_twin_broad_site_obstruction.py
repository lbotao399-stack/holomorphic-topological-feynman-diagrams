from itertools import product
from math import factorial
edges=[('r','u'),('r','w'),('u','v'),('w','v'),('u','z'),('w','z'),('r','v'),('r','x1'),('x1','v'),('r','x2'),('x2','v'),('r','x3'),('x3','z')]
vertices=sorted(set(sum((list(e) for e in edges),[])))
swap={'u':'w','w':'u'}
per=[edges.index(tuple(swap.get(x,x) for x in e)) for e in edges]
assert sum(i>j for t,i in enumerate(per) for j in per[t+1:])%2==1
assert sum(t==i for t,i in enumerate(per))==7
labels=0
for a,b,c,d,x,y,z in product((-1,1),repeat=7):
 es=[a,a,b,b,c,c,d,x,x,y,y,z,z]
 parity=[]
 for v in vertices:
  if v=='r':continue
  val=(-1)**(1+sum(i==v for i,j in edges))
  for e,k in zip(edges,es):
   if v in e:val*=k
  parity.append(val)
 good=a*b*c==-1 and d*x*y==-1 and z==-1
 assert good==all(v==1 for v in parity)
 labels+=good
assert labels==16
N={'v','z','x1','x2','x3'}
counts={}
for mask in range(1<<13):
 used=[e for j,e in enumerate(edges) if mask>>j&1]
 root={'r'}
 while True:
  extended=root|{v for e in used if root.intersection(e) for v in e}
  if root==extended:break
  root=extended
 if not N.issubset(root):continue
 k=len({'u','w'}-root)
 assert len(used)<=13-3*k
 counts[k]=counts.get(k,0)+1
 if len(used)-1<=2*(len(used)-(7-k)):
  assert k==0 and mask==(1<<13)-1
print('odd directed involution, 7 fixed faces, 16 mixed even parity assignments')
print('all anchored-narrow subset cases and degree obstructions checked:',counts)
