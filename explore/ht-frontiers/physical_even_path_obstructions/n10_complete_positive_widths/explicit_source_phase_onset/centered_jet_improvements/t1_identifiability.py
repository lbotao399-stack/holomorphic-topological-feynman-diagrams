from fractions import Fraction as F
X=1000
def mul(a,b):
 c=[F(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b): c[i+j]+=x*y
 return c
def add(*p):
 return [sum(q[i] for q in p if i<len(q)) for i in range(max(map(len,p)))]
def ev(p,x):return sum(a*x**i for i,a in enumerate(p))
D=mul([0,0,1],mul([1,-1],mul([1,-2],[1,-3])))
d=[mul(D,[0,0,-F(X,6)]),mul(D,[1,X+F(1,6)]),[-z for z in D]]
M1=[1,X];M2=add(mul(M1,M1),[0,F(1,6)])
assert [len(p)-1 for p in d]==[7,6,5]
assert [p[2] for p in d]==[0,1,-1] and d[0][3]==0
assert all(ev(p,t)==0 for p in d for t in (F(1),F(1,2),F(1,3)))
assert not any(add(d[0],mul(d[1],M1),mul(d[2],M2)))
t0=F(1,512); V=[1824703284,4610554783155,593133754473080]
N=[sum(abs(p[i])*t0**(i-2) for i in range(2,len(p))) for p in d]
assert all(10**12*n<v for n,v in zip(N,V))
P=[F(1)]; weights=[]
for k in range(1,7):
 P=[q/k for q in mul(P,[-k,1])]
 if k>=4:weights.append(P[4])
assert weights==[F(1,24),-F(1,8),F(35,144)]
print('all exact identities verified', N, weights)
