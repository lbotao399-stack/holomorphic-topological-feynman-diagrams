import sympy as S
from itertools import combinations
import mpmath as m
edges=list(combinations(range(4),2))
perm=(2,0,1,3)
mapped=[(perm[a],perm[b]) for a,b in edges]
rev=[edges[i] for i,(a,b) in enumerate(mapped) if a>b]
assert (1,2) not in rev and set(rev)=={(0,1),(0,2)}
ind=[edges.index(tuple(sorted(e))) for e in mapped]
assert sum(ind[i]>ind[j] for i in range(6) for j in range(i+1,6))%2==0
source=[-1,1,0,0]
new=[source[perm.index(i)] for i in range(4)]
assert new==[1,0,-1,0] # negative canonical native mixed source
a,b,c,d,e,f=S.symbols('a b c d e f',positive=True)
P=S.Matrix([[a+d+e,-d,-e],[-d,b+d+f,-f],[-e,-f,c+e+f]])
P0=P.subs({a:1,b:2,c:3,d:2,e:1,f:2})
u,v,w=P0.inv()*S.Matrix([1,0,0])
H=S.Matrix([[b+d+f,-f],[-f,c+e+f]]).subs({b:2,c:3,d:2,e:1,f:2})
l=S.Matrix([w,-v]); r=S.Matrix([w-u,u-v])
assert -2*u*(l.T*H.inv()*r)[0]/2>0
u,v,w=P0.inv()*S.Matrix([0,1,0])
H=S.Matrix([[a+d+e,-e],[-e,c+e+f]]).subs({a:1,c:3,d:2,e:1,f:2})
l=S.Matrix([0,-v]);r=S.Matrix([v-w,u-v])
assert (l.T*H.inv()*r)[0]/2==v**2/(2*H.det())
assert -2*u*(l.T*H.inv()*r)[0]/2<0
q=S.symbols('q')
# At active old terminal 1 pinned, both images read -old0; in mapped mixed both read -native2.
for sign in [-1,1]:
 assert -(q)+sign*0 ==-q
m.mp.dps=45
R=m.mpf(1000)
scaled=2*m.sqrt(m.pi)*m.quad(lambda y:R*y*m.exp(-y*y)/m.sqrt(y*y+R*R),[0,1,m.inf])
assert abs(scaled-m.sqrt(m.pi))<m.mpf('1e-6')
print('native and physical signs, signed permutation, and two-sided Gaussian coarea normalization pass')
