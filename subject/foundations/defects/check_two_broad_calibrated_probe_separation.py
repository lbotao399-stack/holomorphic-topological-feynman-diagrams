import sympy as S
import mpmath as M
h1,h2,g1,g2,p1,p2,q1,q2,a,b,c,d,z=S.symbols('h1 h2 g1 g2 p1 p2 q1 q2 a b c d z')
B=S.Matrix([[a,b],[c,d]])
h=S.Matrix([h1,h2]); g=S.Matrix([g1,g2])
p=S.Matrix([p1,p2]); q=S.Matrix([q1,q2])
def amp(x,y):return (x.T*B*y)[0]
assert S.expand(2*amp(h,(g+p)/2)-amp(h,g)-amp(h,p))==0
assert S.expand(2*amp((h+q)/2,g)-amp(h,g)-amp(q,g))==0
assert S.expand(amp(z*h,g/z)-amp(h,g))==0
w=S.symbols('w',positive=True)
u=w**2
assert S.integrate(2/(1+w*w)**3,(w,0,S.oo))==3*S.pi/8 # conductance p=1
M.mp.dps=45
for P in (M.mpf(1)/2,M.mpf(2)/3,M.mpf(3)/4):
 r=M.quad(lambda w:w**(-P/2)/(1+w)**3,[0,1,M.inf])
 assert abs(r-M.beta(1-P/2,2+P/2))<M.mpf('1e-27')
print('three probe identities, blind gauge, and independent conductance Beta test pass')
