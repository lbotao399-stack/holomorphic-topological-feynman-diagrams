import sympy as S
a,x,y,b,s=S.symbols('a x y b s',positive=True)
mid=(1-a)*x+a*y
assert S.factor((y-x)**2/s+(mid-b)**2/(s*a*(1-a))-(x-b)**2/(s*a)-(y-b)**2/(s*(1-a)))==0
q,z,phi=S.symbols("q z phi",real=True)
v1=S.sin(phi)*q+S.cos(phi)*z
v2=S.cos(phi)*q-S.sin(phi)*z
M=S.Matrix([[S.diff(v,w) for w in (q,z,phi)] for v in (v1,v2)])
assert [S.trigsimp(M[:,[i,j]].det()) for i,j in [(0,1),(0,2),(1,2)]]==[-1,-q,-z]
t,P,D=S.symbols('t P D',positive=True)
assert S.simplify(S.diff(S.erfc(D/S.sqrt(t)),t)-D*S.exp(-D**2/t)/(S.sqrt(S.pi)*t**S.Rational(3,2)))==0
for L in range(3,11):
 assert 2*(L-1)>L
print("Paired real wedge, exact endpoint square completion, erfc derivative, and split-rank veto verified.")
