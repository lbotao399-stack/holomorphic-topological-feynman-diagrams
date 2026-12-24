import sympy as s
R=s.Matrix([[0,-1],[1,1]]);M=s.Matrix([[1,0],[-1,-1]])
G=s.Matrix([[2,1],[1,2]])
assert R**3==-s.eye(2) and M*M==s.eye(2) and M*R*M==R.inv()
assert R.T*G*R==M.T*G*M==G
v=s.Matrix([0,1]);orbit={tuple(R**i*v) for i in range(6)}
assert orbit=={(a,b) for a in (-1,0,1) for b in (-1,0,1) if a*a+a*b+b*b==1}
