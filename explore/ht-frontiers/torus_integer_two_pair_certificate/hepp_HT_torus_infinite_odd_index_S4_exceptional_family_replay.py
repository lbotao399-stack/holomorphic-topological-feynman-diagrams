import sympy as s
A,B,D,p,q=s.symbols('A B D p q', nonzero=True)
S=2*B-A; t=S/D
L=s.Matrix([[1,0],[(A-t)/2,t]])
a=s.Matrix([2,1]); b=s.Matrix([1,(D+1)/2]);d=s.Matrix([1/D,-2/D])
assert s.Matrix.hstack(a,b).det()==D
for v,w in [(L*a,s.Matrix([2,A])),(L*b,s.Matrix([1,B])),
            (L.T.inv()*d,s.Matrix([A/S,-2/S])),
            (L.T.inv()*s.Matrix([p,q]),s.Matrix([p-(A-t)*q/(2*t),q/t]))]:
    assert all(s.cancel(z)==0 for z in v-w)
assert d.dot(a)==0 and s.cancel(d.dot(b))==-1
assert 44>4*5**2/3 and 15>2*7
print('all-index symbolic source, pairing, frame, and frequency identities verified')
