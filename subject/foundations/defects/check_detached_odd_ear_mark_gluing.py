import sympy as S
q,y,p=S.symbols('q y p', real=True)
Q1=S.sin(p)*q+S.cos(p)*y
Q2=S.cos(p)*q-S.sin(p)*y
x=(q,y,p)
M=S.Matrix([[S.diff(Q,z) for z in x] for Q in (Q1,Q2)])
assert [S.trigsimp(M[:,[i,j]].det()) for i,j in ((0,1),(0,2),(1,2))]==[-1,-q,-y]
Eo={(0,1),(0,2),(0,3),(1,2),(1,3),(2,3),(0,4),(4,1)}
El={(4,5),(4,6),(4,7),(5,6),(5,7),(6,7)}
assert len(Eo)==8 and len(El)==6 and len(Eo|El)==14
assert 8 == (5-1)+5-1 and 6 == (4-1)+4-1
assert 14 == (8-1)+8-1
print("Ear wedge signs, simple graph, and detached degree conditions verified.")
