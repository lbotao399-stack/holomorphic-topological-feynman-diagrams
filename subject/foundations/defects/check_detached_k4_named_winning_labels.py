import sympy as S,itertools
E=list(itertools.combinations(range(4),2))
H=S.Matrix(6,4,lambda e,i:int(i==E[e][1])-int(i==E[e][0]))
C=S.Matrix.hstack(*H.T.nullspace()).T
G=S.symbols('a:f'); X=S.Matrix(S.symbols('x:4')); V=[0,*S.symbols('u v w')]
J=C*S.diag(*list(H*S.Matrix(V)))
def expr(Z):
    R=H.copy()
    for i in range(6):R[i,E[i][0]]*=Z[i]
    D=S.expand(S.zeros(3,4).row_join(J[:,1:]).col_join(R.row_join(S.diag(*list(R*X))[:,1:])).det(method='domain-ge'))
    A=(R.T*S.diag(*G)*R).adjugate()
    return S.expand(S.prod(Z)*sum(S.diff(D,X[i],X[j])*A[i,j]/2 for i in range(4) for j in range(4)))
def check(Z,p):
    ix=[E.index(tuple(sorted((p[i],p[j])))) for i,j in E]
    r=S.prod(Z[k] for k,(i,j) in enumerate(E) if p[i]>p[j])
    Z2=[None]*6; G2=[None]*6; V2=[None]*4
    for k,l in enumerate(ix):Z2[l]=Z[k]; G2[l]=G[k]
    for k,l in enumerate(p):V2[l]=V[k]
    V2=[x-V2[0] for x in V2]
    a=expr(Z)
    b=expr(Z2).subs(dict(zip([*G,*V[1:]],[*G2,*V2[1:]])), simultaneous=True)
    assert S.expand(a-r*b)==0
for Z,p in [([1,-1,1,1,1,1],[0,1,3,2]),([1,-1,1,1,1,1],[1,0,2,3]),([1,1,1,1,1,-1],[0,1,3,2]),([1,1,1,-1,-1,-1],[0,1,3,2]),([-1,1,1,1,1,1],[0,2,1,3])]:
    check(Z,p)
print('Exact unequal-time polynomial permutation identities verified.')
