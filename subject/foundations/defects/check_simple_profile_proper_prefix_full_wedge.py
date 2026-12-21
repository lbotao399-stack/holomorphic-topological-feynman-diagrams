from itertools import combinations
import sympy as S

old=list(combinations(range(4),2))
cases=[{(2,3)}, {(0,2),(0,3),(2,3)}, set(old)-{(0,1)}]
for low in cases:
    rep=list(range(4))
    vset=set(i for e in low for i in e)
    for i in vset: rep[i]=min(vset)
    oldsites=sorted(set(rep)); n=len(oldsites)
    oldhi=[(rep[i],rep[j]) for i,j in old if (i,j) not in low]
    ext=[(5,4),(4,rep[0]),(5,rep[0])]
    edges=oldhi+ext
    sites=oldsites+[4]; m=len(oldhi)
    H=S.Matrix(len(edges),len(sites),lambda i,j:int(edges[i][1]==sites[j])-int(edges[i][0]==sites[j]))
    Cold=S.Matrix.hstack(*H[:m,:n].T.nullspace()).T
    Z=Cold.row_join(S.zeros(n,3)).col_join(S.Matrix([[0]*m+[1,1,-1]]))
    assert Z*H==S.zeros(n+1,n+1)
    assert len(edges)==2*n+2 and Cold.rows==n
    times=[S.Rational(i+2) for i in range(len(edges))]
    G=Z*S.diag(*times)*Z.T
    assert G[:n,n:]==S.zeros(n,1) and G[n:,:n]==S.zeros(1,n)
    charge=S.Matrix([sum([0,1,0,0][i] for i in range(4) if rep[i]==j) for j in oldsites]+[0])
    def solve(tt):return (H.T*S.diag(*[1/t for t in tt])*H).inv()*charge
    V=solve(times)
    V2=solve(times[:m]+[S.Rational(2),S.Rational(7),S.Rational(19)])
    assert (H*V)[:m]==(H*V2)[:m]
    currents=S.diag(*[1/t for t in times])*H*V
    HH=Z*S.diag(*currents)
    heights=S.Matrix([S.Rational(i+1,5) for i in range(n+1)])
    # Explicit mixed high real signs, with direct outer triangle.
    R=S.Matrix(len(edges),n+1,lambda i,j:int(edges[i][1]==sites[j])-(-1 if i<m and i%2 else 1)*int(edges[i][0]==sites[j]))
    shift=S.Matrix([-1 if e[0]==5 else 0 for e in edges])
    residual=R*heights+shift
    real=R.row_join(S.diag(*[-residual[i]/(2*times[i]) for i in range(len(edges))]))
    hol=S.zeros(n+1,n+1).row_join(HH)
    mat=hol.col_join(real)
    extcols=[n]+[n+1+m+j for j in range(3)]
    extrows=[n]+[n+1+m+j for j in range(3)]
    proj=mat.copy()
    for i in extrows:
        for j in range(mat.cols):
            if j not in extcols:proj[i,j]=0
    for i in range(mat.rows):
        if i not in extrows:
            assert all(mat[i,j]==0 for j in extcols)
    assert mat.det(method='domain-ge')==proj.det(method='domain-ge')
    radial=S.Matrix([heights[i]/2 for i in range(n)]+[0]+times[:m]+[0]*3)
    assert proj*radial==S.zeros(mat.rows,1)
    assert mat.det(method='domain-ge')==0
    print("low",sorted(low),"outer block det",proj.extract(extrows,extcols).det(),"full det",mat.det())
print("Exact rational quotient Gram, independence of old voltages, and full wedge determinant checked.")
