
import sympy as S
A,B,dx,dy,j,n,m=S.symbols('A B dx dy j n m')
P=216*A**5*dy-648*A**4*B*dy+(216*m-144)*A**4*dx+432*A**3*B**2*dy+(-288*m+576)*A**3*B*dx+(297*m*m+576*m)*A**3*dy+432*A*A*B**3*dy+(-432*m-864)*A*A*B*B*dx+(-873*m*m-1728*m)*A*A*B*dy+(297*m**3+378*m*m)*A*A*dx-648*A*B**4*dy+(864*m+576)*A*B**3*dx+(855*m*m+1728*m)*A*B*B*dy+(-378*m**3-756*m*m)*A*B*dx+(-311*m**4+216*m**3)*A*dy+216*B**5*dy+(-360*m-144)*B**4*dx+(-279*m*m-576*m)*B**3*dy+(81*m**3+378*m*m)*B*B*dx+(-527*m**4-216*m**3)*B*dy+(469*m**5+938*m**4)*dx
T=sum(c*A**i*B**k*dx**x*dy**y*(n-j)**e*j**(5-i-k-e) for (i,k,x,y,e),c in S.Poly(P,A,B,dx,dy,m).terms())
expr=S.expand((A+B)*T.subs(dy,0)-dx*(n+j)*T.diff(dy))
rel=A*A-B*B+n*n-j*j
target=(A+B)*780*dx*(n+j)*(n-j)**4
print(S.factor(S.rem(S.expand(expr-target),rel,A)))
assert S.rem(S.expand(expr-target),rel,A)==0

