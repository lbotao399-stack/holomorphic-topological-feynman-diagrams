import sympy as S
from fractions import Fraction as F
B=lambda x,y:S.gamma(x)*S.gamma(y)/S.gamma(x+y)
for m in range(1,7):
 p=2*m; u,w=1,2;xs=list(range(3,3+p));z=3+p;edges=[(0,u)]
 for x in xs: edges.extend([(0,x),(x,u)])
 edges.extend([(0,w),(u,w),(0,z),(z,w)])
 E=len(edges); c=1+2*p;e=c+1
 G=S.Matrix([[int(a==v)-int(b==v) for v in range(1,p+4)] for a,b in edges])
 co=[]
 for i in range(p):
  row=[0]*E; row[0]=-1;row[1+2*i]=row[2+2*i]=1;co.append(row)
 row=[0]*E;row[c]=-1;row[-2]=row[-1]=1;co.append(row)
 row=[0]*E;row[0]=1;row[e]=1;row[c]=-1;co.append(row)
 C=S.Matrix(co);I=[2+2*i for i in range(p)]+[e,E-1]
 assert (G.row_join(S.eye(E)[:,I]).det()/C[:,I].det())==(-1)**(m+1)
 assert ((-1)**(E*(E-1)//2))*((-1)**(p*(p+1)//2+p+3))*((-1)**(p*(p+1)//2+p+2))*((-1)**(m+1))==(-1)**m
 a=S.Rational(3,2)+m
 A=B(a,2)*(2+S.Rational(4,3)*m)
 H=B(a+1,1)*(S.Rational(4,3)+S.Rational(2,3)*(2*m+1))
 assert S.simplify(A+H)==S.Rational(4,3)
 # alternate integration: monomial moments after Q first, independent of closed P-first expression
 P,Q=S.symbols('P Q')
 N=Q*((Q+1)**m*(P+1)+2*m*(Q+1)**(m-1))+(2*m+1)*P*(Q+1)**m
 T=sum(v*B(2+j,a-j)*B(i+j,2-i) for (i,j),v in S.Poly(N,P,Q).terms())
 assert S.simplify(T)==S.Rational(4,3)
 val=S.Rational((-1)**m*2**(2*m+2),3*(2*m+1))
 print('rank',2*m+2,'period in units pi^',m+1,':',val)
print('all exact signed incidences, orientation and two independent beta reductions passed')
