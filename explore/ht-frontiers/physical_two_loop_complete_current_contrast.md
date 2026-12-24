# Complete signed two-loop path-contrast source polynomial

This evaluates a specific nontrivial quadratic original-current mark completely, by integrating the path splits and final conductance simplex. It is a new explicit instance of the previously established parallel-path all-mark law, not a claim that the all-mark mechanism is new or a new strictly primitive four-loop value.

Take terminals u,v, two two-edge paths u→midpoint_i→v, and direct chart edge b:u→v, with path edges grouped and b last. Ground v, use source L at u and midpoint sources p,q. In the pinned physical orientation/normalization, the complete unmarked integral is K[1]=−π p q/3. To recall the change: at t_b=1, path sums T_i and split a_i=t_(i,2)/T_i give M=diag(T_i)+11ᵀ, and the physical exterior factor has fixed source p q. Upon g_i=1/T_i, normalized scalar measure is proportional to ∏ g_i^(−1/2)(1+g_1+g_2)^(-5/2) dg da. Thus a_i are independent uniform, and x_i=g_i/(1+g_1+g_2), z=1/(1+g_1+g_2) form a Dirichlet(1/2,1/2,3/2) simplex vector independent of the split vector. This is full positive Schwinger-domain integration, not a fixed-time slice. The physical sign in K[1] is retained throughout.

Write δ_i=a_i−1/2, C=L+(p+q)/2 and W=C+pδ_1+qδ_2. The oriented current equations give y_b=z W and the within-path mean currents M_1=(y_(1,1)+y_(1,2))/2=x_1 W−pδ_1, M_2=x_2 W−qδ_2. In particular M_1+M_2+y_b=C deterministically. Define the two original-current linear contrasts
U=M_1−M_2, V=y_b−3(M_1+M_2)/2.
Then U=(x_1−x_2)W−pδ_1+qδ_2 and V=(5 z W−3 C)/2. The term (x_1−x_2)W in the product UV integrates to zero by the symmetry x_1↔x_2 of the simplex distribution, including when multiplied by z. The remaining mean is (5/2) E z · E[(-pδ_1+qδ_2)(pδ_1+qδ_2)] = (q²−p²)/8, using E z=3/5 and Eδ_i²=1/12. Therefore the full signed physical marked value is
K[UV]=−π p q(q²−p²)/24.
It is independent of L and changes sign under exchange of paths. At p=1,q=−6,L=2 the value is +35π/4.

For independent exact checks, the same moment rules give E[U²]=4 C²/35+13(p²+q²)/140, E[V²]=3 C²/7+25(p²+q²)/112, and at the named fixture these are 97/28 and 937/112. All follow from the simplex moments E[(x_1−x_2)²]=4/35, E z²=3/7 and Var(z)=12/175; the covariance term was already computed. The check below expands each polynomial and integrates monomials with the exact rising-factorial Dirichlet rule and uniform even moments, reproducing the symbolic formulas and numerical-source rational ratios without numerical quadrature. The strict four-loop graph issue is separate: the parallel-path graph has proper tight triangles, whereas the unique strict primitive four-loop graph is K3,3.

```python

import sympy as S
from functools import lru_cache
d,e,x,y,z,C,p,q=S.symbols('d e x y z C p q')
M1=x*C+(x-1)*p*d+x*q*e
M2=y*C+y*p*d+(y-1)*q*e
b=z*(C+p*d+q*e)
U=M1-M2; V=b-S.Rational(3,2)*(M1+M2)
def uni(j):return 0 if j%2 else S.Rational(1,(j+1)*2**j)
def dir(i,j,k):return S.rf(S.Rational(1,2),i)*S.rf(S.Rational(1,2),j)*S.rf(S.Rational(3,2),k)/S.rf(S.Rational(5,2),i+j+k)
def E(P):
 return S.expand(sum(coeff*uni(a)*uni(b)*dir(i,j,k) for (a,b,i,j,k),coeff in S.Poly(P,d,e,x,y,z).terms()))
for name,P in [('U2',U**2),('UV',U*V),('V2',V**2),('U2V2',U**2*V**2),('U4',U**4)]:
 print(name,E(P),E(P).subs({C:S.Rational(-1,2),p:1,q:-6}))

```

The independent Dirichlet moment replay reproduced all symbolically stated moments. This is an example of the already established all-mark law.
