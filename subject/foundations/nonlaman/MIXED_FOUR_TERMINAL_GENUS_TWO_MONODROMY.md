# Asymmetric four-terminal cut: genuine genus-two/K3 period obstruction to elliptic products

This extends the symmetric physical graph in [the symmetric-cut note](MIXED_FOUR_TERMINAL_KUMMER_SYMMETRIC_CUT.md) without changing the graph, bare kernels, normalized scalar convention, source degree, or edge order. The symmetric pencil had \(\operatorname{Jac}(C)\sim E^2\); the broader physical family below reaches the full genus-two moduli and has a stronger obstruction. No conclusion concerns algebraic independence of any fixed definite value. No conclusion concerns unrestricted elliptic iterated integrals.

## Same physical fan, arbitrary distinct collinear base pins

Keep the two direct edges \(xA,yA\), one two-edge path from \(A\) to \(r\), two two-edge paths from \(A\) to \(z_4\). Translate the real part of the fourth holomorphic pin to 0, and put
\[
x=d_1,\quad y=d_2,\quad r=d_3,\quad z_4=i\sqrt{\eta},\qquad \eta>0,\quad d_i\in\mathbb R\text{ pairwise distinct}.
\]
All four topological coordinates are zero. For positive \(\eta\) these are genuine distinct physical pins, with the first three holomorphic pins collinear and the fourth off that line. It is the same graph throughout, and the angular/colorless coefficient factored out is nonzero as long as \(d_1\ne d_2\). In the normalized convention, the leading source coefficient is \(-3\pi(d_1-d_2)/64\) times its scalar simplex integral, by the same path signs, \(n=3\) Wick moment and beta grouping as the symmetric fixture. No phase depending on \(z_4\) is retained at leading source degree.

Normalize the first three simplex weights by \((p,q,s)=(1-t)(P,Q,S)\). Write
\[
M=d_1P+d_2Q+d_3S,\quad B=d_1^2P+d_2^2Q+d_3^2S,\quad Q_3=B-M^2
   =\sum_{1\le i<j\le3} P_iP_j(d_i-d_j)^2 .
\]
The last equality is just the variance identity in the weights \(P+Q+S=1\). The squared holomorphic distances to the fourth pin are \(\eta+d_i^2\). As a result, the full projective energy denominator is exactly \(t(1-t)[\eta+M^2+Q_3/t]\), just as before. Substitution \(R=M^2+Q_3/t\) gives the same positive Stieltjes cut density
\[
 C_h(d_1,d_2,d_3)=
 \int_{\Delta_2:B<h}\sqrt{PQ/S}\,
 \frac{(h-B)^{3/2}}{(h-M^2)^{5/2}}\,dP\,dQ .
\]
Take \(h=w^2>\max_i d_i^2\). The entire simplex occurs, the density is smooth and strictly positive, and the full definite Stieltjes branch jump at \(\eta=-h\) is \(-2\pi i C_h\). The transformation varies an actual squared height of the fourth pin, not an independently chosen list of pairwise distances. Absolute convergence and the approximate-identity proof of the jump are as in the symmetric note; the strict \(h>\max_i d_i^2\) removes any boundary issue when computing the cut.

## Kummer plane realizes the entire genus-two parameter space

In homogeneous \([P_1:P_2:P_3]=[P:Q:S]\) the branch lines are the three coordinate lines and
\[
L_\pm=\sum_i(w\pm d_i)P_i,\qquad L_0=\sum_i(w^2-d_i^2)P_i .
\]
Scale the dual projective coordinates by dividing the \(i\)th coordinate by \(w+d_i\), which is positive and nonzero. Put \(u_i=(w-d_i)/(w+d_i)>0\). The dual line points \(L_+,L_-,L_0\) become respectively
\[
(1,1,1),\qquad (u_1,u_2,u_3),\qquad
\left(\frac{u_1}{1+u_1},\frac{u_2}{1+u_2},\frac{u_3}{1+u_3}\right)
\]
up to homogeneous factors, and the three coordinate vertices remain fixed. Taking coordinate reciprocals makes the last three points collinear: their line has affine parameter \(\lambda\) with \(i\)th coordinate \(1+\lambda/u_i\). They lie at \(\lambda=0,\infty,1\). Inverting the coordinate reciprocal map sends this line to a conic through the three coordinate vertices, at \(\lambda=-u_i\). The conic equation is \(a_1 X_2X_3+a_2X_1X_3+a_3X_1X_2=0\), where \((a_i)\) is the cross product of \((1,1,1)\) and \((1/u_i)\). Its determinant is proportional to \(a_1a_2a_3\), nonzero because the \(u_i\) are pairwise distinct. Thus all six dual points lie on a smooth conic and no three are collinear. Equivalently the primal lines have no triple intersections; their fifteen transverse pairwise nodes give ordinary \(A_1\)'s in the double sextic, and the resolved surface is K3 by the same canonical-class and irregularity calculation as before.

The six ordered branch points on the conic are exactly
\[
0,\ \infty,\ 1,\ -u_1,\ -u_2,\ -u_3 .
\]
The K3 is therefore Kummer of the corresponding genus-two Jacobian, by the evaluation-line / unordered-root construction proved in the symmetric note. Every triple of distinct positive \(u_i\) is realized at fixed \(w>0\): choose \(d_i=w(1-u_i)/(1+u_i)\), so \(|d_i|<w\) and the physical base pins remain distinct. This is not a special one-dimensional Kummer slice. In complex coordinates the same map is birational after the harmless removal of the usual collision divisors: the three variable ordered branch points are free coordinates of normalized ordered genus-two moduli. In particular the real positive open cell gives an analytic identity on a complex open set for any putative period expression, and this complex parameter family is dominant over full genus-two moduli.

## The actual cut class and cycle reach the primitive rank-five sector

The meromorphic and holomorphic forms remain
\[
\omega_X=\frac{P Q L_0^2}{(L_+L_-)^2}\eta_X,\qquad
\eta_X=\Omega/\mathcal W.
\]
The actual \(\omega_X\) density on the positive real sheet is exactly the cut above. For \(h>\max d_i^2\) none of \(L_0,L_\pm\) vanishes on the closed simplex. The same doubled real triangle with caps in the three corner exceptional curves forms a compact cycle. Its period against \(\eta_X\) is positive (up to the common oriented doubling); hence this cycle has nonzero primitive projection. This is a test of the **cycle**, not of the Hodge component of \(\omega_X\).

For the **form**, its polar divisor is contained in the same labelled rational tree: the two \(L_\pm\) transforms and the nine exceptional curves over branch intersections involving one or both \(L_\pm\). The connected tree has \(H_1(D)=0\); by the degree-three cohomology with supports argument its meromorphic class lifts to compact \(H^2\). The degree-two supported classes are divisor classes, so the primitive projection of that lift is canonical; it is also an algebraic section on the base in the relative de Rham realization. Concretely one may use the algebraic unordered-root description: the multiplier \(PQ L_0^2/(L_+L_-)^2\) separates into two rational factors on the genus-two factors, while the Jacobian supplies the difference of the two roots. The resulting product of second-kind curve differentials describes the same primitive compact class. Local divisor contributions do not affect it.

The symmetric point \((d_1,d_2,d_3;w)=(-1,1,0;2)\) lies in this ordinary smooth branch-configuration base (the extra symmetry is not a branch collision). At this point, the preceding exact pairing matrix \([[-3/32,-9/128],[9/128,3/32]]\) has determinant \(-63/16384\), so the actual form has a nonzero \((0,2)\) component there. In particular its algebraic family of primitive projections is not the zero section. The cycle and the form thus each separately meet the desired primitive sector; the reason is not simply positivity of the meromorphic full period.

## Full genus-two monodromy and genuine obstruction beyond elliptic products

Let \(V=H^1(C)\) of the genus-two double cover with the above six ordered branch points. Its monodromy on the base of full ordered normalized branch configurations is Zariski dense in \(\mathrm{Sp}_4\). Here is an elementary way to see the relevant part of this claim. A half twist of adjacent branch points lifts to a Dehn twist about the lift of the joining arc (the local double-cover annulus calculation; also see Margalit and Winarski's account of [Birman–Hilden theory](https://londmathsoc.onlinelibrary.wiley.com/doi/10.1112/blms.12456)). Squares of such half twists are pure loops of ordered branch points. In the normalized configuration their representatives can be postcomposed with the unique Möbius map that keeps the three chosen labelled branches at \(0,1,\infty\); possible sheet ambiguity is a finite sign and is immaterial to powers. Four successive vanishing cycles give a basis with intersection matrix
\[
\begin{pmatrix}
0&1&0&0\\-1&0&1&0\\0&-1&0&1\\0&0&-1&0
\end{pmatrix},
\]
which has determinant one. Their transvections provide in the Zariski Lie algebra the four symmetric rank-one generators \(v_i^2\) under \(\mathfrak{sp}(V)\simeq\operatorname{Sym}^2 V\). Commuting adjacent generators gives \(v_iv_{i+1}\); propagating the bracket along the chain gives every \(v_iv_j\). Thus they generate the entire ten-dimensional \(\mathfrak{sp}_4\). The result persists on every finite algebraic cover: it still contains positive powers of the same pure-loop generators, and the algebraic unipotent one-parameter subgroups are unchanged by taking powers. Removing additional proper branch divisors does not remove the density, since loops in the original complex base can be perturbed away from them and the resulting fundamental group maps onto the original one.

For the Kummer \(H^2\), the sixteen exceptional classes are a finite-permutation algebraic subsystem, and the Jacobian polarization gives one more flat algebraic class. The complementary primitive subsystem is
\[
\Lambda^2_0 V,\qquad \dim\Lambda^2_0V=5 .
\]
It carries the full type-\(B_2\) orthogonal Lie algebra: the wedge pairing on primitive forms is nondegenerate and symmetric, and the nontrivial \(\mathfrak{sp}_4\) action maps its simple 10-dimensional Lie algebra injectively into the 10-dimensional \(\mathfrak{so}_5\), hence onto. The natural five-dimensional representation of \(\mathfrak{so}_5\) is irreducible. This is the full primitive subsystem over the three-variable family; the symmetric special pencil can and does split further.

The compact period map from locally flat primitive cycles to germs of periods of the actual algebraic form is equivariant under continuation. By the nonzero \((0,2)\) test it is not identically zero (already at the symmetric point); irreducibility makes it injective on this subsystem. The actual doubled real simplex cycle has a nonzero primitive projection because its \(\eta_X\) period is positive. Its branch orbit therefore has this rank-five irreducible subquotient; the finite-permutation/Tate part cannot cancel it. This establishes monodromy for the **actual integrated definite cut**, not for an ancillary pole equation. The same subquotient obstructs a representation for the physical definite graph as a function of geometry: any such representation continued from \(\eta>0\) to its two boundary branches at \(\eta=-h\) must represent their difference. One may take a generic fixed positive \(h\) after continuation and vary the three independent real \(d_i\) in \(|d_i|<\sqrt h\); this open real cell extends to the complex parameter family just used. Any finite algebraic coefficient or argument branches are made single-valued on a further finite cover.

In particular this generic four-terminal cut and full geometric-function amplitude are **not** finite algebraic-coefficient sums of finite products of individual complete elliptic periods of first/second kind with algebraic parameters and differentials, even allowing classical finite dlog-iterated functions as additional factors. For such a finite expression the Zariski Lie algebra of the common continuation representation comes from a subalgebra of a finite direct sum of \(\mathfrak{sl}_2\)'s for the elliptic compact homology systems, together with solvable factors for the classical functions; tensor products and subquotients use this same Lie algebra. Every simple factor of a Levi subalgebra must project nontrivially into at least one \(\mathfrak{sl}_2\), so is itself type \(A_1\); a solvable coordinate cannot receive a nontrivial simple image. Such an algebra has no simple quotient \(\mathfrak{so}_5\). This rules out the monodromy detected above. It does not assert an obstruction against unlimited or differently defined elliptic iterated integrals, and it does not assert that any individual fixed number is independent of elliptic constants. In particular the symmetric specialization remains exactly the previously split elliptic-product cut, as it must: the extra three moduli directions, not an arithmetic claim at one fibre, produce the full monodromy.

## Exact algebra replay

The following checks the reciprocal-line parameterization, the distinct-coordinate conic, the variance identity, all twenty branch-line triple determinants at one asymmetric point \(d=(-1,0,2)\), \(w=3\), and the rank-ten Lie algebra generated by the chain transvections. The nonzero form pairing at the symmetric regular fibre is independently reproduced by [the symmetric-cut note](MIXED_FOUR_TERMINAL_KUMMER_SYMMETRIC_CUT.md), where its symbolic residue replay gives \(-63/16384\) for the determinant.

```python
import sympy as s
from itertools import combinations
v1,v2,v3,l=s.symbols('u1 u2 u3 L',nonzero=True)
v=(v1,v2,v3)
y=[1+l/u for u in v]
line=s.Matrix([1,1,1]).cross(s.Matrix([1/u for u in v]))
X,Y,Z=s.symbols('X Y Z')
conic=line[0]*Y*Z+line[1]*X*Z+line[2]*X*Y
point=s.Matrix([y[1]*y[2],y[0]*y[2],y[0]*y[1]])
assert s.cancel(conic.subs(dict(zip((X,Y,Z),point))))==0
for i,u in enumerate(v):
    at=point.subs(l,-u)
    assert all(at[j]==0 for j in range(3) if j!=i)
    assert s.cancel(at[i])!=0
for val,target in [(0,s.Matrix([1,1,1])),(1,s.Matrix([u/(1+u) for u in v])),(s.oo,s.Matrix(v))]:
    at=point.subs(l,val) if val!=s.oo else point.applyfunc(lambda f:s.Poly(f,l).coeff_monomial(l**2))
    assert all(s.cancel(q)==0 for q in at.cross(target))
assert s.factor(s.hessian(conic,(X,Y,Z)).det())!=0
p,q=s.symbols('P Q'); ss=1-p-q
a,b,c=s.symbols('d1 d2 d3')
var=p*a*a+q*b*b+ss*c*c-(p*a+q*b+ss*c)**2
edge=p*q*(a-b)**2+p*ss*(a-c)**2+q*ss*(b-c)**2
assert s.expand(var-edge)==0

d=(-1,0,2);w=3
lines=[(1,0,0),(0,1,0),(0,0,1)]
lines += [tuple(w*w-x*x for x in d),tuple(w+x for x in d),tuple(w-x for x in d)]
dets=[s.Matrix(L).det() for L in combinations(lines,3)]
assert len(dets)==20 and all(dets)
print('asymmetric no triple crossings:',dets)

Om=s.Matrix([[0,1,0,0],[-1,0,1,0],[0,-1,0,1],[0,0,-1,0]])
assert Om.det()==1
e=[s.eye(4).col(i) for i in range(4)]
basis=[a*a.T*Om for a in e]
def rank(xs):return s.Matrix.hstack(*(x.reshape(16,1) for x in xs)).rank()
while True:
    r=rank(basis)
    for X,Y in combinations(basis[:],2):
        Z=X*Y-Y*X
        if rank(basis+[Z])>len(basis):basis.append(Z)
    if rank(basis)==r:break
assert rank(basis)==10
print('vanishing cycle transvection algebra rank:', rank(basis))

```
